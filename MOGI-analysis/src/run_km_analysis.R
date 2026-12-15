run_km_analysis <- function(morphology, metaData1, metaData2) {
  
  library(survival)
  library(survminer)
  library(lubridate)
  library(dplyr)
  
  metaData2_filt=metaData2[,c("patient_id","sample_id","sample_collection_date","subject_deceased_date","subject_is_deceased","subject_last_known_alive_date_curated","subject_last_known_alive_date","subject_age_at_diagnosis")]
  dim(metaData2_filt)
  
  metaData2_filt=unique(metaData2_filt)
  dim(metaData2_filt)
  # Merge with metaData1 (clinical data)
  merged_df <- merge(metaData2_filt, metaData1, by = "patient_id")
  dim(merged_df)
  # Merge with metaData2 (sample-level data with collection date)
  # Adjust the merge key if metaData2 uses a different ID column
  # merged_df <- merge(merged_df, metaData2_filt, by = "patient_id")
  # 
  # # ---- 2. Construct event indicator ----
  # 
  # # ---- 3. Construct time origin (sample collection date) ----
  # merged_df$start_time <- as.Date(merged_df$sample_collection_date)
  # 
  # 
  
  
  
  
  merged_df$event_time <- as.Date(merged_df$subject_last_known_alive_date)
  merged_df$start_time <- as.Date(merged_df$sample_collection_date)
  merged_df$survival_time_months <- as.numeric(
    merged_df$event_time - merged_df$start_time
  ) / 30.44
  
  # Does the OS ordering make sense now?
  cat("Median OS by histology:\n")
  tapply(merged_df$survival_time_months, merged_df$cohort_id, 
         function(x) round(median(x, na.rm = TRUE), 1))
  
  # Check negatives
  cat("\nNegative times:", 
      sum(merged_df$survival_time_months < 0, na.rm = TRUE), "\n")
  
  
  
  
  # ---- 4. Construct end time (curated preferred) ----
  # merged_df$event_time <- case_when(
  #   # Deceased: use death date
  #   merged_df$subject_is_deceased == TRUE ~ 
  #     as.Date(merged_df$subject_deceased_date),
  #   # Alive with curated date available
  #   !is.na(merged_df$subject_last_known_alive_date_curated) ~ 
  #     as.Date(merged_df$subject_last_known_alive_date_curated),
  #   # Alive, fallback to non-curated
  #   TRUE ~ 
  #     as.Date(merged_df$subject_last_known_alive_date)
  # )
  # 
  
  
  
  # ---- 5. Compute survival time ----
  # merged_df$survival_time_days <- as.numeric(
  #   merged_df$event_time - merged_df$start_time
  # )
  # merged_df$survival_time_months <- merged_df$survival_time_days / 30.44
  
  tapply(merged_df$survival_time_months, merged_df$cohort_id, 
         function(x) round(median(x, na.rm = TRUE), 1))
  
  # ---- 6. Sanity checks ----
  cat("=== Sanity Checks ===\n")
  cat("Total patients:", nrow(merged_df), "\n")
  cat("Missing start_time:", sum(is.na(merged_df$start_time)), "\n")
  cat("Missing event_time:", sum(is.na(merged_df$event_time)), "\n")
  cat("Missing survival_time:", sum(is.na(merged_df$survival_time_months)), "\n")
  cat("Negative survival times:", 
      sum(merged_df$survival_time_months < 0, na.rm = TRUE), "\n")
  cat("Zero survival times:", 
      sum(merged_df$survival_time_months == 0, na.rm = TRUE), "\n")
  cat("Survival > 10 years:", 
      sum(merged_df$survival_time_months > 120, na.rm = TRUE), "\n")
  cat("\nSurvival time distribution (months):\n")
  print(summary(merged_df$survival_time_months))
  cat("\nDeaths:", sum(merged_df$subject_is_deceased, na.rm = TRUE), 
      "of", nrow(merged_df), "\n")
  
  # ---- 7. Remove invalid survival times ----
  n_before <- nrow(merged_df)
  merged_df <- merged_df %>%
    filter(
      !is.na(survival_time_months),
      survival_time_months > 0
    )
  n_removed <- n_before - nrow(merged_df)
  cat("Removed", n_removed, "patients with missing/non-positive survival time\n")
  cat("Remaining patients:", nrow(merged_df), "\n")
  
  # ---- 8. Median follow-up (reverse KM) ----
  merged_df$followup_event <- 1 - merged_df$subject_is_deceased
  km_fu <- survfit(
    Surv(survival_time_months, followup_event) ~ 1, 
    data = merged_df
  )
  cat("\n=== Median Follow-up (Reverse KM) ===\n")
  print(km_fu)
  
  # Per histology
  if ("cohort_id" %in% colnames(merged_df)) {
    km_fu_hist <- survfit(
      Surv(survival_time_months, followup_event) ~ cohort_id, 
      data = merged_df
    )
    cat("\n=== Median Follow-up by Histology ===\n")
    print(km_fu_hist)
  }
  
  # ---- 9. Demographics per histology ----
  if ("cohort_id" %in% colnames(merged_df)) {
    cat("\n=== Demographics by Histology ===\n")
    demo <- merged_df %>%
      group_by(cohort_id) %>%
      summarise(
        n = n(),
        median_age = median(subject_age_at_diagnosis, na.rm = TRUE),
        age_q25 = quantile(subject_age_at_diagnosis, 0.25, na.rm = TRUE),
        age_q75 = quantile(subject_age_at_diagnosis, 0.75, na.rm = TRUE),
        n_female = sum(sex == "Female", na.rm = TRUE),
        pct_female = round(100 * n_female / n, 1),
        n_deaths = sum(subject_is_deceased == TRUE, na.rm = TRUE),
        pct_deaths = round(100 * n_deaths / n, 1),
        median_os_months = round(median(survival_time_months, na.rm = TRUE), 1)
      )
    print(as.data.frame(demo))
  }
  
  # ---- 10. KM by cluster ----
  merged_df$Cluster <- factor(merged_df$Cluster)
  
  fit <- survfit(
    Surv(survival_time_months, subject_is_deceased) ~ Cluster, 
    data = merged_df
  )
  
  # Overall log-rank test
  surv_diff <- survdiff(
    Surv(survival_time_months, subject_is_deceased) ~ Cluster, 
    data = merged_df
  )
  p_value <- 1 - pchisq(surv_diff$chisq, df = length(surv_diff$n) - 1)
  
  # ---- 11. Pairwise log-rank tests with BH correction ----
  cluster_levels <- levels(merged_df$Cluster)
  
  get_pairwise_pval <- function(group1, group2, data) {
    subset_df <- data %>% filter(Cluster %in% c(group1, group2))
    subset_df$Cluster <- droplevels(subset_df$Cluster)
    surv_diff <- survdiff(
      Surv(survival_time_months, subject_is_deceased) ~ Cluster, 
      data = subset_df
    )
    pval <- 1 - pchisq(surv_diff$chisq, df = 1)
    return(pval)
  }
  
  cluster_pairs <- combn(cluster_levels, 2, simplify = FALSE)
  pairwise_pvals <- sapply(cluster_pairs, function(pair) {
    get_pairwise_pval(pair[1], pair[2], merged_df)
  })
  names(pairwise_pvals) <- sapply(cluster_pairs, function(pair) {
    paste0(pair[1], "_vs_", pair[2])
  })
  
  # Multiple testing correction
  pairwise_pvals_adj <- p.adjust(pairwise_pvals, method = "BH")
  
  # Clean strata names for plotting
  names(fit$strata) <- gsub("^Cluster=", "", names(fit$strata))
  
  # ---- 12. Return results ----
  res <- list(
    "merged_df" = merged_df,
    "fit" = fit,
    "pval" = p_value,
    "pairwise_pvals" = pairwise_pvals,
    "pairwise_pvals_adj" = pairwise_pvals_adj,
    "median_followup" = km_fu,
    "demographics" = if (exists("demo")) demo else NULL
  )
  
  return(res)
}