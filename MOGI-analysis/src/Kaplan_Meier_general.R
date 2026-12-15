KM_general <- function(morphology_Cluster, metaData2,min_group_size=10) {
  
  library(survival)
  library(survminer)
  library(lubridate)
  library(dplyr)
  
  metaData2_filt <- metaData2[, c("patient_id","sample_id","sample_collection_date",
                                  "subject_deceased_date","subject_is_deceased",
                                  "subject_last_known_alive_date_curated",
                                  "subject_last_known_alive_date",
                                  "subject_age_at_diagnosis",
                                  "subject_initial_diagnosis_date",
                                  "subject_last_known_date")]
  metaData2_filt <- unique(metaData2_filt)
  
  merged_df <- merge(morphology_Cluster, metaData2_filt, by = "patient_id")
  
  # Time calculations
  merged_df$event_time  <- as.Date(merged_df$subject_last_known_date)
  merged_df$start_time  <- as.Date(merged_df$subject_initial_diagnosis_date)
  merged_df$survival_time_days   <- as.numeric(merged_df$event_time - merged_df$start_time)
  merged_df$survival_time_months <- merged_df$survival_time_days / 30.44
  
  # ✅ Fix Bug 1: convert event indicator correctly (matching column name)
  merged_df$subject_is_deceased <- ifelse(merged_df$subject_is_deceased == "TRUE", 1, 0)
  
  cat("=== Before cleaning ===\n")
  cat("Total patients:", nrow(merged_df), "\n")
  cat("Negative times:", sum(merged_df$survival_time_months < 0, na.rm = TRUE), "\n")
  cat("Zero times:",     sum(merged_df$survival_time_months == 0, na.rm = TRUE), "\n")
  cat("Missing:",        sum(is.na(merged_df$survival_time_months)), "\n")
  
  merged_df <- merged_df %>%
    filter(!is.na(survival_time_months), survival_time_months > 0)
  
  cat("Patients in survival analysis:", nrow(merged_df), "\n\n")
  
  merged_df$Cluster <- factor(merged_df$Cluster)
  cluster_levels    <- unique(merged_df$Cluster)
  
  merged_df_filtered <- merged_df %>%
    group_by(Cluster) %>%
    mutate(n_group = n()) %>%
    ungroup() %>%
    filter(n_group >= min_group_size)
  
  
  fit       <- survfit(Surv(survival_time_months, subject_is_deceased) ~ Cluster, data = merged_df_filtered)
  surv_diff <- survdiff(Surv(survival_time_months, subject_is_deceased) ~ Cluster, data = merged_df_filtered)
  p_value   <- 1 - pchisq(surv_diff$chisq, df = length(surv_diff$n) - 1)
  
  # Pairwise log-rank
  get_pairwise_pval <- function(group1, group2, data) {
    subset_df <- data %>% filter(Cluster %in% c(group1, group2))
    sd  <- survdiff(Surv(survival_time_months, subject_is_deceased) ~ Cluster, data = subset_df)
    p   <- 1 - pchisq(sd$chisq, df = 1)
    return(p)
  }
  
  cluster_pairs  <- combn(cluster_levels, 2, simplify = FALSE)
  pairwise_pvals <- list()
  for (pair in cluster_pairs) {
    key <- paste0(pair[1], "_vs_", pair[2])
    pairwise_pvals[[key]] <- get_pairwise_pval(pair[1], pair[2], merged_df_filtered)
  }
  
  names(fit$strata) <- gsub("^Cluster=", "", names(fit$strata))
  
  return(list(
    merged_df      = merged_df_filtered,
    fit            = fit,
    pval           = p_value,
    pairwise_pvals = pairwise_pvals
  ))
}