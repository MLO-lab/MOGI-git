KM_quantile<- function(morphology_Cluster,metaData2)
{
  library(survival)
  library(survminer)
  library(lubridate)
  library(dplyr)
  
  metaData2_filt=metaData2[,c("patient_id","sample_id","sample_collection_date","subject_deceased_date","subject_is_deceased","subject_last_known_alive_date_curated","subject_last_known_alive_date","subject_age_at_diagnosis","subject_initial_diagnosis_date","subject_last_known_date")]
  dim(metaData2_filt)
  
  metaData2_filt=unique(metaData2_filt)
  dim(metaData2_filt)
  merged_df <- merge(morphology_Cluster, metaData2_filt, by = "patient_id")
  
  merged_df$event_time <- as.Date(merged_df$subject_last_known_date)
  
  merged_df$start_time <- as.Date(merged_df$subject_initial_diagnosis_date)
  
  
  merged_df$survival_time_days <- as.numeric(
    merged_df$event_time - merged_df$start_time
  )
  merged_df$survival_time_months <- merged_df$survival_time_days / 30.44
  
  length(which(is.na(merged_df$event_time)))
  length(which(is.na(merged_df$start_time)))
  length(which(is.na(merged_df$subject_is_decease)))
  
  
  merged_df$subject_is_decease <- ifelse(merged_df$subject_is_decease == "TRUE", 1, 0)
  
  cat("=== Before cleaning ===\n")
  cat("Total patients:", nrow(merged_df), "\n")
  cat("Negative times:", sum(merged_df$survival_time_months < 0, na.rm = TRUE), "\n")
  cat("Zero times:", sum(merged_df$survival_time_months == 0, na.rm = TRUE), "\n")
  cat("Missing:", sum(is.na(merged_df$survival_time_months)), "\n")
  
  # ---- 3. Remove negatives, zeros, missing ----
  merged_df <- merged_df %>%
    filter(!is.na(survival_time_months), survival_time_months > 0)
  
  cat("Patients in survival analysis:", nrow(merged_df), "\n\n")
  
  surv_obj <- Surv(time = merged_df$survival_time_months, event = merged_df$subject_is_decease)
  
  
  
  merged_df$Cluster <- factor(merged_df$Cluster, levels = c(1, 3, 2), labels = c("low", "medium", "high"))
  fit <- survfit(Surv(survival_time_months, subject_is_deceased) ~ Cluster, data = merged_df)
  surv_diff <- survdiff(Surv(survival_time_months, subject_is_deceased) ~ Cluster, data = merged_df)
  p_value <- 1 - pchisq(surv_diff$chisq, df = length(surv_diff$n) - 1)
  
  
  # Helper function for pairwise p-value
  get_pairwise_pval <- function(group1, group2, data) {
    subset_df <- data %>% filter(Cluster %in% c(group1, group2))
    surv_diff <- survdiff(Surv(survival_time_months, subject_is_deceased) ~ Cluster, data = subset_df)
    p_value <- 1 - pchisq(surv_diff$chisq, df = 1)
    return(p_value)
  }
  
  
  pval_low_medium  <- get_pairwise_pval("low", "medium", merged_df)
  pval_low_high    <- get_pairwise_pval("low", "high", merged_df)
  pval_medium_high <- get_pairwise_pval("medium", "high", merged_df)
  
  pairwise_pvals <- list(
    "low_vs_medium" = pval_low_medium,
    "low_vs_high" = pval_low_high,
    "medium_vs_high" = pval_medium_high
  )
  
  
  res=list("merged_df"=merged_df,"fit"=fit,"pval"=p_value,"pairwise_pvals"=pairwise_pvals)
  return(res)
  
  
}
