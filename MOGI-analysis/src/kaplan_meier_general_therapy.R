library(survival)
library(survminer)
library(dplyr)
library(lubridate)

KM_general_therapy <- function(morphology, metaData2,min_group_size=10)
{
  
  library(survival)
  library(survminer)
  library(lubridate)
  library(dplyr)
  
  #morphology=data.frame(morphology,clusters=clusters)
  #colnames(morphology)[1]="patient_id"
  
  
  
  
  metaData2_filt=metaData2[,c("patient_id","sample_id","sample_collection_date","subject_deceased_date","subject_is_deceased","subject_last_known_alive_date_curated","subject_last_known_alive_date","subject_age_at_diagnosis","subject_initial_diagnosis_date","subject_last_known_date")]
  dim(metaData2_filt)
  
  metaData2_filt=unique(metaData2_filt)
  dim(metaData2_filt)
  merged_df <- merge(morphology, metaData2_filt, by = "patient_id")
  #merged_df=merge(merged_df,therapy_data[,c("patient_id","therapy_class_group")],by="patient_id")
  ind_therapy=which(colnames(merged_df)=="therapy_class_group")
  colnames(merged_df)[ind_therapy]="therapy"
  
  
  
  merged_df$event_time <- as.Date(merged_df$subject_last_known_date)
  
  merged_df$start_time <- as.Date(merged_df$subject_initial_diagnosis_date)
  
  
  merged_df$survival_time_days <- as.numeric(
    merged_df$event_time - merged_df$start_time
  )
  merged_df$survival_time_months <- merged_df$survival_time_days / 30.44
  
  length(which(is.na(merged_df$event_time)))
  length(which(is.na(merged_df$start_time)))
  length(which(is.na(merged_df$subject_is_deceased)))
  merged_df$subject_is_deceased <- ifelse(merged_df$subject_is_deceased == "TRUE", 1, 0)
  
  cat("=== Before cleaning ===\n")
  cat("Total patients:", nrow(merged_df), "\n")
  cat("Negative times:", sum(merged_df$survival_time_months < 0, na.rm = TRUE), "\n")
  cat("Zero times:", sum(merged_df$survival_time_months == 0, na.rm = TRUE), "\n")
  cat("Missing:", sum(is.na(merged_df$survival_time_months)), "\n")
  
  # ---- 3. Remove negatives, zeros, missing ----
  merged_df <- merged_df %>%
    filter(!is.na(survival_time_months), survival_time_months > 0)
  
  cat("Patients in survival analysis:", nrow(merged_df), "\n\n")
  
  
  
  
  # Two-way group: cluster / therapy
  merged_df <- merged_df %>%
    mutate(group = paste0(Cluster, " / ", therapy))
  
  # Filter small groups
  merged_df_filtered <- merged_df %>%
    group_by(group) %>%
    mutate(n_group = n()) %>%
    ungroup() %>%
    filter(n_group >= min_group_size)
  
  fit <- survfit(Surv(survival_time_months, subject_is_deceased) ~ group, data = merged_df_filtered)
  names(fit$strata) <- gsub("^group=", "", names(fit$strata))
  
  # Pairwise log-rank between all groups
  pairwise_results <- pairwise_survdiff(
    Surv(survival_time_months, subject_is_deceased) ~ group,
    data = merged_df_filtered,
    p.adjust.method = "BH"
  )
  
  pairwise_tidy <- as.data.frame(
    as.table(pairwise_results$p.value)
  )
  
  names(pairwise_tidy) <- c(
    "group1",
    "group2",
    "padj"
  )
  
  
  pairwise_tidy <- pairwise_tidy %>%
    
    filter(!is.na(padj)) %>%
    
    mutate(
      
      sig = case_when(
        
        padj < 0.001 ~ "***",
        
        padj < 0.01  ~ "**",
        
        padj < 0.05  ~ "*",
        
        TRUE         ~ "ns"
        
      )
      
    ) %>%
    
    arrange(padj)
  
  
  list(merged_df = merged_df_filtered, fit = fit, pairwise_pvals = pairwise_tidy)
}