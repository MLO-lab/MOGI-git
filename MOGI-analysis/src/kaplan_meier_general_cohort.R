KM_general_cohort<- function(morphology,metaData2,min_group_size=10)
{
  
  library(survival)
  library(survminer)
  library(lubridate)
  library(dplyr)
  
  metaData2_filt=metaData2[,c("patient_id","sample_id","sample_collection_date","subject_deceased_date","subject_is_deceased","subject_last_known_alive_date_curated","subject_last_known_alive_date","subject_age_at_diagnosis","subject_initial_diagnosis_date","subject_last_known_date")]
  dim(metaData2_filt)
  
  metaData2_filt=unique(metaData2_filt)
  dim(metaData2_filt)
  merged_df <- merge(morphology, metaData2_filt, by = "patient_id")
  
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
  
  surv_obj <- Surv(time = merged_df$survival_time_months, event = merged_df$subject_is_deceased)
  
  
  
  merged_df$Cluster <- factor(merged_df$Cluster)
  cluster_levels <- unique(merged_df$Cluster)
  
  
  library(survminer)
  library(survival)
  
  # Create combined grouping variable
  merged_df <- merged_df %>%
    mutate(group = paste0(cohort_id, " / ", Cluster))
  
  small_groups <- merged_df %>%
    group_by(cohort_id, Cluster) %>%
    mutate(n_group = n()) %>%
    ungroup() %>%
    filter(n_group < min_group_size) %>%
    distinct(cohort_id, Cluster, n_group)
  
  print(small_groups)  # check which groups will be removed
  
  # Filter them out
  merged_df_filtered <- merged_df %>%
    group_by(cohort_id, Cluster) %>%
    mutate(n_group = n()) %>%
    ungroup() %>%
    filter(n_group >= min_group_size)
  
  # Recreate group variable on filtered data
  merged_df_filtered <- merged_df_filtered %>%
    mutate(group = paste0(cohort_id, " / ", Cluster))
  
  
  # Fit model with all 6 groups
  fit <- survfit(Surv(survival_time_months, subject_is_deceased) ~ group, data = merged_df_filtered)
  names(fit$strata) <- gsub("^group=", "", names(fit$strata))
  
  # Define colors per group
  # group_colors <- c(
  #   "LUAD / high-hidden" = "#C2007A",   # dark pink
  #   "LUAD / low-hidden"  = "#6AAED6",   # dark blue
  #   "LUSC / high-hidden" = "#FF69B4",   # light pink
  #   "LUSC / low-hidden"  = "#9DC3E6",   # light blue
  #   "SCLC / high-hidden" = "#7B0040",   # deep pink
  #   "SCLC / low-hidden"  = "#1F4E79"    # deep blue
  # )
  # 
  
  
  
  pairwise_results <- pairwise_survdiff(
    Surv(survival_time_months, subject_is_deceased) ~ group,
    data = merged_df_filtered,
    p.adjust.method = "BH"
  )
  
  # Print the matrix
  #print(pairwise_results)
  
  # Tidy into a readable table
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
  # 
  # View(pairwise_tidy)
  res=list("merged_df"=merged_df_filtered,"fit"=fit,"pairwise_pvals"=pairwise_tidy)
  return(res)
}


