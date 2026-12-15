cox_reg_factScore_immune<- function(morphology,metaData2,factor_score,factor=NULL,min_group_size=10,clust_name=NULL)
{
  clust_name=NULL
  library(survival)
  library(survminer)
  library(lubridate)
  library(dplyr)
  
  metaData2_filt=metaData2[,c("patient_id","sample_id","sample_collection_date","subject_deceased_date","subject_is_deceased","subject_last_known_alive_date_curated","subject_last_known_alive_date","subject_age_at_diagnosis","subject_initial_diagnosis_date","subject_last_known_date")]
  dim(metaData2_filt)
  
  metaData2_filt=unique(metaData2_filt)
  dim(metaData2_filt)
  merged_df <- merge(morphology, metaData2_filt, by = "patient_id",all=T)
  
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
  factor_score_filt=factor_score[,c("patient_id",factor)]
  colnames(factor_score_filt)=c("patient_id","factor_score")
  merged_df <- merge(merged_df,factor_score_filt,by="patient_id")
  cat("Patients in survival analysis:", nrow(merged_df), "\n\n")
  
  surv_obj <- Surv(time = merged_df$survival_time_days, event = merged_df$subject_is_decease)
  
  
  
  # if(is.null(clust_name))
  #   clust_name=c( "low-score","high-score")
  # 
  # merged_df$clusters <- factor(merged_df$clusters, levels = c(1, 2), labels = clust_name)
  
  #merged_df$therapy_class_group
  
  # metadata2=metaData2[,c(3,21)]
  # dim(metadata2)
  # metadata2=unique(metadata2)
  # 
  # metadata2_clean = na.omit(metadata2)
  # 
  # metadata_for_encoding <- metadata2_clean[, -which(names(metadata2_clean) == "patient_id")]
  # metadata_for_encoding[] <- lapply(metadata_for_encoding, as.factor)
  # #encoded_matrix <- model.matrix(~ . - 1, data = metadata_for_encoding)
  # encoded_matrix <- model.matrix(~ ., data = metadata_for_encoding)[,-1]
  
  
  #covar_mat=metaData2[,c("patient_id","sample_source","sample_disease_stage_group")]
  covar_mat=metaData2[,c("patient_id","sample_source","sample_disease_stage_group","analysis_infiltration_b_cells","analysis_infiltration_cd4_cells","analysis_infiltration_cd8_cells","analysis_infiltration_nk_cells","analysis_infiltration_macrophage_cells","analysis_infiltration_immune_cells")]
  
  #covar_mat=metaData2[,c("patient_id","sample_source","sample_disease_stage_group","analysis_immune_infiltration_b_cell","analysis_immune_infiltration_cd4_cell","analysis_immune_infiltration_cd8_cell","analysis_immune_infiltration_nk_cell","analysis_immune_infiltration_macrophages","analysis_immune_infiltration")]
  
  colnames(covar_mat)[4:9]=c("B_inf","CD4_inf","CD8_inf","NK_inf","Mac._inf","Imm._inf")
  
  
  # covar_mat=metaData2[,c("patient_id","sample_source","sample_disease_stage_group","analysis_immune_infiltration")]
  # 
  # colnames(covar_mat)[4:4]=c("Imm._inf")
  
  
  #colnames(covar_mat)[4:8]=c("B_inf","CD4_inf","CD8_inf","NK_inf","Imm._inf")
  
  # covar_mat=metaData2[,c("patient_id","sample_source","sample_disease_stage_group","analysis_immune_infiltration_b_cell","analysis_immune_infiltration_cd4_cell","analysis_immune_infiltration_cd8_cell","analysis_immune_infiltration_nk_cell","analysis_immune_infiltration_macrophages")]
  # 
  # colnames(covar_mat)[4:8]=c("B_inf","CD4_inf","CD8_inf","NK_inf","Mac._inf")
  
  
  
  # covar_mat=metaData2[,c("patient_id","sample_source","sample_disease_stage_group","analysis_infiltration_immune_cells")]
  # colnames(covar_mat)[4]=c("Imm._inf")
  
  
  dim(covar_mat)
  covar_mat=unique(covar_mat)
  dim(covar_mat)
  ind_blood=which(covar_mat$sample_source=="Blood")
  ind_Unknown=which(covar_mat$sample_source=="Unknown Site")
  covar_mat=covar_mat[-c(ind_blood,ind_Unknown),]
  dim(covar_mat)
  length(which(is.na(covar_mat$sample_disease_stage_group)))
  length(which(covar_mat$sample_disease_stage_group=="Extensive"))
  unique(covar_mat$sample_disease_stage_group)
  covar_mat_clean=na.omit(covar_mat)
  covar_mat_clean=covar_mat_clean[-which(covar_mat_clean$sample_disease_stage_group=="Extensive"),]
  covar_mat_clean=covar_mat_clean[-which(covar_mat_clean$sample_disease_stage_group=="Limited"),]
  library(stringr)
  covar_mat_clean$sample_disease_stage_group <- str_extract(covar_mat_clean$sample_disease_stage_group, "Stage\\s*\\d+")
  
  dim(covar_mat_clean)
  #covar_mat_clean=merge(merged_df)
  
  merged_df_metadata2=merge(merged_df[,c("patient_id","subject_is_deceased","survival_time_days","factor_score","subject_age_at_diagnosis","subject_sex","cohort_id")],covar_mat_clean, by ="patient_id")
  merged_df_metadata2$subject_age_at_diagnosis=as.numeric(merged_df_metadata2$subject_age_at_diagnosis)
  
  rownames(merged_df_metadata2)=merged_df_metadata2$patient_id
  patId=which(colnames(merged_df_metadata2)=="patient_id")
  merged_df_metadata2=merged_df_metadata2[,-c(patId)]
  cleaned_data=clean_cox_data(data = merged_df_metadata2,covariates=c("sample_disease_stage_group","sample_source","cohort_id"),min_group_size = min_group_size)
  if ("sample_source" %in% colnames(cleaned_data))
    cleaned_data$sample_source <- relevel(factor(cleaned_data$sample_source), 
                                          ref = "Primary Tissue")
  
  if ("cohort_id" %in% colnames(cleaned_data))
    cleaned_data$cohort_id <- relevel(factor(cleaned_data$cohort_id), 
                                      ref = "LUAD")
  
  if ("sample_disease_stage_group" %in% colnames(cleaned_data))
    cleaned_data$sample_disease_stage_group <- relevel(factor(cleaned_data$sample_disease_stage_group), 
                                                       ref = "Stage 4")
  
  if ("subject_sex" %in% colnames(cleaned_data))
    cleaned_data$subject_sex <- relevel(factor(cleaned_data$subject_sex), 
                                        ref = "Female")   # or "Male" 
  
  if ("sample_status_metastatic" %in% colnames(cleaned_data))
    cleaned_data$sample_status_metastatic <- relevel(factor(cleaned_data$sample_status_metastatic), 
                                                     ref = "Pre-metastatic")
  if ("therapy" %in% colnames(cleaned_data))
    cleaned_data$therapy <- relevel(factor(cleaned_data$therapy), 
                                    ref = "Chemotherapy + Immunotherapy (IO) Checkpoint Inhibitor")
  dim(cleaned_data)
  surv_obj <- Surv(time = cleaned_data$survival_time_days,
                   event = cleaned_data$subject_is_deceased)
  
  all_covariates <- setdiff(colnames(cleaned_data),
                            c( "survival_time_days", "subject_is_deceased"))
  
  formula_str <- paste("surv_obj ~", paste(all_covariates, collapse = " + "))
  cox_formula <- as.formula(formula_str)
  
  var <- names(which(sapply(cleaned_data, function(x) length(unique(x))) == 1))
  
  if (length(var) > 0) {
    for (v in var) {
      cox_formula <- update(cox_formula, paste(". ~ . -", v))
    }
  }
  
  
  library(car)
  library(survival)
  
  cox_model <- coxph(cox_formula, data = cleaned_data)
  summary_cox <- summary(cox_model)
  coef_table <- summary_cox$coefficients
  #print(vif(cox_model))
  
  res=list("coef_table"=coef_table,"cox_model"=cox_model)
  return(res)
  
  
}


clean_cox_data <- function(data, covariates,
                           min_group_size = 10) {
  
  data_clean <- data
  
  for (covar in covariates) {
    
    if (!covar %in% colnames(data_clean)) next
    
    vec <- data_clean[[covar]]
    freq <- table(vec)
    
    # identify rare levels
    rare_levels <- names(freq[freq < min_group_size])
    
    # remove patients belonging to rare levels
    data_tmp <- data_clean[!(data_clean[[covar]] %in% rare_levels), ]
    
    # check if covariate still has >= 2 levels
    if (length(unique(data_tmp[[covar]])) < 2) {
      # drop covariate entirely (remove column)
      data_clean[[covar]] <- NULL
    } else {
      # keep cleaned version
      data_clean <- data_tmp
    }
  }
  
  return(data_clean)
}
