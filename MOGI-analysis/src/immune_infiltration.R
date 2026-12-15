immune_infiltration<-function(new_metaData2_complete,morphology_cluster,name,cluster_colors = NULL){
  library(tidyr)
  df_filtered <- new_metaData2_complete %>%
    filter(patient_id %in% morphology_cluster$patient_id)
  immuneTab=df_filtered[,c(1,3,11,12,43:48)]
  prev_colname=colnames(immuneTab)
  
  temp=c("cohort_id","patient_id","stat_metastatic","collection_date","Imm","B","CD4","CD8","Mac.","NK")
  names(temp)=prev_colname
  
  
  # cohort_id                             patient_id 
  # "cohort_id"                           "patient_id" 
  # sample_status_metastatic                 sample_collection_date 
  # "stat_metastatic"                      "collection_date" 
  # analysis_infiltration_immune_cells          analysis_infiltration_b_cells 
  # "immune_cells"                              "b_cells" 
  # analysis_infiltration_cd4_cells        analysis_infiltration_cd8_cells 
  # "cd4_cells"                            "cd8_cells" 
  # analysis_infiltration_macrophage_cells         analysis_infiltration_nk_cells 
  # "macrophage_cells"                             "nk_cells" 
  
  colnames(immuneTab)=temp
  immuneTab=na.omit(immuneTab)
  immuneTab=unique(immuneTab)
  dim(immuneTab)
  #dim(morphology)
  
  length(unique(immuneTab$patient_id))
  
  
  merged_df<-merge(immuneTab, morphology_cluster[,c("patient_id","Cluster")], by = "patient_id")
  
  merged_df$Cluster <- as.factor(merged_df$Cluster)
  rownames(merged_df)=merged_df$patient_id
  
  long_df <- merged_df %>%
    pivot_longer(cols = -c(Cluster,cohort_id, patient_id,stat_metastatic,collection_date), names_to = "Immune_Cell", values_to = "Infiltration")
  
  pvals <- long_df %>%
    group_by(Immune_Cell) %>%
    summarise(
      p_value = wilcox.test(Infiltration ~ Cluster)$p.value
    ) %>%
    mutate(padj = p.adjust(p_value, method = "BH"))
  
  
  # Merge p-values into long_df
  long_df <- long_df %>% left_join(pvals, by = "Immune_Cell")
  
  
  p <- ggplot(long_df, aes(x = Cluster, y = Infiltration, fill = Cluster)) +
    geom_boxplot(outlier.shape = NA) +
    facet_wrap(~ Immune_Cell, scales = "free_y") +
    theme_minimal() +
    labs(title = paste0("Immune Cell Infiltration Across ", name ,"_Clusters"),fill="Cluster") +
    geom_text(
      data = distinct(long_df, Immune_Cell, padj),
      aes(x = 1.5, y = Inf, label = paste0("adj.p = ", signif(padj, 3))),
      vjust = 1.5,
      inherit.aes = FALSE
    ) + theme(text = element_text(size = 13))
  if (!is.null(cluster_colors)) {
    p <- p + scale_fill_manual(values = cluster_colors)
  }
  return(p)
}