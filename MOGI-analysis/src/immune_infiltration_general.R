immune_infiltration_general<- function(metaData2, morphology_cluster, name, min_group_size = 10, cluster_colors = NULL) {
  library(tidyr)
  library(ggplot2)
  library(dplyr)
  
  df_filtered <- metaData2 %>%
    filter(patient_id %in% morphology_cluster$patient_id)
  
  immuneTab <- df_filtered[, c(1, 3, 12, 43:48)]
  # immuneTab <- df_filtered[, c("cohort_id", "patient_id", "sample_collection_date", "analysis_immune_infiltration","analysis_immune_infiltration_b_cell",
  #                              "analysis_immune_infiltration_cd4_cell","analysis_immune_infiltration_cd8_cell","analysis_immune_infiltration_macrophages","analysis_immune_infiltration_nk_cell")]
  #  
  prev_colname <- colnames(immuneTab)
  
  
  #temp=c("cohort_id","patient_id","stat_metastatic","collection_date","Imm","B","CD4","CD8","Mac.","NK")
  temp=c("cohort_id","patient_id","collection_date","Imm","B","CD4","CD8","Mac.","NK")
  names(temp) <- prev_colname
  colnames(immuneTab) <- temp
  
  immuneTab <- na.omit(immuneTab)
  immuneTab <- unique(immuneTab)
  
  merged_df <- merge(immuneTab, morphology_cluster[, c("patient_id", "Cluster")], by = "patient_id")
  merged_df$Cluster <- as.factor(merged_df$Cluster)
  rownames(merged_df) <- merged_df$patient_id
  
  long_df <- merged_df %>%
    pivot_longer(
      cols = -c(Cluster, cohort_id, patient_id, collection_date),
      names_to = "Immune_Cell",
      values_to = "Infiltration"
    )
  
  clust <- unique(long_df$Cluster)
  
  group_sizes <- long_df %>%
    group_by(Cluster, Immune_Cell) %>%
    mutate(n_group = n()) %>%
    ungroup()
  
  df_violin <- group_sizes %>% filter(n_group >= min_group_size)
  
  
  p <- ggplot(df_violin, aes(x = Cluster, y = Infiltration, fill = Cluster)) +
    geom_violin(trim = FALSE, alpha = 0.7, position = position_dodge(0.8)) +
    geom_boxplot(width = 0.15, position = position_dodge(0.8), outlier.size = 0.5) +
    facet_wrap(~ Immune_Cell, scales = "free_y") +
    scale_fill_manual(values = cluster_colors) +
    theme_bw() +
    labs(title = "Immune Infiltration by Cluster",
         x = "Cluster", y = "Infiltration Score") +
    theme(strip.background = element_rect(fill = "grey90"),
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  within_stats <- long_df %>%
    group_by(Immune_Cell) %>%
    summarise(
      n_high = sum(Cluster == clust[1]),
      n_low  = sum(Cluster == clust[2]),
      median_high = median(Infiltration[Cluster == clust[1]], na.rm = TRUE),
      median_low  = median(Infiltration[Cluster == clust[2]], na.rm = TRUE),
      p_value = tryCatch(
        wilcox.test(Infiltration[Cluster == clust[1]],
                    Infiltration[Cluster == clust[2]],
                    exact = FALSE)$p.value,
        error = function(e) NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(padj = p.adjust(p_value, method = "BH"),
           sig  = case_when(padj < 0.001 ~ "***",
                            padj < 0.01  ~ "**",
                            padj < 0.05  ~ "*",
                            TRUE         ~ "ns")) %>%
    arrange(Immune_Cell)
  
  within_stats_filt <- within_stats %>% filter(padj < 0.07)
  y_pos <- df_violin %>%
    group_by(Immune_Cell) %>%
    summarise(y_pos = max(Infiltration, na.rm = TRUE) * 1.05, .groups = "drop")
  
  label_df <- within_stats %>%
    mutate(label = paste0("padj=", signif(padj, 2))) %>%
    left_join(y_pos, by = "Immune_Cell")
  
  p <- p +
    geom_text(data = label_df,
              aes(x = 1.5, y = y_pos, label = label),
              inherit.aes = FALSE,
              size = 3, fontface = "italic")
  
  return(list(plot = p, within_stats = within_stats))
}