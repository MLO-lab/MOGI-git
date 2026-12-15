immune_infiltration_consCluster <- function(new_metaData2_complete, morphology_cluster,
                                            name, cluster_colors = NULL) {
  library(tidyr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  
  # ===================== Data Preparation =====================
  df_filtered <- new_metaData2_complete %>%
    filter(patient_id %in% morphology_cluster$patient_id)
  
  immuneTab    <- df_filtered[, c(1, 3, 11, 12, 43:48)]
  prev_colname <- colnames(immuneTab)
  
  
  temp=c("cohort_id","patient_id","stat_metastatic","collection_date","Imm","B","CD4","CD8","Mac.","NK")
  names(temp)=prev_colname
  names(temp)       <- prev_colname
  colnames(immuneTab) <- temp
  immuneTab         <- na.omit(unique(immuneTab))
  
  merged_df <- merge(immuneTab,
                     morphology_cluster[, c("patient_id","Cluster")],
                     by = "patient_id")
  merged_df$Cluster <- factor(merged_df$Cluster)
  
  long_df <- merged_df %>%
    pivot_longer(
      cols      = -c(Cluster, cohort_id, patient_id, stat_metastatic, collection_date),
      names_to  = "Immune_Cell",
      values_to = "Infiltration"
    )
  
  # ===================== Pairwise Wilcoxon (BH-adjusted) =====================
  pairwise_df <- long_df %>%
    group_by(Immune_Cell) %>%
    summarise(
      pairwise = list({
        pw     <- pairwise.wilcox.test(Infiltration, Cluster,
                                       p.adjust.method = "BH")
        pw_mat <- pw$p.value    # already BH-adjusted
        
        pw_long <- as.data.frame(as.table(pw_mat)) %>%
          setNames(c("group1", "group2", "padj")) %>%
          filter(!is.na(padj))
        
        # mirror to make full symmetric matrix
        pw_mirror        <- pw_long
        pw_mirror$group1 <- pw_long$group2
        pw_mirror$group2 <- pw_long$group1
        bind_rows(pw_long, pw_mirror)
      }),
      .groups = "drop"
    ) %>%
    tidyr::unnest(pairwise) %>%
    mutate(
      log10_padj = -log10(padj),
      sig_label  = case_when(
        padj < 0.001 ~ "***",
        padj < 0.01  ~ "**",
        padj < 0.05  ~ "*",
        TRUE         ~ ""
      )
    )
  
  # ===================== PLOT 1: Violin =====================
  p_violin <- ggplot(long_df, aes(x = Cluster, y = Infiltration, fill = Cluster)) +
    geom_violin(trim = TRUE, alpha = 0.7, linewidth = 0.3) +
    geom_boxplot(width = 0.15, outlier.shape = NA,
                 fill = "white", alpha = 0.6, linewidth = 0.4) +
    facet_wrap(~ Immune_Cell, scales = "free_y", ncol = 3) +
    labs(
      title    = paste0("Immune Cell Infiltration — ", name),
      subtitle = "Distribution across clusters",
      x        = "",
      y        = "Infiltration Score",
      fill     = "Cluster"
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.x     = element_blank(),
      axis.ticks.x    = element_blank(),
      strip.text      = element_text(face = "bold"),
      legend.position = "bottom"
    )
  
  if (!is.null(cluster_colors))
    p_violin <- p_violin + scale_fill_manual(values = cluster_colors)
  
  # ===================== PLOT 2: Pairwise Heatmap =====================
  p_heatmap <- ggplot(pairwise_df,
                      aes(x = group1, y = group2, fill = log10_padj)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sig_label), size = 3.5, vjust = 0.75) +
    facet_wrap(~ Immune_Cell, ncol = 3) +
    scale_fill_gradient(
      low  = "grey95",
      high = "#C2007A",
      name = expression(-log[10]("padj"))
    ) +
    labs(
      title    = paste0("Pairwise Wilcoxon — ", name),
      subtitle = "BH-adjusted | * padj < 0.05   ** < 0.01   *** < 0.001",
      x        = "",
      y        = ""
    ) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.x   = element_text(angle = 45, hjust = 1),
      strip.text    = element_text(face = "bold"),
      panel.spacing = unit(0.8, "lines")
    )
  
  # ===================== Combine =====================
  combined <- p_violin / p_heatmap +
    plot_layout(heights = c(2, 1.5)) +
    plot_annotation(
      title = paste0("Immune Cell Infiltration — ", name),
      theme = theme(plot.title = element_text(size = 15, face = "bold"))
    )
  
  return(list(
    violin   = p_violin,
    heatmap  = p_heatmap,
    combined = combined
  ))
}