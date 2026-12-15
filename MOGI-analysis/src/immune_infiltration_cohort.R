immune_infiltration_cohort<-function(metaData2,morphology_cluster,name,min_group_size=10,cluster_colors = NULL){
  library(tidyr)
  df_filtered <- metaData2 %>%
    filter(patient_id %in% morphology_cluster$patient_id)
  immuneTab=df_filtered[,c(1,3,12,43:48)]
  prev_colname=colnames(immuneTab)
  
  
  temp=c("cohort_id","patient_id","collection_date","Imm","B","CD4","CD8","Mac.","NK")
  
  # immuneTab <- df_filtered[, c("cohort_id", "patient_id", "sample_collection_date", "analysis_immune_infiltration","analysis_immune_infiltration_b_cell",
  #                              "analysis_immune_infiltration_cd4_cell","analysis_immune_infiltration_cd8_cell","analysis_immune_infiltration_macrophages","analysis_immune_infiltration_nk_cell")]
  # 
  # prev_colname <- colnames(immuneTab)
  # 
  
  #temp=c("cohort_id","patient_id","stat_metastatic","collection_date","Imm","B","CD4","CD8","Mac.","NK")
  #temp=c("cohort_id","patient_id","collection_date","Imm","B","CD4","CD8","Mac.","NK")
  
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
    pivot_longer(cols = -c(Cluster,cohort_id, patient_id,collection_date), names_to = "Immune_Cell", values_to = "Infiltration")
  
  
  
  
  
  library(ggplot2)
  library(dplyr)
  
  
  
  group_sizes <- long_df %>%
    group_by(cohort_id, Cluster, Immune_Cell) %>%
    mutate(n_group = n()) %>%
    ungroup()
  
  df_violin <- group_sizes %>% filter(n_group >= min_group_size)
  
  p=ggplot(df_violin, aes(x = cohort_id, y = Infiltration, fill = Cluster)) +
    geom_violin(trim = FALSE, alpha = 0.7, position = position_dodge(0.8)) +
    geom_boxplot(width = 0.15, position = position_dodge(0.8), outlier.size = 0.5) +
    facet_wrap(~ Immune_Cell, scales = "free_y") +
    scale_fill_manual(values = cluster_colors) +
    theme_bw() +
    labs(title = "Immune Infiltration by Cluster and Subtype",
         x = "Subtype (cohort_id)", y = "Infiltration Score") +
    theme(strip.background = element_rect(fill = "grey90"),
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  long_df_filt <- long_df %>%
    group_by(cohort_id, Cluster, Immune_Cell) %>%
    filter(n() >= min_group_size) %>%
    ungroup()
  
  clust=unique(long_df_filt$Cluster)
  
  
  tidy_pairwise <- function(dat, cluster_value) {
    
    dat %>%
      filter(Cluster == cluster_value) %>%
      group_by(Immune_Cell) %>%
      group_modify(~ {
        
        # Need at least 2 cohort groups for a comparison
        if (dplyr::n_distinct(.x$cohort_id) < 2) {
          return(tibble::tibble(
            group1 = character(),
            group2 = character(),
            padj = numeric()
          ))
        }
        
        pw <- tryCatch(
          pairwise.wilcox.test(
            .x$Infiltration,
            .x$cohort_id,
            p.adjust.method = "BH",
            exact = FALSE
          )$p.value,
          error = function(e) NULL
        )
        
        if (is.null(pw) || length(pw) == 0) {
          return(tibble::tibble(
            group1 = character(),
            group2 = character(),
            padj = numeric()
          ))
        }
        
        # Convert p-value matrix to long format robustly
        out <- as.data.frame(as.table(pw))
        
        # Don't depend on Var1 / Var2 / Freq names
        names(out) <- c("group1", "group2", "padj")
        
        out %>%
          filter(!is.na(padj))
      }) %>%
      ungroup() %>%
      mutate(
        Cluster = cluster_value,
        sig = case_when(
          padj < 0.001 ~ "***",
          padj < 0.01  ~ "**",
          padj < 0.05  ~ "*",
          TRUE         ~ "ns"
        )
      )
  }
  
  
  pairwise_high_tidy <- tidy_pairwise(
    
    long_df_filt,
    
    clust[1]
    
  )
  
  pairwise_low_tidy <- tidy_pairwise(
    
    long_df_filt,
    
    clust[2]
    
  )
  
  
  
  # # Between subtypes for HIGH-HIDDEN
  # pairwise_high_tidy <- long_df_filt %>%
  #   filter(Cluster == clust[1]) %>%
  #   group_by(Immune_Cell) %>%
  #   summarise(
  #     pw_results = list(tryCatch(
  #       pairwise.wilcox.test(Infiltration, cohort_id,
  #                            p.adjust.method = "BH", exact = FALSE)$p.value,
  #       error = function(e) NULL
  #     )),
  #     .groups = "drop"
  #   ) %>%
  #   rowwise() %>%
  #   mutate(tidy_pw = list(
  #     if (!is.null(pw_results)) {
  #       as.data.frame(as.table(pw_results)) %>%
  #         rename(group1 = Var1, group2 = Var2, padj = Freq) %>%
  #         filter(!is.na(padj))
  #     }
  #   )) %>%
  #   select(Immune_Cell, tidy_pw) %>%
  #   tidyr::unnest(tidy_pw) %>%
  #   mutate(Cluster = clust[1],
  #          sig = case_when(padj < 0.001 ~ "***",
  #                          padj < 0.01  ~ "**",
  #                          padj < 0.05  ~ "*",
  #                          TRUE         ~ "ns"))
  # 
  # 
  # 
  # # Between subtypes for LOW-HIDDEN (same structure)
  # pairwise_low_tidy <- long_df_filt %>%
  #   filter(Cluster == clust[2]) %>%
  #   group_by(Immune_Cell) %>%
  #   summarise(
  #     pw_results = list(tryCatch(
  #       pairwise.wilcox.test(Infiltration, cohort_id,
  #                            p.adjust.method = "BH", exact = FALSE)$p.value,
  #       error = function(e) NULL
  #     )),
  #     .groups = "drop"
  #   ) %>%
  #   rowwise() %>%
  #   mutate(tidy_pw = list(
  #     if (!is.null(pw_results)) {
  #       as.data.frame(as.table(pw_results)) %>%
  #         rename(group1 = Var1, group2 = Var2, padj = Freq) %>%
  #         filter(!is.na(padj))
  #     }
  #   )) %>%
  #   select(Immune_Cell, tidy_pw) %>%
  #   tidyr::unnest(tidy_pw) %>%
  #   mutate(Cluster = clust[2],
  #          sig = case_when(padj < 0.001 ~ "***",
  #                          padj < 0.01  ~ "**",
  #                          padj < 0.05  ~ "*",
  #                          TRUE         ~ "ns"))
  
  # Combine and export
  all_between <- bind_rows(pairwise_high_tidy, pairwise_low_tidy)
  #write.csv(all_between, "stats_between_subtypes_by_cluster.csv", row.names = FALSE)
  
  all_between_filt=all_between %>%
    filter(padj <0.07)
  
  within_stats <- long_df_filt %>%
    group_by(Immune_Cell, cohort_id) %>%
    filter(all(c(clust[1], clust[2]) %in% Cluster)) %>%  # both clusters present
    summarise(
      n_high = sum(Cluster == clust[1]),
      n_low  = sum(Cluster == clust[2]),
      median_high = median(Infiltration[Cluster == clust[1]], na.rm = TRUE),
      median_low  = median(Infiltration[Cluster == clust[2]],  na.rm = TRUE),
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
    arrange(Immune_Cell, cohort_id)
  
  #print(within_stats)
  #write.csv(within_stats, "stats_high_vs_low_within_subtype.csv", row.names = FALSE)
  within_stats_filt=within_stats %>%
    filter(padj <0.07)
  
  return(list(plot=p,within_stats=within_stats,between_cohort=all_between))
}
