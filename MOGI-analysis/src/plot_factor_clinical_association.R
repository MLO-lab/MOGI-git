plot_factor_clinical_association <- function(factor_matrix,
                                             meta2_filt_clean,
                                             meta2_segment = NULL,
                                             meta2_therapy = NULL,
                                             immune_data   = NULL) {
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  
  factor_cols <- factor(colnames(factor_matrix[,-1]),
                        levels = colnames(factor_matrix[,-1]))
  
  # ===================== Helper: bin factor scores into tertiles =====================
  bin_factors <- function(df) {
    for (fac in as.character(factor_cols)) {
      df[[paste0(fac, "_group")]] <- cut(
        df[[fac]],
        breaks   = quantile(df[[fac]], probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
        labels   = c("Low", "Medium", "High"),
        include.lowest = TRUE
      )
    }
    df
  }
  
  # ===================== Helper: run tests (continuous KW) =====================
  run_tests <- function(df, cat_vars, con_vars) {
    results <- list()
    
    for (fac in as.character(factor_cols)) {
      for (var in cat_vars) {
        tmp <- df[!is.na(df[[var]]) & !is.na(df[[fac]]), ]
        if (length(unique(tmp[[var]])) < 2) next
        pval <- kruskal.test(tmp[[fac]] ~ factor(tmp[[var]]))$p.value
        results[[paste0(fac, "__", var)]] <- data.frame(
          factor  = fac, variable = var,
          type    = "categorical", test = "KW",
          p_value = pval, r = NA
        )
      }
      for (var in con_vars) {
        tmp <- df[!is.na(df[[var]]) & !is.na(df[[fac]]), ]
        ct  <- cor.test(tmp[[fac]], as.numeric(tmp[[var]]), method = "spearman")
        results[[paste0(fac, "__", var)]] <- data.frame(
          factor  = fac, variable = var,
          type    = "continuous", test = "Spearman",
          p_value = ct$p.value, r = ct$estimate
        )
      }
    }
    
    bind_rows(results) %>%
      mutate(
        padj       = p.adjust(p_value, method = "BH"),
        stars      = case_when(
          padj < 0.001 ~ "***",
          padj < 0.01  ~ "**",
          padj < 0.05  ~ "*",
          TRUE         ~ ""
        ),
        log10_padj = -log10(padj),
        sig        = padj < 0.05
      )
  }
  
  # ===================== Helper: heatmap (-log10 padj) =====================
  make_heatmap <- function(res_df, title, subtitle) {
    res_df$factor <- factor(res_df$factor, levels = rev(levels(factor_cols)))
    ggplot(res_df, aes(x = variable, y = factor, fill = log10_padj)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = stars), size = 3, vjust = 0.75) +
      scale_fill_gradient(low = "grey95", high = "#C2007A",
                          name = expression(-log[10]("adj. p"))) +
      labs(title = title, subtitle = subtitle, x = "", y = "") +
      theme_classic(base_size = 12) +
      theme(axis.text.x   = element_text(angle = 45, hjust = 1, size = 10),
            axis.text.y   = element_text(size = 9),
            plot.title    = element_text(face = "bold", size = 13),
            plot.subtitle = element_text(size = 8, color = "grey40"))
  }
  
  # ===================== Helper: correlation heatmap (r) =====================
  make_cor_heatmap <- function(res_df, title, subtitle) {
    res_df$factor <- factor(res_df$factor, levels = rev(levels(factor_cols)))
    ggplot(res_df, aes(x = variable, y = factor, fill = r)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = stars), size = 3, vjust = 0.75) +
      scale_fill_gradient2(low = "#0F69AF", mid = "white", high = "#C2007A",
                           midpoint = 0, limits = c(-1, 1), name = "Spearman r") +
      labs(title = title, subtitle = subtitle, x = "", y = "") +
      theme_classic(base_size = 12) +
      theme(axis.text.x   = element_text(angle = 45, hjust = 1, size = 10),
            axis.text.y   = element_text(size = 9),
            plot.title    = element_text(face = "bold", size = 13),
            plot.subtitle = element_text(size = 8, color = "grey40"))
  }
  
  # ===================== Helper: stacked bar (binned) =====================
  make_stacked_bar <- function(df_binned, cat_vars, test_results, title, subtitle) {
    plots <- list()
    
    for (var in cat_vars) {
      # get significance label for this variable
      sig_label <- test_results %>%
        dplyr::filter(variable == var) %>%
        dplyr::select(factor, stars, padj) %>%
        dplyr::mutate(
          sig_text = paste0("adj. p = ", signif(padj, 2), " ", stars)
        )
      
      for (fac in as.character(factor_cols)) {
        group_col <- paste0(fac, "_group")
        tmp       <- df_binned[!is.na(df_binned[[var]]) &
                                 !is.na(df_binned[[group_col]]), ]
        
        label <- sig_label$sig_text[sig_label$factor == fac]
        if (length(label) == 0) label <- ""
        
        pdata <- tmp %>%
          dplyr::count(Cluster = .data[[group_col]], .data[[var]]) %>%
          dplyr::group_by(Cluster) %>%
          dplyr::mutate(pct = n / sum(n) * 100,
                        Cluster = factor(Cluster, levels = c("Low","Medium","High"))) %>%
          dplyr::ungroup()
        
        p <- ggplot(pdata, aes(x = Cluster, y = pct, fill = .data[[var]])) +
          geom_bar(stat = "identity", color = "white", linewidth = 0.3) +
          scale_y_continuous(labels = scales::percent_format(scale = 1)) +
          labs(title    = paste0(fac, " ~ ", var),
               subtitle = label,
               x = "", y = "%", fill = var) +
          theme_classic(base_size = 10) +
          theme(
            axis.text.x   = element_text(angle = 45, hjust = 1, size = 8),
            plot.title    = element_text(face = "bold", size = 9),
            plot.subtitle = element_text(size = 7, color = "grey40"),
            legend.text   = element_text(size = 7),
            legend.key.size = unit(0.3, "cm")
          )
        
        plots[[paste0(fac, "__", var)]] <- p
      }
    }
    
    # Combine all into one grid
    patchwork::wrap_plots(plots, ncol = length(as.character(factor_cols))) +
      patchwork::plot_annotation(
        title    = title,
        subtitle = subtitle,
        theme    = theme(plot.title    = element_text(size = 13, face = "bold"),
                         plot.subtitle = element_text(size = 9, color = "grey40"))
      )
  }
  
  # ===================== PANEL 1: Core clinical =====================
  df1       <- merge(factor_matrix, meta2_filt_clean, by = "patient_id")
  df1_bin   <- bin_factors(df1)
  cat_vars1 <- intersect(c("Sex","Metastatic_Status","Stage",
                           "Sample_Source","Site_level","Age_Group"),
                         colnames(df1))
  con_vars1 <- intersect("Age", colnames(df1))
  n1        <- length(unique(df1$patient_id))
  
  res1             <- run_tests(df1, cat_vars1, con_vars1)
  panel1           <- make_heatmap(res1,
                                   title    = "Factor ~ Core Clinical",
                                   subtitle = paste0("KW | Spearman (Age) | BH-adjusted  (n = ", n1, ")"))
  panel1_stacked   <- make_stacked_bar(df1_bin, cat_vars1, res1,
                                       title    = "Factor Score (Low/Med/High) ~ Clinical",
                                       subtitle = paste0("Tertile binning | KW adj. p  (n = ", n1, ")"))
  
  # ===================== PANEL 2: Segment =====================
  panel2         <- NULL
  panel2_stacked <- NULL
  stats2         <- NULL
  if (!is.null(meta2_segment)) {
    df2    <- merge(factor_matrix, meta2_segment, by = "patient_id")
    df2_bin <- bin_factors(df2)
    n2     <- length(unique(df2$patient_id))
    res2   <- run_tests(df2, cat_vars = "patient_segment_n30", con_vars = c())
    panel2 <- make_heatmap(res2,
                           title    = "Factor ~ Segment",
                           subtitle = paste0("KW | BH-adjusted  (n = ", n2, ")"))
    panel2_stacked <- make_stacked_bar(df2_bin, "patient_segment_n30", res2,
                                       title    = "Factor Score (Low/Med/High) ~ Segment",
                                       subtitle = paste0("Tertile binning  (n = ", n2, ")"))
    stats2 <- res2
  }
  
  # ===================== PANEL 3: Therapy =====================
  panel3         <- NULL
  panel3_stacked <- NULL
  stats3         <- NULL
  if (!is.null(meta2_therapy)) {
    df3     <- merge(factor_matrix, meta2_therapy, by = "patient_id")
    df3_bin <- bin_factors(df3)
    n3      <- length(unique(df3$patient_id))
    res3    <- run_tests(df3, cat_vars = "therapy_class_group", con_vars = c())
    panel3  <- make_heatmap(res3,
                            title    = "Factor ~ Therapy",
                            subtitle = paste0("KW | BH-adjusted  (n = ", n3, ")"))
    panel3_stacked <- make_stacked_bar(df3_bin, "therapy_class_group", res3,
                                       title    = "Factor Score (Low/Med/High) ~ Therapy",
                                       subtitle = paste0("Tertile binning  (n = ", n3, ")"))
    stats3 <- res3
  }
  
  # ===================== PANEL 4: Immune infiltration =====================
  panel4 <- NULL
  stats4 <- NULL
  if (!is.null(immune_data)) {
    immune_cols <- setdiff(colnames(immune_data), "patient_id")
    df4         <- merge(factor_matrix, immune_data, by = "patient_id")
    n4          <- length(unique(df4$patient_id))
    
    results4 <- list()
    for (fac in as.character(factor_cols)) {
      for (imm in immune_cols) {
        tmp <- df4[!is.na(df4[[imm]]) & !is.na(df4[[fac]]), ]
        ct  <- cor.test(tmp[[fac]], tmp[[imm]], method = "spearman")
        results4[[paste0(fac, "__", imm)]] <- data.frame(
          factor  = fac, variable = imm,
          type    = "immune", test = "Spearman",
          p_value = ct$p.value, r = ct$estimate
        )
      }
    }
    
    stats4 <- bind_rows(results4) %>%
      mutate(
        padj  = p.adjust(p_value, method = "BH"),
        stars = case_when(
          padj < 0.001 ~ "***",
          padj < 0.01  ~ "**",
          padj < 0.05  ~ "*",
          TRUE         ~ ""
        ),
        sig = padj < 0.05
      )
    
    panel4 <- make_cor_heatmap(stats4,
                               title    = "Factor ~ Immune Infiltration",
                               subtitle = paste0("Spearman | BH-adjusted  (n = ", n4, ")"))
  }
  
  return(list(
    # Significance heatmaps
    panel_clinical  = panel1,
    panel_segment   = panel2,
    panel_therapy   = panel3,
    panel_immune    = panel4,
    # Stacked bar (binned)
    panel_clinical_stacked = panel1_stacked,
    panel_segment_stacked  = panel2_stacked,
    panel_therapy_stacked  = panel3_stacked,
    # Statistics
    stats_clinical  = res1,
    stats_segment   = stats2,
    stats_therapy   = stats3,
    stats_immune    = stats4
  ))
}