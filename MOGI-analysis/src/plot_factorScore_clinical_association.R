plot_factorScore_clinical_association <- function(factor_matrix,
                                                  meta2_filt_clean,
                                                  meta2_segment = NULL,
                                                  meta2_therapy = NULL,
                                                  immune_data   = NULL) {
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  
  factor_cols <- factor(colnames(factor_matrix[,-1]),
                        levels = colnames(factor_matrix[,-1]))
  
  # ===================== Helper: run tests =====================
  run_tests <- function(df, cat_vars, con_vars) {
    results <- list()
    
    for (fac in as.character(factor_cols)) {
      
      # Categorical → Kruskal-Wallis
      for (var in cat_vars) {
        tmp <- df[!is.na(df[[var]]) & !is.na(df[[fac]]), ]
        if (length(unique(tmp[[var]])) < 2) next
        pval <- kruskal.test(tmp[[fac]] ~ factor(tmp[[var]]))$p.value
        results[[paste0(fac, "__", var)]] <- data.frame(
          factor   = fac,
          variable = var,
          type     = "categorical",
          test     = "KW",
          p_value  = pval,
          r        = NA
        )
      }
      
      # Continuous → Spearman
      for (var in con_vars) {
        tmp <- df[!is.na(df[[var]]) & !is.na(df[[fac]]), ]
        ct  <- cor.test(tmp[[fac]], as.numeric(tmp[[var]]),
                        method = "spearman")
        results[[paste0(fac, "__", var)]] <- data.frame(
          factor   = fac,
          variable = var,
          type     = "continuous",
          test     = "Spearman",
          p_value  = ct$p.value,
          r        = ct$estimate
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
      scale_fill_gradient(
        low  = "grey95",
        high = "#C2007A",
        name = expression(-log[10]("adj. p"))
      ) +
      labs(title = title, subtitle = subtitle, x = "", y = "") +
      theme_classic(base_size = 12) +
      theme(
        axis.text.x   = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y   = element_text(size = 9),
        plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 8, color = "grey40")
      )
  }
  
  # ===================== Helper: correlation heatmap (r) =====================
  make_cor_heatmap <- function(res_df, title, subtitle) {
    res_df$factor <- factor(res_df$factor, levels = rev(levels(factor_cols)))
    
    ggplot(res_df, aes(x = variable, y = factor, fill = r)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = stars), size = 3, vjust = 0.75) +
      scale_fill_gradient2(
        low      = "#0F69AF",
        mid      = "white",
        high     = "#C2007A",
        midpoint = 0,
        limits   = c(-1, 1),
        name     = "Spearman r"
      ) +
      labs(title = title, subtitle = subtitle, x = "", y = "") +
      theme_classic(base_size = 12) +
      theme(
        axis.text.x   = element_text(angle = 45, hjust = 1, size = 10),
        axis.text.y   = element_text(size = 9),
        plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 8, color = "grey40")
      )
  }
  
  # ===================== Helper: expanded median heatmap =====================
  make_expanded_heatmap <- function(df, cat_vars, test_results, title, subtitle) {
    expanded <- list()
    
    for (var in cat_vars) {
      tmp <- df[!is.na(df[[var]]), ]
      
      for (fac in as.character(factor_cols)) {
        med <- tmp %>%
          dplyr::group_by(.data[[var]]) %>%
          dplyr::summarise(median_score = median(.data[[fac]], na.rm = TRUE),
                           .groups = "drop") %>%
          dplyr::mutate(
            factor     = fac,
            variable   = var,
            column_lab = paste0(var, ": ", .data[[var]])
          ) %>%
          dplyr::rename(category = 1)
        
        expanded[[paste0(fac, "__", var)]] <- med
      }
    }
    
    exp_df <- bind_rows(expanded) %>%
      # Z-score within each factor
      dplyr::group_by(factor) %>%
      dplyr::mutate(z_score = as.numeric(scale(median_score))) %>%
      dplyr::ungroup() %>%
      # Add significance stars
      dplyr::left_join(
        test_results %>% dplyr::select(factor, variable, stars, padj),
        by = c("factor", "variable")
      ) %>%
      # Show stars only on first category of each variable
      dplyr::group_by(factor, variable) %>%
      dplyr::mutate(
        star_label = ifelse(category == first(category), stars, "")
      ) %>%
      dplyr::ungroup()
    
    # Keep factor order
    exp_df$factor <- factor(exp_df$factor, levels = rev(levels(factor_cols)))
    
    # Keep column order grouped by variable
    col_order          <- unique(exp_df$column_lab)
    exp_df$column_lab  <- factor(exp_df$column_lab, levels = col_order)
    
    # Vertical separator positions between variables
    sep_pos <- cumsum(table(gsub(":.*", "", as.character(col_order)))) + 0.5
    sep_pos <- sep_pos[-length(sep_pos)]
    
    ggplot(exp_df, aes(x = column_lab, y = factor, fill = z_score)) +
      geom_tile(color = "white", linewidth = 0.4) +
      geom_text(aes(label = star_label), size = 3, vjust = 0.75) +
      scale_fill_gradient2(
        low      = "#0F69AF",
        mid      = "white",
        high     = "#C2007A",
        midpoint = 0,
        name     = "Z-score\n(median)"
      ) +
      geom_vline(xintercept = sep_pos,
                 color = "grey40", linewidth = 0.6, linetype = "dashed") +
      labs(title = title, subtitle = subtitle, x = "", y = "") +
      theme_classic(base_size = 12) +
      theme(
        axis.text.x   = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y   = element_text(size = 9),
        plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 8, color = "grey40")
      )
  }
  
  # ===================== PANEL 1: Core clinical =====================
  df1       <- merge(factor_matrix, meta2_filt_clean, by = "patient_id")
  cat_vars1 <- intersect(c("Sex","Metastatic_Status","Stage",
                           "Sample_Source","Site_level","Age_Group"),
                         colnames(df1))
  con_vars1 <- intersect("Age", colnames(df1))
  n1        <- length(unique(df1$patient_id))
  
  res1    <- run_tests(df1, cat_vars1, con_vars1)
  panel1  <- make_heatmap(
    res1,
    title    = "Factor ~ Core Clinical Variables",
    subtitle = paste0("KW (categorical) | Spearman (Age) | BH-adjusted  (n = ", n1, ")")
  )
  panel1_expanded <- make_expanded_heatmap(
    df           = df1,
    cat_vars     = cat_vars1,
    test_results = res1,
    title        = "Factor Score by Clinical Category",
    subtitle     = paste0("Median factor score (Z-scored) | Stars = KW adj. p  (n = ", n1, ")")
  )
  
  # ===================== PANEL 2: Segment =====================
  panel2          <- NULL
  panel2_expanded <- NULL
  stats2          <- NULL
  if (!is.null(meta2_segment)) {
    df2    <- merge(factor_matrix, meta2_segment, by = "patient_id")
    n2     <- length(unique(df2$patient_id))
    res2   <- run_tests(df2, cat_vars = "patient_segment_n30", con_vars = c())
    panel2 <- make_heatmap(
      res2,
      title    = "Factor ~ Treatment Segment",
      subtitle = paste0("KW | BH-adjusted  (n = ", n2, ")")
    )
    panel2_expanded <- make_expanded_heatmap(
      df           = df2,
      cat_vars     = "patient_segment_n30",
      test_results = res2,
      title        = "Factor Score by Segment",
      subtitle     = paste0("Median factor score (Z-scored) | Stars = KW adj. p  (n = ", n2, ")")
    )
    stats2 <- res2
  }
  
  # ===================== PANEL 3: Therapy =====================
  panel3          <- NULL
  panel3_expanded <- NULL
  stats3          <- NULL
  if (!is.null(meta2_therapy)) {
    df3    <- merge(factor_matrix, meta2_therapy, by = "patient_id")
    n3     <- length(unique(df3$patient_id))
    res3   <- run_tests(df3, cat_vars = "therapy_class_group", con_vars = c())
    panel3 <- make_heatmap(
      res3,
      title    = "Factor ~ Therapy Class",
      subtitle = paste0("KW | BH-adjusted  (n = ", n3, ")")
    )
    panel3_expanded <- make_expanded_heatmap(
      df           = df3,
      cat_vars     = "therapy_class_group",
      test_results = res3,
      title        = "Factor Score by Therapy",
      subtitle     = paste0("Median factor score (Z-scored) | Stars = KW adj. p  (n = ", n3, ")")
    )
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
          factor   = fac,
          variable = imm,
          type     = "immune",
          test     = "Spearman",
          p_value  = ct$p.value,
          r        = ct$estimate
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
    
    panel4 <- make_cor_heatmap(
      stats4,
      title    = "Factor ~ Immune Infiltration",
      subtitle = paste0("Spearman correlation | BH-adjusted  (n = ", n4, ")")
    )
  }
  
  return(list(
    # Significance heatmaps
    panel_clinical         = panel1,
    panel_segment          = panel2,
    panel_therapy          = panel3,
    panel_immune           = panel4,
    # Expanded median heatmaps
    panel_clinical_expanded = panel1_expanded,
    panel_segment_expanded  = panel2_expanded,
    panel_therapy_expanded  = panel3_expanded,
    # Statistics
    stats_clinical         = res1,
    stats_segment          = stats2,
    stats_therapy          = stats3,
    stats_immune           = stats4
  ))
}