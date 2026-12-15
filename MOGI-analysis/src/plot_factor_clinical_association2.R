plot_factor_clinical_association2 <- function(factor_matrix,
                                              meta2_filt_clean,
                                              meta2_segment    = NULL,
                                              meta2_therapy    = NULL,
                                              immune_data      = NULL,
                                              top_n_categories = 5) {
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  
  factor_cols <- factor(colnames(factor_matrix[,-1]),
                        levels = colnames(factor_matrix[,-1]))
  
  # ===================== Helper: filter rare categories =====================
  filter_rare <- function(df, var, top_n = top_n_categories) {
    freq     <- sort(table(df[[var]]), decreasing = TRUE)
    top_cats <- names(freq)[1:min(top_n, length(freq))]
    cat("Keeping top", top_n, "for", var, ":", paste(top_cats, collapse=", "), "\n")
    df[df[[var]] %in% top_cats, ]
  }
  
  # ===================== Helper: bin into tertiles =====================
  bin_factors <- function(df) {
    for (fac in as.character(factor_cols)) {
      df[[paste0(fac, "_group")]] <- cut(
        df[[fac]],
        breaks         = quantile(df[[fac]], probs=c(0,1/3,2/3,1), na.rm=TRUE),
        labels         = c("Low","Medium","High"),
        include.lowest = TRUE
      )
    }
    df
  }
  
  # ===================== Helper: run KW/Spearman tests =====================
  run_tests <- function(df, cat_vars, con_vars) {
    results <- list()
    for (fac in as.character(factor_cols)) {
      for (var in cat_vars) {
        tmp <- df[!is.na(df[[var]]) & !is.na(df[[fac]]), ]
        if (length(unique(tmp[[var]])) < 2) next
        pval <- kruskal.test(tmp[[fac]] ~ factor(tmp[[var]]))$p.value
        results[[paste0(fac,"__",var)]] <- data.frame(
          factor=fac, variable=var, type="categorical",
          test="KW", p_value=pval, r=NA)
      }
      for (var in con_vars) {
        tmp <- df[!is.na(df[[var]]) & !is.na(df[[fac]]), ]
        ct  <- cor.test(tmp[[fac]], as.numeric(tmp[[var]]), method="spearman")
        results[[paste0(fac,"__",var)]] <- data.frame(
          factor=fac, variable=var, type="continuous",
          test="Spearman", p_value=ct$p.value, r=ct$estimate)
      }
    }
    bind_rows(results) %>%
      mutate(
        padj       = p.adjust(p_value, method="BH"),
        stars      = case_when(padj<0.001~"***", padj<0.01~"**",
                               padj<0.05~"*", TRUE~""),
        log10_padj = -log10(padj),
        sig        = padj < 0.05
      )
  }
  
  # ===================== Helper: significance heatmap =====================
  make_heatmap <- function(res_df, title, subtitle) {
    res_df$factor <- factor(res_df$factor, levels=rev(levels(factor_cols)))
    ggplot(res_df, aes(x=variable, y=factor, fill=log10_padj)) +
      geom_tile(color="white", linewidth=0.4) +
      geom_text(aes(label=stars), size=3, vjust=0.75) +
      scale_fill_gradient(low="grey95", high="#C2007A",
                          name=expression(-log[10]("adj. p"))) +
      labs(title=title, subtitle=subtitle, x="", y="") +
      theme_classic(base_size=12) +
      theme(axis.text.x=element_text(angle=45, hjust=1, size=10),
            axis.text.y=element_text(size=9),
            plot.title=element_text(face="bold", size=13),
            plot.subtitle=element_text(size=8, color="grey40"))
  }
  
  # ===================== Helper: enrichment heatmap (High - Low %) =====================
  make_enrichment_heatmap <- function(df_binned, cat_vars, test_results,
                                      title, subtitle) {
    enrichment <- list()
    
    for (var in cat_vars) {
      tmp <- df_binned[!is.na(df_binned[[var]]), ]
      
      for (fac in as.character(factor_cols)) {
        group_col <- paste0(fac, "_group")
        
        # % of each category within High and Low tertiles
        pct_df <- tmp %>%
          dplyr::filter(.data[[group_col]] %in% c("Low","High")) %>%
          dplyr::count(.data[[group_col]], .data[[var]]) %>%
          dplyr::group_by(.data[[group_col]]) %>%
          dplyr::mutate(pct = n / sum(n) * 100) %>%
          dplyr::ungroup() %>%
          dplyr::select(-n) %>%
          tidyr::pivot_wider(names_from=group_col, values_from=pct,
                             values_fill=0) %>%
          dplyr::mutate(
            enrichment  = High - Low,           # positive = enriched in High
            factor      = fac,
            variable    = var,
            column_lab  = paste0(var, ": ", .data[[var]])
          ) %>%
          dplyr::rename(category = 1)
        
        enrichment[[paste0(fac,"__",var)]] <- pct_df
      }
    }
    
    enr_df <- bind_rows(enrichment) %>%
      dplyr::left_join(
        test_results %>% dplyr::select(factor, variable, stars, padj),
        by=c("factor","variable")
      ) %>%
      # show stars only on first category per variable per factor
      dplyr::group_by(factor, variable) %>%
      dplyr::mutate(
        star_label = ifelse(category == first(category), stars, "")
      ) %>%
      dplyr::ungroup()
    
    # Keep factor and column order
    enr_df$factor     <- factor(enr_df$factor, levels=rev(levels(factor_cols)))
    col_order         <- unique(enr_df$column_lab)
    enr_df$column_lab <- factor(enr_df$column_lab, levels=col_order)
    
    # Separator positions between variables
    sep_pos <- cumsum(table(gsub(":.*","", as.character(col_order))))
    sep_pos <- sep_pos[-length(sep_pos)] + 0.5
    
    ggplot(enr_df, aes(x=column_lab, y=factor, fill=enrichment)) +
      geom_tile(color="white", linewidth=0.4) +
      geom_text(aes(label=star_label), size=3, vjust=0.75) +
      scale_fill_gradient2(
        low      = "#0F69AF",
        mid      = "white",
        high     = "#C2007A",
        midpoint = 0,
        name     = "% High\n− % Low"
      ) +
      geom_vline(xintercept=sep_pos, color="grey40",
                 linewidth=0.6, linetype="dashed") +
      labs(title=title, subtitle=subtitle, x="", y="") +
      theme_classic(base_size=12) +
      theme(axis.text.x=element_text(angle=45, hjust=1, size=9),
            axis.text.y=element_text(size=9),
            plot.title=element_text(face="bold", size=13),
            plot.subtitle=element_text(size=8, color="grey40"))
  }
  
  # ===================== Helper: immune correlation heatmap =====================
  make_cor_heatmap <- function(res_df, title, subtitle) {
    res_df$factor <- factor(res_df$factor, levels=rev(levels(factor_cols)))
    ggplot(res_df, aes(x=variable, y=factor, fill=r)) +
      geom_tile(color="white", linewidth=0.4) +
      geom_text(aes(label=stars), size=3, vjust=0.75) +
      scale_fill_gradient2(low="#0F69AF", mid="white", high="#C2007A",
                           midpoint=0, limits=c(-1,1), name="Spearman r") +
      labs(title=title, subtitle=subtitle, x="", y="") +
      theme_classic(base_size=12) +
      theme(axis.text.x=element_text(angle=45, hjust=1, size=10),
            axis.text.y=element_text(size=9),
            plot.title=element_text(face="bold", size=13),
            plot.subtitle=element_text(size=8, color="grey40"))
  }
  
  # ===================== PANEL 1: Core clinical =====================
  df1       <- merge(factor_matrix, meta2_filt_clean, by="patient_id")
  df1_bin   <- bin_factors(df1)
  cat_vars1 <- intersect(c("Sex","Metastatic_Status","Stage",
                           "Sample_Source","Site_level","Age_Group"),
                         colnames(df1))
  con_vars1 <- intersect("Age", colnames(df1))
  n1        <- length(unique(df1$patient_id))
  
  res1    <- run_tests(df1, cat_vars1, con_vars1)
  panel1  <- make_heatmap(
    res1,
    title    = "Factor ~ Core Clinical | Significance",
    subtitle = paste0("KW (categorical) | Spearman (Age) | BH-adjusted  (n=",n1,")")
  )
  panel1_enr <- make_enrichment_heatmap(
    df1_bin, cat_vars1, res1,
    title    = "Factor ~ Core Clinical | Enrichment (High vs Low tertile)",
    subtitle = paste0("Pink = enriched in High score | Blue = enriched in Low score  (n=",n1,")")
  )
  
  # ===================== PANEL 2: Segment =====================
  panel2     <- NULL
  panel2_enr <- NULL
  stats2     <- NULL
  if (!is.null(meta2_segment)) {
    df2     <- merge(factor_matrix, meta2_segment, by="patient_id")
    df2     <- filter_rare(df2, "patient_segment_n30")
    df2_bin <- bin_factors(df2)
    n2      <- length(unique(df2$patient_id))
    res2    <- run_tests(df2, cat_vars="patient_segment_n30", con_vars=c())
    panel2  <- make_heatmap(res2,
                            title    = "Factor ~ Segment | Significance",
                            subtitle = paste0("KW | BH-adjusted | top ",
                                              top_n_categories," segments  (n=",n2,")"))
    panel2_enr <- make_enrichment_heatmap(
      df2_bin, "patient_segment_n30", res2,
      title    = "Factor ~ Segment | Enrichment",
      subtitle = paste0("Pink = enriched in High score | Blue = enriched in Low  (n=",n2,")")
    )
    stats2 <- res2
  }
  
  # ===================== PANEL 3: Therapy =====================
  panel3     <- NULL
  panel3_enr <- NULL
  stats3     <- NULL
  if (!is.null(meta2_therapy)) {
    df3     <- merge(factor_matrix, meta2_therapy, by="patient_id")
    df3     <- filter_rare(df3, "therapy_class_group")
    df3_bin <- bin_factors(df3)
    n3      <- length(unique(df3$patient_id))
    res3    <- run_tests(df3, cat_vars="therapy_class_group", con_vars=c())
    panel3  <- make_heatmap(res3,
                            title    = "Factor ~ Therapy | Significance",
                            subtitle = paste0("KW | BH-adjusted | top ",
                                              top_n_categories," therapies  (n=",n3,")"))
    panel3_enr <- make_enrichment_heatmap(
      df3_bin, "therapy_class_group", res3,
      title    = "Factor ~ Therapy | Enrichment",
      subtitle = paste0("Pink = enriched in High score | Blue = enriched in Low  (n=",n3,")")
    )
    stats3 <- res3
  }
  
  # ===================== PANEL 4: Immune infiltration =====================
  panel4 <- NULL
  stats4 <- NULL
  if (!is.null(immune_data)) {
    immune_cols <- setdiff(colnames(immune_data), "patient_id")
    df4         <- merge(factor_matrix, immune_data, by="patient_id")
    n4          <- length(unique(df4$patient_id))
    results4    <- list()
    for (fac in as.character(factor_cols)) {
      for (imm in immune_cols) {
        tmp <- df4[!is.na(df4[[imm]]) & !is.na(df4[[fac]]), ]
        ct  <- cor.test(tmp[[fac]], tmp[[imm]], method="spearman")
        results4[[paste0(fac,"__",imm)]] <- data.frame(
          factor=fac, variable=imm, type="immune",
          test="Spearman", p_value=ct$p.value, r=ct$estimate)
      }
    }
    stats4 <- bind_rows(results4) %>%
      mutate(padj=p.adjust(p_value, method="BH"),
             stars=case_when(padj<0.001~"***", padj<0.01~"**",
                             padj<0.05~"*", TRUE~""),
             sig=padj<0.05)
    panel4 <- make_cor_heatmap(stats4,
                               title    = "Factor ~ Immune Infiltration",
                               subtitle = paste0("Spearman | BH-adjusted  (n=",n4,")"))
  }
  
  return(list(
    panel_clinical    = panel1,     panel_clinical_enr = panel1_enr,
    panel_segment     = panel2,     panel_segment_enr  = panel2_enr,
    panel_therapy     = panel3,     panel_therapy_enr  = panel3_enr,
    panel_immune      = panel4,
    stats_clinical    = res1,
    stats_segment     = stats2,
    stats_therapy     = stats3,
    stats_immune      = stats4
  ))
}