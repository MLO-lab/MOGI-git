clinical_cluster_association <- function(meta2_Cluster,
                                         meta2_segment  = NULL,
                                         meta2_therapy  = NULL,
                                         cluster_colors = NULL,
                                         top_n_categories = 5) {
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  
  # ===== Helper: collapse rare categories =====
  collapse_rare <- function(x, top_n = top_n_categories) {
    if (is.infinite(top_n)) return(factor(x))   # ← no collapsing if Inf
    freq     <- sort(table(x), decreasing = TRUE)
    top_cats <- names(freq)[1:min(top_n, length(freq))]
    factor(ifelse(as.character(x) %in% top_cats, as.character(x), "Other"))
  }
  
  # ===== Helper: run test =====
  run_test <- function(df, var) {
    tmp      <- df[!is.na(df[[var]]), ]
    tab      <- table(tmp$Cluster, tmp[[var]])
    expected <- tryCatch(chisq.test(tab)$expected, error = function(e) NULL)
    if (is.null(expected) || any(expected < 5)) {
      list(p = fisher.test(tab, simulate.p.value = TRUE, B = 10000)$p.value,
           test = "Fisher")
    } else {
      list(p = chisq.test(tab)$p.value, test = "Chi-sq")
    }
  }
  
  # ===== Helper: stacked bar =====
  make_bar <- function(df, var, label, top_n = top_n_categories) {
    tmp        <- df[!is.na(df[[var]]), ]
    tmp[[var]] <- collapse_rare(tmp[[var]], top_n)
    n_pat      <- length(unique(tmp$patient_id))
    
    pdata <- tmp %>%
      dplyr::count(Cluster, .data[[var]]) %>%
      dplyr::group_by(Cluster) %>%
      dplyr::mutate(pct = n / sum(n) * 100) %>%
      dplyr::ungroup()
    
    ggplot(pdata, aes(x = Cluster, y = pct, fill = .data[[var]])) +
      geom_bar(stat = "identity", color = "white", linewidth = 0.3) +
      scale_y_continuous(labels = scales::percent_format(scale = 1)) +
      labs(title    = var,
           subtitle = paste0(label, "  (n = ", n_pat, ")"),
           x = "", y = "%", fill = "") +
      theme_classic(base_size = 11) +
      theme(
        axis.text.x     = element_text(angle = 45, hjust = 1, size = 8),
        plot.title      = element_text(face = "bold", size = 11),
        plot.subtitle   = element_text(size = 7, color = "grey40"),
        legend.text     = element_text(size = 8),
        legend.key.size = unit(0.4, "cm")
      )
  }
  
  # ===== Helper: violin =====
  make_violin <- function(df, var, label) {
    tmp        <- df[!is.na(df[[var]]), ]
    tmp[[var]] <- as.numeric(tmp[[var]])
    n_pat      <- length(unique(tmp$patient_id))
    
    p <- ggplot(tmp, aes(x = Cluster, y = .data[[var]], fill = Cluster)) +
      geom_violin(trim = TRUE, alpha = 0.7, linewidth = 0.3) +
      geom_boxplot(width = 0.15, outlier.shape = NA,
                   fill = "white", alpha = 0.6, linewidth = 0.4) +
      labs(title    = var,
           subtitle = paste0(label, "  (n = ", n_pat, ")"),
           x = "", y = var) +
      theme_classic(base_size = 11) +
      theme(
        axis.text.x     = element_text(angle = 45, hjust = 1, size = 8),
        plot.title      = element_text(face = "bold", size = 11),
        plot.subtitle   = element_text(size = 7, color = "grey40"),
        legend.position = "none"
      )
    if (!is.null(cluster_colors))
      p <- p + scale_fill_manual(values = cluster_colors)
    p
  }
  
  # ===================== PANEL 1: Core clinical =====================
  df1         <- meta2_Cluster
  df1$Cluster <- factor(df1$Cluster)
  
  # ✅ sample_site_level_1 removed
  cat_vars1 <- intersect(c("Sex","Metastatic_Status",
                           "Stage","Sample_Source","Site_level","Age_Group"),
                         colnames(df1))
  con_vars1 <- intersect("Age", colnames(df1))
  all_vars1 <- c(cat_vars1, con_vars1)
  
  pvals1 <- list()
  tests1 <- list()
  for (v in cat_vars1) {
    r <- run_test(df1, v)
    pvals1[[v]] <- r$p
    tests1[[v]] <- r$test
  }
  for (v in con_vars1) {
    tmp <- df1[!is.na(df1[[v]]), ]
    pvals1[[v]] <- kruskal.test(as.numeric(tmp[[v]]) ~ tmp$Cluster)$p.value
    tests1[[v]] <- "KW"
  }
  
  padj1   <- p.adjust(unlist(pvals1), method = "BH")
  stars1  <- ifelse(padj1 < 0.001, "***", ifelse(padj1 < 0.01, "**",
                                                 ifelse(padj1 < 0.05, "*", "ns")))
  labels1 <- paste0(unlist(tests1), " | adj. p = ", signif(padj1, 2), " ", stars1)
  names(labels1) <- all_vars1
  
  plots1 <- list()
  for (v in cat_vars1) plots1[[v]] <- make_bar(df1, v, labels1[v])
  for (v in con_vars1) plots1[[v]] <- make_violin(df1, v, labels1[v])
  
  panel1 <- wrap_plots(plots1, ncol = 2) +
    plot_annotation(
      title    = "Core Clinical Variables",
      subtitle = "BH-adjusted across clinical variables",
      theme    = theme(plot.title    = element_text(size = 13, face = "bold"),
                       plot.subtitle = element_text(size = 9,  color = "grey40"))
    )
  
  # ===================== PANEL 2: Segment =====================
  panel2 <- NULL
  if (!is.null(meta2_segment)) {
    df2         <- meta2_segment
    df2$Cluster <- factor(df2$Cluster)
    r2          <- run_test(df2, "patient_segment_n30")
    padj2       <- r2$p
    label2      <- paste0(r2$test, " | p = ", signif(padj2, 2),
                          ifelse(padj2 < 0.001, " ***",
                                 ifelse(padj2 < 0.01,  " **",
                                        ifelse(padj2 < 0.05,  " *", " ns"))))
    
    # ✅ top_n = Inf → keep ALL segment categories
    panel2 <- make_bar(df2, "patient_segment_n30", label2, top_n = 5) +
      plot_annotation(title = "Treatment Segment by Cluster")
  }
  
  # ===================== PANEL 3: Therapy =====================
  panel3 <- NULL
  if (!is.null(meta2_therapy)) {
    df3         <- meta2_therapy
    df3$Cluster <- factor(df3$Cluster)
    r3          <- run_test(df3, "therapy_class_group")
    padj3       <- r3$p
    label3      <- paste0(r3$test, " | p = ", signif(padj3, 2),
                          ifelse(padj3 < 0.001, " ***",
                                 ifelse(padj3 < 0.01,  " **",
                                        ifelse(padj3 < 0.05,  " *", " ns"))))
    
    # ✅ top_n = Inf → keep ALL therapy categories
    panel3 <- make_bar(df3, "therapy_class_group", label3, top_n = 5) +
      plot_annotation(title = "Therapy Class by Cluster")
  }
  
  return(list(
    panel_clinical = panel1,
    panel_segment  = panel2,
    panel_therapy  = panel3
  ))
}