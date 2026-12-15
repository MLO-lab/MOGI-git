library(ggforce)
library(dplyr)
library(ggplot2)

tertile_colors <- c(
  "low"    = "#0F69AF",
  "medium" = "#C8C8C8",
  "high"   = "#EB3C96"
)

plot_factor_arc <- function(factor_matrix,
                            clinical_df,
                            var_name,
                            var_label         = var_name,
                            std_res_threshold = 2,
                            top_n             = NULL) {
  
  # ===== Prepare factor dataframe =====
  int_df <- data.frame(
    patient_id = rownames(factor_matrix),
    factor_matrix,
    check.names = FALSE     # ← keeps original factor names, no "fact_score." prefix
  )
  
  factor_cols <- colnames(factor_matrix)   # ← store original order
  
  merged <- merge(int_df, clinical_df, by = "patient_id")
  merged <- na.omit(merged)
  
  # Filter rare categories if needed
  if (!is.null(top_n)) {
    freq     <- sort(table(merged[[var_name]]), decreasing = TRUE)
    top_cats <- names(freq)[1:min(top_n, length(freq))]
    merged   <- merged[merged[[var_name]] %in% top_cats, ]
  }
  
  cat("n patients:", length(unique(merged$patient_id)), "\n")
  
  # ===== Loop over factors =====
  res_list <- list()
  
  for (fac in factor_cols) {
    
    fact_score <- merged[[fac]]
    
    # ✅ Clean tertile binning — no 1,3,2 trick needed
    q33 <- quantile(fact_score, 0.33, na.rm = TRUE)
    q67 <- quantile(fact_score, 0.67, na.rm = TRUE)
    
    clust_fact <- cut(fact_score,
                      breaks         = c(-Inf, q33, q67, Inf),
                      labels         = c("low","medium","high"),
                      include.lowest = TRUE)
    
    tab <- table(clust_fact, merged[[var_name]])
    if (any(rowSums(tab) == 0) | any(colSums(tab) == 0)) next
    
    chi     <- tryCatch(chisq.test(tab), error = function(e) NULL)
    if (is.null(chi)) next
    
    std_res <- as.data.frame(as.table(chi$stdres))
    colnames(std_res) <- c("cluster","clinical","std_residual")
    
    df_res <- std_res %>%
      filter(std_residual > std_res_threshold) %>%
      mutate(factor = fac)
    
    if (nrow(df_res) > 0) res_list[[fac]] <- df_res
  }
  
  if (length(res_list) == 0) {
    message("No enrichments found for: ", var_label)
    return(NULL)
  }
  
  # ===== Build plot dataframe =====
  df_plot <- bind_rows(res_list) %>%
    mutate(
      factor   = factor(factor,   levels = factor_cols),
      clinical = factor(clinical, levels = sort(unique(clinical))),
      cluster  = factor(cluster,  levels = c("low","medium","high"))
    ) %>%
    group_by(factor, clinical) %>%
    arrange(desc(std_residual), .by_group = TRUE) %>%
    mutate(
      total     = sum(std_residual),
      prop      = std_residual / total,
      end       = 2 * pi * cumsum(prop),
      start     = lag(end, default = 0),
      max_resid = max(std_residual),
      max_OR    = max(OR)
    ) %>%
    ungroup()
  
  # ✅ Normalize radius globally across ALL circles
  min_resid <- min(df_plot$max_resid)
  max_resid <- max(df_plot$max_resid)
  
  df_plot <- df_plot %>%
    mutate(
      radius = if (min_resid == max_resid) 0.2   # all same size if only one value
      else 0.08 + 0.27 * (max_resid - min_resid) / (max_resid - min_resid)
    )
  
  # Consecutive positions
  present_factors  <- levels(df_plot$factor)[levels(df_plot$factor) %in%
                                               unique(as.character(df_plot$factor))]
  present_clinical <- levels(df_plot$clinical)[levels(df_plot$clinical) %in%
                                                 unique(as.character(df_plot$clinical))]
  
  factor_pos_map   <- setNames(seq_along(present_factors),  present_factors)
  clinical_pos_map <- setNames(seq_along(present_clinical), present_clinical)
  
  df_plot <- df_plot %>%
    mutate(
      factor_pos   = factor_pos_map[as.character(factor)],
      clinical_pos = clinical_pos_map[as.character(clinical)]
    )
  
  # ===== Plot =====
  ggplot(df_plot) +
    geom_arc_bar(
      aes(x0    = factor_pos,
          y0    = clinical_pos,
          r0    = 0,
          r     = radius,
          start = start,
          end   = end,
          fill  = cluster),
      color = NA
    ) +
    # ✅ OR as text label — since size legend is unreliable
    geom_text(
      data = dplyr::distinct(df_plot, factor_pos, clinical_pos, max_OR, max_resid),
      aes(x     = factor_pos,
          y     = clinical_pos,
          label = round(max_OR, 1)),
      size      = 2.5,
      color     = "black",
      fontface  = "bold"
    ) +
    scale_fill_manual(values = tertile_colors, name = "Factor score") +
    # ✅ Remove broken size legend
    guides(fill = guide_legend(override.aes = list(size = 5))) +
    scale_x_continuous(
      breaks = seq_along(present_factors),
      labels = present_factors
    ) +
    scale_y_continuous(
      breaks = seq_along(present_clinical),
      labels = present_clinical
    ) +
    coord_fixed() +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x   = element_text(angle = 90, hjust = 1, size = 12),
      axis.text.y   = element_text(size = 12),
      legend.title  = element_text(size = 14),
      legend.text   = element_text(size = 12),
      plot.title    = element_text(face = "bold", size = 13),
      plot.subtitle = element_text(size = 9, color = "grey40")
    ) +
    labs(
      title    = paste0("Factor Enrichment ~ ", var_label),
      subtitle = paste0("Std. residual > ", std_res_threshold,
                        " | Circle size = std. residual | Label = Odds Ratio"),
      x    = "Factor",
      y    = var_label,
      fill = "Factor score"
    )
}