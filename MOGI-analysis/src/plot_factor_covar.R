library(dplyr)
library(stringr)
library(ggforce)
library(ggplot2)


plot_factor_covar <- function(
    submat,
    covar_df,
    covar_col,
    cluster_colors = c(
      "low"    = "deepskyblue",
      "medium" = "cornsilk2",
      "high"   = "brown1"
    ),
    resid_threshold = 2,
    title  = NULL,
    y_label = NULL
) {
  
  # --- 1. merge factor scores with covariate ---
  int_factors_df <- data.frame(patient_id = rownames(submat), submat, check.names = FALSE)
  merged_df <- merge(int_factors_df, covar_df[, c("patient_id", covar_col)], by = "patient_id")
  merged_df <- na.omit(merged_df)
  
  factor_cols <- colnames(submat)   # preserves original order
  
  # --- 2. chi-square loop ---
  res_list_chi <- list()
  
  for (fct in factor_cols) {
    fact_score <- merged_df[[fct]]
    
    q33 <- quantile(fact_score, 1/3, na.rm = TRUE)
    q67 <- quantile(fact_score, 2/3, na.rm = TRUE)
    
    clust_fact <- cut(
      fact_score,
      breaks = c(-Inf, q33, q67, Inf),
      labels = c("low", "medium", "high"),
      include.lowest = TRUE
    )
    
    tab <- table(clust_fact, merged_df[[covar_col]])
    
    # skip if table is too sparse for chi-square
    if (any(dim(tab) < 2)) next
    
    chi     <- chisq.test(tab, simulate.p.value = TRUE)
    std_res <- chi$stdres
    
    df_res <- as.data.frame(as.table(std_res))
    colnames(df_res) <- c("cluster", covar_col, "std_residual")
    
    df_res <- df_res %>%
      filter(std_residual > resid_threshold) %>%
      mutate(factor = fct)
    
    if (nrow(df_res) > 0) res_list_chi[[fct]] <- df_res
  }
  
  if (length(res_list_chi) == 0) {
    message("No enriched associations found above threshold ", resid_threshold)
    return(invisible(NULL))
  }
  
  df_plot <- do.call(rbind, res_list_chi)
  
  # --- 3. order factors by colnames(submat) ---
  df_plot <- df_plot %>%
    mutate(
      factor  = factor(factor,  levels = factor_cols),
      !!covar_col := factor(.data[[covar_col]], levels = sort(unique(.data[[covar_col]]))),
      size    = std_residual
    )
  
  # --- 4. compute pie slices and bubble radius ---
  df_plot <- df_plot %>%
    group_by(factor, .data[[covar_col]]) %>%
    arrange(desc(size), .by_group = TRUE) %>%
    mutate(
      total    = sum(size),
      prop     = size / total,
      end      = 2 * pi * cumsum(prop),
      start    = lag(end, default = 0),
      max_resid = max(size),
      radius   = sqrt(max_resid) / 8
    ) %>%
    ungroup() %>%
    mutate(
      factor_pos  = as.numeric(factor),
      segment_pos = as.numeric(.data[[covar_col]])
    )
  
  # --- 5. plot ---
  y_lab   <- if (is.null(y_label)) covar_col else y_label
  plt_title <- if (is.null(title)) paste0("Enriched ", covar_col, "\u2013Cluster Associations per Factor") else title
  
  ggplot(df_plot) +
    geom_arc_bar(aes(
      x0    = factor_pos,
      y0    = segment_pos,
      r0    = 0,
      r     = radius,
      start = start,
      end   = end,
      fill  = cluster
    ),
    color = NA
    ) +
    geom_point(aes(x = factor_pos, y = segment_pos, size = max_resid),
               alpha = 0) +
    scale_size_continuous(name = "Std Residual", range = c(3, 8)) +
    guides(size = guide_legend(
      override.aes = list(alpha = 1, color = "black", fill = "black")
    )) +
    scale_fill_manual(values = cluster_colors) +
    scale_x_continuous(
      breaks = sort(unique(df_plot$factor_pos)),
      labels = levels(df_plot$factor)[sort(unique(df_plot$factor_pos))]
    ) +
    scale_y_continuous(
      breaks = sort(unique(df_plot$segment_pos)),
      labels = levels(df_plot[[covar_col]])[sort(unique(df_plot$segment_pos))]
    ) +
    coord_fixed() +
    theme_minimal() +
    theme(
      axis.text.x  = element_text(angle = 90, hjust = 1, size = 12),
      axis.text.y  = element_text(size = 12),
      legend.title = element_text(size = 14),
      legend.text  = element_text(size = 12)
    ) +
    labs(x = "Factor", y = y_lab, fill = "Factor-Cluster", title = plt_title)
}