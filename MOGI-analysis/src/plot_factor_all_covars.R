library(dplyr)
library(ggforce)
library(ggplot2)

plot_factor_all_covars <- function(
    submat,
    covar_list,
    cluster_colors = c(low = "deepskyblue", medium = "cornsilk2", high = "brown1"),
    resid_threshold = 2,
    min_group_size  = 10
) {
  
  factor_cols    <- colnames(submat)
  int_factors_df <- data.frame(patient_id = rownames(submat), submat, check.names = FALSE)
  
  all_results <- list()
  
  for (covar_name in names(covar_list)) {
    covar_df  <- covar_list[[covar_name]]
    covar_col <- setdiff(colnames(covar_df), "patient_id")
    
    merged_df <- merge(int_factors_df, covar_df[, c("patient_id", covar_col)], by = "patient_id")
    merged_df <- na.omit(merged_df)
    
    # remove small categories
    category_counts  <- table(merged_df[[covar_col]])
    keep_categories  <- names(category_counts[category_counts >= min_group_size])
    removed          <- names(category_counts[category_counts <  min_group_size])
    
    if (length(removed) > 0)
      message(covar_name, ": removing small categories — ", paste(removed, collapse = ", "))
    
    if (length(keep_categories) < 2) {
      message("Skipping ", covar_name, ": fewer than 2 categories remain after filtering.")
      next
    }
    
    merged_df            <- merged_df[merged_df[[covar_col]] %in% keep_categories, ]
    merged_df[[covar_col]] <- droplevels(factor(merged_df[[covar_col]]))
    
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
      if (any(dim(tab) < 2)) next
      
      chi     <- chisq.test(tab, simulate.p.value = TRUE)
      std_res <- chi$stdres
      
      df_res <- as.data.frame(as.table(std_res))
      colnames(df_res) <- c("cluster", "category", "std_residual")
      
      df_res <- df_res %>%
        filter(std_residual > resid_threshold) %>%
        mutate(factor = fct)
      
      if (nrow(df_res) > 0) res_list_chi[[fct]] <- df_res
    }
    
    if (length(res_list_chi) == 0) {
      message("Skipping ", covar_name, ": no enriched associations above threshold.")
      next
    }
    
    df_covar        <- do.call(rbind, res_list_chi)
    df_covar$covar  <- covar_name
    all_results[[covar_name]] <- df_covar
  }
  
  if (length(all_results) == 0) {
    message("No enriched associations found across all covariates.")
    return(invisible(NULL))
  }
  
  df_plot <- do.call(rbind, all_results)
  
  # factor order locked to colnames(submat)
  df_plot <- df_plot %>%
    mutate(
      factor  = factor(factor,  levels = factor_cols),
      covar   = factor(covar,   levels = names(covar_list)),
      size    = std_residual
    )
  
  # category levels per covar (consistent within each facet)
  df_plot <- df_plot %>%
    group_by(covar) %>%
    mutate(category = factor(category, levels = unique(category))) %>%
    ungroup()
  
  # pie slice geometry + bubble radius
  df_plot <- df_plot %>%
    group_by(factor, covar, category) %>%
    arrange(desc(size), .by_group = TRUE) %>%
    mutate(
      total     = sum(size),
      prop      = size / total,
      end       = 2 * pi * cumsum(prop),
      start     = lag(end, default = 0),
      max_resid = max(size),
      radius    = sqrt(max_resid) / 8
    ) %>%
    ungroup() %>%
    mutate(
      factor_pos   = as.numeric(factor),
      category_pos = as.numeric(category)
    )
  
  ggplot(df_plot) +
    geom_arc_bar(aes(
      x0    = factor_pos,
      y0    = category_pos,
      r0    = 0,
      r     = radius,
      start = start,
      end   = end,
      fill  = cluster
    ),
    color = NA
    ) +
    geom_point(aes(x = factor_pos, y = category_pos, size = max_resid), alpha = 0) +
    scale_size_continuous(name = "Std Residual", range = c(3, 8)) +
    guides(size = guide_legend(
      override.aes = list(alpha = 1, color = "black", fill = "black")
    )) +
    scale_fill_manual(values = cluster_colors) +
    scale_x_continuous(
      breaks = sort(unique(df_plot$factor_pos)),
      labels = factor_cols[sort(unique(df_plot$factor_pos))]
    ) +
    scale_y_continuous(
      breaks = sort(unique(df_plot$category_pos)),
      labels = levels(df_plot$category)[sort(unique(df_plot$category_pos))]
    ) +
    facet_grid(covar ~ ., scales = "free_y", space = "free_y") +
    coord_cartesian() +
    theme_minimal() +
    theme(
      axis.text.x      = element_text(angle = 90, hjust = 1, size = 11),
      axis.text.y      = element_text(size = 11),
      strip.text.y     = element_text(size = 12, face = "bold", angle = 0),
      strip.background = element_rect(fill = "grey92", color = NA),
      panel.spacing    = unit(0.8, "lines"),
      legend.title     = element_text(size = 13),
      legend.text      = element_text(size = 11)
    ) +
    labs(
      x     = "Factor",
      y     = NULL,
      fill  = "Factor-Cluster",
      title = "Enriched Clinical–Cluster Associations per Factor"
    )
}