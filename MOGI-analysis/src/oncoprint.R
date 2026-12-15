library(ComplexHeatmap)
library(circlize)
library(grid)

make_oncoprint_heatmap <- function(resMogi, submat_df_subtype, factor_order) {
  
  factor_score_col=factor_order+1
  factor_label=colnames(submat_df_subtype)[factor_score_col]
  MOFAobject <- resMogi$sorted_rescored_MOFAobject
  
  # Get top genes for this factor
  amp_hidden <- MOFAobject@expectations$W$cnv_amp[, factor_order]
  names(amp_hidden) <- rownames(MOFAobject@expectations$W$cnv_amp)
  amp_hidden <- sort(abs(amp_hidden), decreasing = TRUE)
  
  del_hidden <- MOFAobject@expectations$W$cnv_del[, factor_order]
  names(del_hidden) <- rownames(MOFAobject@expectations$W$cnv_del)
  del_hidden <- sort(abs(del_hidden), decreasing = TRUE)
  
  lof_hidden <- MOFAobject@expectations$W$lof[, factor_order]
  names(lof_hidden) <- rownames(MOFAobject@expectations$W$lof)
  lof_hidden <- sort(abs(lof_hidden), decreasing = TRUE)
  
  factor_genes <- union(names(head(amp_hidden, 10)), names(head(del_hidden, 10)))
  factor_genes <- union(factor_genes, names(head(lof_hidden, 10)))
  
  cnv_amp <- resMogi$origin_binary$cnv_amp
  cnv_del <- resMogi$origin_binary$cnv_del
  lof     <- resMogi$origin_binary$lof
  
  
  # Sort samples by this factor score
  sample_order    <- order(submat_df_subtype[[factor_score_col]])
  sorted_patients <- submat_df_subtype$patient_id[sample_order]
  
  # Alteration matrices: genes x samples
  mat_list <- list(
    AMP  = t(cnv_amp[sorted_patients, factor_genes]),
    DEL  = t(cnv_del[sorted_patients, factor_genes]),
    LOSS = t(lof[sorted_patients,     factor_genes])
  )
  
  cohort_colors <- c(
    "LUAD" = "#149B5F",
    "LUSC" = "#FFDCB9",
    "SCLC" = "#E61E50"
  )
  
  # Subtype annotation on top
  subtype_anno <- HeatmapAnnotation(
    subtype = submat_df_subtype$cohort_id[sample_order],
    col     = list(subtype = cohort_colors),
    show_annotation_name = TRUE
  )
  
  
  # --- OncoPrint ---
  op <- oncoPrint(
    mat_list,
    alter_fun = list(
      background = function(x, y, w, h) grid.rect(x, y, w * 0.9, h * 0.9,
                                                  gp = gpar(fill = "#CCCCCC", col = NA)),
      AMP  = function(x, y, w, h) grid.rect(x, y, w * 0.9, h * 0.9,
                                            gp = gpar(fill = "#4DAC26", col = NA)),
      DEL  = function(x, y, w, h) grid.rect(x, y, w * 0.9, h * 0.9,
                                            gp = gpar(fill = "#D73027", col = NA)),  # green
      LOSS = function(x, y, w, h) grid.rect(x, y, w * 0.9, h * 0.9,
                                            gp = gpar(fill = "#313695", col = NA))   # dark blue
    ),
    col = c(AMP = "#4DAC26", DEL = "#D73027", LOSS = "#313695"),
    top_annotation    = subtype_anno,
    column_order      = seq_along(sorted_patients),
    show_column_names = FALSE,
    show_pct          = TRUE,
    column_title      = factor_label
  )
  
  # --- Factor score heatmap (all 3 factors) ---
  score_mat <- t(as.matrix(submat_df_subtype[sample_order, c(factor_score_col)]))
  rownames(score_mat) <- c(factor_label)
  
  ht <- Heatmap(
    score_mat,
    name              = "Factor\nScore",
    cluster_columns   = FALSE,
    cluster_rows      = FALSE,
    show_column_names = FALSE,
    column_title      = "",
    row_title         = "Factor Scores",
    col               = colorRamp2(
      c(min(score_mat), 0, max(score_mat)),
      c("blue", "white", "red")
    )
  )
  
  # Stack: oncoprint on top, heatmap below
  return(op %v% ht)
}

# Run for each factor

