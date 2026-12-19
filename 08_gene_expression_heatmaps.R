# Shared pheatmap routine for expression heatmaps of THREE gene sets:
# 1. Hub genes; 2. Explicit PTI/elicitor-associated motif-containing genes;
# 3. TFs selected from the TF enrichment analysis.
# Original input tables, annotation levels, dimensions, transformations,
# and clustering settings are retained. Reuse the function for other sets.
library(pheatmap)

expression_data <- read.csv("RPKM_ef_0.3cv_avg_wgcna_1.csv", header = TRUE,
                            row.names = 1)
stopifnot(ncol(expression_data) >= 21,
          all(vapply(expression_data[1:21], is.numeric, logical(1))))

plot_gene_heatmap <- function(annotation_file, gene_col, annotation_col,
                              annotation_levels, output, cellwidth,
                              cellheight, fontsize) {
  m <- read.csv(annotation_file, stringsAsFactors = FALSE)
  stopifnot(all(c(gene_col, "Anot", annotation_col) %in% names(m)))
  ids <- as.character(m[[gene_col]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop(annotation_file, ": gene IDs must be nonmissing and unique.")
  }
  missing <- setdiff(ids, rownames(expression_data))
  if (length(missing)) {
    stop(annotation_file, ": genes absent from expression table: ",
         paste(missing, collapse = ", "))
  }
  # Explicitly align rows to the selected gene order; use numeric profiles only.
  x <- expression_data[ids, 1:21, drop = FALSE]
  matx <- log2(as.matrix(x) + 1)
  stopifnot(all(is.finite(matx)))

  annotation_row <- data.frame(m[[annotation_col]], row.names = ids)
  names(annotation_row) <- annotation_col
  if (!all(as.character(annotation_row[[annotation_col]]) %in% annotation_levels)) {
    stop(annotation_file, ": unknown annotation levels; check the input table.")
  }
  annotation_row[[annotation_col]] <- factor(annotation_row[[annotation_col]],
                                              levels = annotation_levels)
  new_labels <- setNames(m$Anot, ids)
  new_col_labels <- gsub("ein2.1", "ein2-1", colnames(matx), fixed = TRUE)

  pheatmap(matx, cluster_rows = nrow(matx) > 1, cluster_cols = FALSE,
           cellwidth = cellwidth, cellheight = cellheight, fontsize = fontsize,
           labels_row = new_labels[rownames(matx)], labels_col = new_col_labels,
           angle_col = "90", annotation_row = annotation_row,
           display_numbers = FALSE, filename = output)
}

module_levels <- c("M8", "M9", "M11", "M13")
target_levels <- c("M8_WRKY_targeted",
                   "M9_WRKY_targeted", "M9_WRKY_MYB_targeted", "M9_WRKY_bHLH_targeted",
                   "M9_WRKY_MYB_bHLH_targeted", "M13_WRKY_targeted",
                   "M13_MYB_targeted", "M13_WRKY_MYB_targeted", "M13_WRKY_ERF_targeted")

# Same function, different curated input lists and original visual settings.
# Run inputs that exist; absent optional curated lists are reported.
jobs <- list(
  list(annotation_file = "heatmap_hubs.csv", gene_col = "Gene", annotation_col = "Module",
       annotation_levels = module_levels, output = "hub_gene_expression_heatmap.pdf",
       cellwidth = 25, cellheight = 13, fontsize = 14),
  list(annotation_file = "M8_M9_M13_explicit_PTI_elicitor_targets.csv",
       gene_col = "GeneID", annotation_col = "Module_target", annotation_levels = target_levels,
       output = "PTI_elicitor_target_expression_heatmap.pdf",
       cellwidth = 25, cellheight = 12, fontsize = 14),
  list(annotation_file = "TF_enrichment_heatmap.csv", gene_col = "Gene",
       annotation_col = "Module", annotation_levels = module_levels,
       output = "TF_expression_heatmap.pdf", cellwidth = 28, cellheight = 8, fontsize = 10)
)
for (job in jobs) {
  if (file.exists(job$annotation_file)) {
    do.call(plot_gene_heatmap, job)
  } else {
    message("Skipping missing optional gene list: ", job$annotation_file)
  }
}
