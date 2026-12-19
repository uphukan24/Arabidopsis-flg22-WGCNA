# Shared hypergeometric overlap routine for TWO analyses:
# (1) TF-family enrichment in WGCNA modules;
# (2) overlap of up/down-regulated gene sets in ein2-1 versus fls2.
# These were previously duplicate code blocks and are not Pearson correlations.
# Usage: Rscript 05_gene_set_overlap_enrichment.R tf | deg | both
# In RStudio, source() will run both.
library(RColorBrewer)
library(pheatmap)
library(dplyr)

totalGeneNum <- 38312L # exactly the original supplied universe size
# The following uses raw one-sided hypergeometric p-values, not q-values.
# For an alternate tested-gene universe, rerun and document the changed analysis.

prepare_groups <- function(df, gene_col, group_col, label) {
  stopifnot(max(gene_col, group_col) <= ncol(df))
  x <- data.frame(Gene = trimws(as.character(df[[gene_col]])),
                  Group = trimws(as.character(df[[group_col]])),
                  stringsAsFactors = FALSE)
  x <- x[!is.na(x$Gene) & nzchar(x$Gene) & !is.na(x$Group) & nzchar(x$Group), , drop = FALSE]
  # Sets must be unique when computing group sizes and overlaps.
  if (anyDuplicated(x)) warning(label, ": duplicate gene-group pairs removed.")
  unique(x)
}

run_overlap <- function(publishedSet, currentSet, prefix, totalGeneNum = 38312L,
                        html_width = 1400, html_height = 700) {
  publishedGroups <- split(publishedSet$Gene, publishedSet$Group)
  currentGroups <- split(currentSet$Gene, currentSet$Group)
  sizes1 <- lengths(publishedGroups)
  sizes2 <- lengths(currentGroups)
  if (!length(sizes1) || !length(sizes2) ||
      length(union(publishedSet$Gene, currentSet$Gene)) > totalGeneNum) {
    stop("Invalid or empty groups for declared universe: ", prefix)
  }

  mat <- mat2 <- matrix(0, nrow = length(sizes1), ncol = length(sizes2),
                       dimnames = list(names(sizes1), names(sizes2)))
  for (i in names(publishedGroups)) {
    for (j in names(currentGroups)) {
      mat[i, j] <- length(intersect(publishedGroups[[i]], currentGroups[[j]]))
      mat2[i, j] <- phyper(mat[i, j] - 1, sizes1[[i]],
                          totalGeneNum - sizes1[[i]], sizes2[[j]], lower.tail = FALSE)
    }
  }
  write.csv(mat, paste0(prefix, "_overlap_counts.csv"))
  write.csv(mat2, paste0(prefix, "_hypergeometric_pvalues.csv"))

  # Original visual clipping: -log10(p) between 2 and 5.
  mat3 <- pmax(pmin(-log10(mat2), 5), 2)
  dimnames(mat3) <- list(paste0(names(sizes1), " (", sizes1, ")"),
                        paste0(names(sizes2), " (", sizes2, ")"))
  breaks <- seq(2, 5, by = 0.1)
  cellnote <- matrix(paste0(mat, "\n(", signif(mat2, 2), ")"),
                    nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat3))
  colors <- colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(length(breaks) - 1)

  # Preserve both original heatmap styles. Save PDF for illustration and,
  # when available, the optional interactive heatmap to HTML.
  pheatmap(mat3, fontsize = 12, display_numbers = cellnote, angle_col = 90,
           number_color = "black", fontsize_number = 12, color = colors,
           breaks = breaks, fontsize_col = 20, fontsize_row = 20, main = "",
           cluster_rows = nrow(mat3) > 1, cluster_cols = ncol(mat3) > 1,
           filename = paste0(prefix, "_heatmap.pdf"))
  if (requireNamespace("heatmaply", quietly = TRUE) &&
      requireNamespace("htmlwidgets", quietly = TRUE) &&
      nrow(mat3) > 1 && ncol(mat3) > 1) {
    p <- heatmaply::heatmaply(mat3, cellnote = cellnote, cellnote_size = 10,
         cellnote_textposition = "middle center", key.title = "-log10(p-value)",
         dendrogram = "both", grid_color = "grey", margins = c(70, 70, 10, 0),
         xlab = "", fontsize_row = 12, fontsize_col = 12, column_text_angle = 90,
         height = html_height, width = html_width)
    htmlwidgets::saveWidget(p, paste0(prefix, "_heatmap.html"), selfcontained = FALSE)
  }
  invisible(list(counts = mat, pvalues = mat2))
}

mode <- commandArgs(trailingOnly = TRUE)
mode <- if (length(mode)) mode[1] else "both"
stopifnot(mode %in% c("tf", "deg", "both"))

if (mode %in% c("tf", "both")) {
  published <- read.csv("RPKM_ef_0.3cv_avg_wgcna_1.csv", header = TRUE)
  # Prefer the exact intended headings; use original positions if needed.
  i_gene <- if ("Gene_ID" %in% names(published)) match("Gene_ID", names(published)) else 1
  i_module <- if ("modules" %in% names(published)) match("modules", names(published)) else 23
  tf <- read.csv("Ath_TF_list_edited.csv", header = TRUE)
  publishedSet <- prepare_groups(published, i_gene, i_module, "WGCNA module sets")
  currentSet <- prepare_groups(tf, 1, 2, "TF families")
  run_overlap(publishedSet, currentSet, "TF_family_enrichment", totalGeneNum,
              html_width = 1400, html_height = 700)

  # Same gene-extraction code for any module/TF family; export all identified TFs.
  tf_members <- merge(publishedSet, currentSet, by = "Gene")
  names(tf_members) <- c("Gene_ID", "Module", "TF_family")
  write.csv(tf_members, "TF_membership_by_module.csv", row.names = FALSE)
  WRKY_M9 <- subset(tf_members, Module == "M9" & TF_family == "WRKY")
  write.csv(WRKY_M9, "WRKY_M9.csv", row.names = FALSE)
}

if (mode %in% c("deg", "both")) {
  # Retain the supplied input column positions.
  ein <- read.csv("up_down_ein.csv", header = TRUE)
  fls <- read.csv("up_down_fls.csv", header = TRUE)
  publishedSet <- prepare_groups(ein, 1, 23, "ein2-1 DEG sets")
  currentSet <- prepare_groups(fls, 3, 4, "fls2 DEG sets")
  run_overlap(publishedSet, currentSet, "ein2_fls2_DEG_overlap", totalGeneNum,
              html_width = 1250, html_height = 650)
}
