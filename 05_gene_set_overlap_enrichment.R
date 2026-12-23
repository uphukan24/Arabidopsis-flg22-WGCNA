# 05_gene_set_overlap_enrichment.R
#
# Two analyses used in the flg22 transcriptome study:
#   tf : TF-family overrepresentation in WGCNA modules (Figure 5A)
#   deg: overlap of up/downregulated gene sets in ein2-1 and fls2
#
# Usage (from the directory containing the input CSV files):
#   Rscript 05_gene_set_overlap_enrichment.R tf
#   Rscript 05_gene_set_overlap_enrichment.R deg
#   Rscript 05_gene_set_overlap_enrichment.R both
# Running without arguments or sourcing in RStudio runs both analyses.
#
# TF analysis revised for peer review:
#   - Araport11 reference population: 27,655 protein-coding gene loci
#     (Cheng et al., 2017, doi:10.1111/tpj.13415).
#   - One-sided hypergeometric enrichment.
#   - Benjamini-Hochberg (BH) adjustment over ALL module-family tests
#     together (15 modules x 16 TF families = 240 in the manuscript).
#   - Significant enrichment: BH-adjusted P < 0.05.
#   - Heatmap displays overlap counts and adjusted P values.
#
# IMPORTANT: TF enrichment is genome-relative, not conditional on
# inclusion in the WGCNA-filtered gene population. Gene identifiers in both
# inputs must belong to the declared protein-coding reference. The scalar
# reference size alone cannot verify locus-level membership.
#
# Both analyses use the same 27,655 Araport11 protein-coding reference loci.
# The DEG overlap branch retains the original raw P values, input column
# positions and visual clipping; only its background size has changed.
# DEG overlap P values must be recalculated using this revised background,
# with both DEG sets restricted to the declared protein-coding universe.

library(RColorBrewer)
library(pheatmap)

# Optional packages for interactive HTML heatmaps:
# install.packages(c("heatmaply", "htmlwidgets"))

tf_universe <- 27655L
deg_universe <- 27655L
alpha <- 0.05

# ============================================================
# 1. Prepare unique gene-group pairs
# ============================================================

prepare_groups <- function(df, gene_col, group_col, label) {
  if (max(gene_col, group_col) > ncol(df)) {
    stop(label, ": expected gene/group column is missing.")
  }

  x <- data.frame(
    Gene = trimws(as.character(df[[gene_col]])),
    Group = trimws(as.character(df[[group_col]])),
    stringsAsFactors = FALSE
  )

  keep <- !is.na(x$Gene) & nzchar(x$Gene) &
    !is.na(x$Group) & nzchar(x$Group)
  if (any(!keep)) {
    warning(label, ": missing or empty gene/group pairs removed.")
  }
  x <- x[keep, , drop = FALSE]

  if (anyDuplicated(x)) {
    warning(label, ": duplicate gene-group pairs removed.")
  }

  unique(x)
}

# ============================================================
# 2. Calculate intersections and hypergeometric P values
# ============================================================

run_overlap <- function(publishedSet, currentSet, prefix, totalGeneNum,
                        adjust_BH = FALSE, alpha = 0.05,
                        html_width = 1400, html_height = 700) {

  # Sort group labels as in the supplied analysis using table().
  publishedGroups <- split(publishedSet$Gene, publishedSet$Group)
  currentGroups <- split(currentSet$Gene, currentSet$Group)

  sizes1 <- lengths(publishedGroups)
  sizes2 <- lengths(currentGroups)

  if (!length(sizes1) || !length(sizes2) ||
      length(union(publishedSet$Gene, currentSet$Gene)) > totalGeneNum) {
    stop("Invalid or empty groups for declared universe: ", prefix)
  }

  counts <- raw_p <- matrix(
    0,
    nrow = length(sizes1),
    ncol = length(sizes2),
    dimnames = list(names(sizes1), names(sizes2))
  )

  for (i in names(publishedGroups)) {
    for (j in names(currentGroups)) {
      counts[i, j] <- length(
        intersect(publishedGroups[[i]], currentGroups[[j]])
      )

      # Probability of observing this many or more overlapping genes.
      raw_p[i, j] <- phyper(
        counts[i, j] - 1,
        sizes1[[i]],
        totalGeneNum - sizes1[[i]],
        sizes2[[j]],
        lower.tail = FALSE
      )
    }
  }

  # Preserve original filenames for downstream compatibility.
  write.csv(counts, paste0(prefix, "_overlap_counts.csv"))
  write.csv(raw_p, paste0(prefix, "_hypergeometric_pvalues.csv"))

  # ==========================================================
  # 3. BH correction for TF family enrichment only
  # ==========================================================

  adjusted_p <- NULL
  results <- NULL

  if (adjust_BH) {
    # p.adjust() is called ONCE on the complete matrix of P values.
    # Do not subset to immune-associated modules before adjustment.
    adjusted_p <- matrix(
      p.adjust(as.vector(raw_p), method = "BH"),
      nrow = nrow(raw_p),
      ncol = ncol(raw_p),
      dimnames = dimnames(raw_p)
    )

    cat("Number of modules:", nrow(raw_p), "\n")
    cat("Number of TF families:", ncol(raw_p), "\n")
    cat("Total statistical tests:", length(raw_p), "\n")
    if (nrow(raw_p) != 15L || ncol(raw_p) != 16L) {
      warning(
        "Expected 15 modules x 16 TF families for the manuscript. ",
        "BH adjustment nevertheless includes all supplied combinations."
      )
    }

    significant_enrichment <- adjusted_p < alpha
    print(significant_enrichment)

    # Preserve filenames from the revised TF-specific analysis.
    write.csv(counts, "TF_enrichment_gene_counts.csv")
    write.csv(raw_p, "TF_enrichment_raw_pvalues.csv")
    write.csv(adjusted_p, "TF_enrichment_BH_adjusted_pvalues.csv")

    # Long-format results: ordering matches R's column-major matrices.
    results <- data.frame(
      Module = rep(rownames(counts), times = ncol(counts)),
      TF_Family = rep(colnames(counts), each = nrow(counts)),
      Overlapping_Genes = as.vector(counts),
      Module_Size = rep(unname(sizes1), times = ncol(counts)),
      TF_Family_Size = rep(unname(sizes2), each = nrow(counts)),
      Raw_Pvalue = as.vector(raw_p),
      BH_Adjusted_Pvalue = as.vector(adjusted_p),
      stringsAsFactors = FALSE
    )

    results$Expected_Overlap <-
      results$Module_Size * results$TF_Family_Size / totalGeneNum
    results$Fold_Enrichment <-
      results$Overlapping_Genes / results$Expected_Overlap
    results$Significant <- results$BH_Adjusted_Pvalue < alpha
    results <- results[order(results$BH_Adjusted_Pvalue), , drop = FALSE]
    rownames(results) <- NULL

    write.csv(results, "TF_enrichment_complete_results.csv",
              row.names = FALSE)
    write.csv(results[results$Significant, , drop = FALSE],
              "TF_enrichment_significant_results.csv", row.names = FALSE)

    # TF Figure 5A: no lower clipping, because adjusted P < 0.05
    # corresponds to -log10(P) > approximately 1.301.
    display_p <- adjusted_p
    plot_mat <- -log10(pmax(display_p, .Machine$double.xmin))
    plot_mat[plot_mat > 5] <- 5
    key_title <- "-log10(BH-adjusted p)"
    note_digits <- 3L
    # Match the observed plotted range for a static companion heatmap.
    upper <- max(plot_mat)
    if (upper <= 0) upper <- 1
    pdf_breaks <- seq(0, upper, length.out = 51)
  } else {
    # Original DEG-overlap analysis: raw P values and original clipping.
    display_p <- raw_p
    plot_mat <- pmax(pmin(-log10(raw_p), 5), 2)
    key_title <- "-log10(p-value)"
    note_digits <- 2L
    pdf_breaks <- seq(2, 5, by = 0.1)
  }

  # ==========================================================
  # 4. Heatmap row/column labels and cell annotations
  # ==========================================================

  dimnames(plot_mat) <- list(
    paste0(names(sizes1), " (", sizes1, ")"),
    paste0(names(sizes2), " (", sizes2, ")")
  )

  # First line: overlap count; second line: P value in parentheses.
  cellnote <- matrix(
    paste0(counts, "\n(", signif(display_p, note_digits), ")"),
    nrow = nrow(counts),
    ncol = ncol(counts),
    dimnames = dimnames(plot_mat)
  )

  palette_fun <- colorRampPalette(
    rev(brewer.pal(n = 7, name = "RdYlBu"))
  )
  pdf_colors <- palette_fun(length(pdf_breaks) - 1L)

  # ==========================================================
  # 5. Save static PDF and optional interactive HTML heatmaps
  # ==========================================================

  # Static companion heatmap (retained from the previous GitHub script).
  pheatmap(
    plot_mat,
    fontsize = 12,
    display_numbers = cellnote,
    angle_col = 90,
    number_color = "black",
    fontsize_number = 12,
    color = pdf_colors,
    breaks = pdf_breaks,
    fontsize_col = 20,
    fontsize_row = 20,
    main = if (adjust_BH) key_title else "",
    cluster_rows = nrow(plot_mat) > 1,
    cluster_cols = ncol(plot_mat) > 1,
    filename = paste0(prefix, "_heatmap.pdf")
  )

  # Interactive heatmap matching the revised Figure 5A workflow.
  if (requireNamespace("heatmaply", quietly = TRUE) &&
      requireNamespace("htmlwidgets", quietly = TRUE) &&
      nrow(plot_mat) > 1 && ncol(plot_mat) > 1) {

    plot_args <- list(
      x = plot_mat,
      cellnote = cellnote,
      cellnote_size = 10,
      cellnote_textposition = "middle center",
      key.title = key_title,
      dendrogram = "both",
      grid_color = "grey",
      margins = c(70, 70, 10, 0),
      xlab = "",
      fontsize_row = 12,
      fontsize_col = 12,
      column_text_angle = 90,
      height = html_height,
      width = html_width
    )

    # Use exactly the updated TF heatmap's 50-color palette.
    # The DEG HTML heatmap retains the original package default colors.
    if (adjust_BH) plot_args$colors <- palette_fun(50)
    p <- do.call(heatmaply::heatmaply, plot_args)
    htmlwidgets::saveWidget(
      p,
      paste0(prefix, "_heatmap.html"),
      selfcontained = FALSE
    )
    if (interactive()) print(p)
  } else {
    message("Interactive HTML heatmap skipped for ", prefix,
            " (optional packages unavailable or fewer than two groups).")
  }

  invisible(list(
    counts = counts, pvalues = raw_p,
    adjusted_pvalues = adjusted_p, results = results
  ))
}

# ============================================================
# 6. Select analysis mode
# ============================================================

mode <- commandArgs(trailingOnly = TRUE)
mode <- if (length(mode)) mode[1] else "both"

if (!mode %in% c("tf", "deg", "both")) {
  stop("Usage: Rscript 05_gene_set_overlap_enrichment.R tf | deg | both")
}

# ============================================================
# 7. WGCNA transcription factor family enrichment (Figure 5A)
# ============================================================

if (mode %in% c("tf", "both")) {
  published <- read.csv("RPKM_ef_0.3cv_avg_wgcna_1.csv", header = TRUE)

  # Prefer intended headings; fall back to original column positions.
  i_gene <- if ("Gene_ID" %in% names(published)) {
    match("Gene_ID", names(published))
  } else 1L
  i_module <- if ("modules" %in% names(published)) {
    match("modules", names(published))
  } else 23L

  tf <- read.csv("Ath_TF_list_edited.csv", header = TRUE)

  publishedSet <- prepare_groups(
    published, i_gene, i_module, "WGCNA module sets"
  )
  currentSet <- prepare_groups(tf, 1L, 2L, "TF families")

  # A WGCNA gene should have a single module assignment.
  if (anyDuplicated(publishedSet$Gene)) {
    stop("One or more WGCNA genes have multiple module assignments.")
  }

  tf_overlap <- run_overlap(
    publishedSet,
    currentSet,
    prefix = "TF_family_enrichment",
    totalGeneNum = tf_universe,
    adjust_BH = TRUE,
    alpha = alpha,
    html_width = 1400,
    html_height = 700
  )

  # Export TF membership for downstream expression analyses.
  tf_members <- merge(publishedSet, currentSet, by = "Gene")
  names(tf_members) <- c("Gene_ID", "Module", "TF_family")
  write.csv(tf_members, "TF_membership_by_module.csv", row.names = FALSE)

  # Retain the original module-specific example.
  WRKY_M9 <- subset(tf_members, Module == "M9" & TF_family == "WRKY")
  write.csv(WRKY_M9, "WRKY_M9.csv", row.names = FALSE)

  # Extract the actual TF genes belonging to significant family-module
  # combinations AFTER the global BH correction.
  significant_pairs <- tf_overlap$results[
    tf_overlap$results$Significant,
    c("Module", "TF_Family", "BH_Adjusted_Pvalue"),
    drop = FALSE
  ]
  names(significant_pairs)[2] <- "TF_family"

  significant_members <- merge(
    tf_members, significant_pairs,
    by = c("Module", "TF_family")
  )
  significant_members <- significant_members[
    , c("Gene_ID", "Module", "TF_family", "BH_Adjusted_Pvalue"),
    drop = FALSE
  ]

  write.csv(significant_members, "TF_enrichment_significant_members.csv",
            row.names = FALSE)

  # Candidate TF list used for the revised Figure 5B expression heatmap.
  # M11 is included in this filter but contributes no rows if no family
  # in M11 passes the BH threshold, as in the manuscript results.
  immune_tf_members <- subset(
    significant_members,
    Module %in% c("M8", "M9", "M11", "M13")
  )

  write.csv(
    immune_tf_members,
    "TF_enrichment_significant_members_immune_modules.csv",
    row.names = FALSE
  )
  cat("Significant module-family combinations:",
      nrow(significant_pairs), "\n")
  cat("TF memberships in prioritized modules:",
      nrow(immune_tf_members), "\n")
}

# ============================================================
# 8. DEG overlap: ein2-1 versus fls2 (original analysis retained)
# ============================================================

if (mode %in% c("deg", "both")) {
  ein <- read.csv("up_down_ein.csv", header = TRUE)
  fls <- read.csv("up_down_fls.csv", header = TRUE)

  publishedSet <- prepare_groups(ein, 1L, 23L, "ein2-1 DEG sets")
  currentSet <- prepare_groups(fls, 3L, 4L, "fls2 DEG sets")

  run_overlap(
    publishedSet,
    currentSet,
    prefix = "ein2_fls2_DEG_overlap",
    totalGeneNum = deg_universe,
    adjust_BH = FALSE,
    html_width = 1250,
    html_height = 650
  )
}
