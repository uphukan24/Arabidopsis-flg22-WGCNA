# Identify hub genes and plot a TOM-based subnetwork for each requested module.
# Example: Rscript 04_hub_gene_network.R M9
# Each input <module>_MM_Pvalue.csv must have Gene_ID, MM, and Pvalue.
# MM > 0.8 in absolute value, P < 0.05, top 30 hubs and top 15 labels.
# The TOM call reproduces the original subset recomputation and default
# network/TOM types; it is not a submatrix of the original signed full TOM.
library(tidyverse)
library(WGCNA)
library(igraph)
library(scales)

modules <- commandArgs(trailingOnly = TRUE)
if (!length(modules)) {
  candidates <- c("M8", "M9", "M11", "M13")
  modules <- candidates[file.exists(paste0(candidates, "_MM_Pvalue.csv"))]
}
if (!length(modules)) stop("No <module>_MM_Pvalue.csv files were found.")

# Select only the 21 averaged numeric expression columns before transposing.
# The original transposition included a non-numeric module label column.
expression_data <- read.csv("RPKM_ef_0.3cv_avg_wgcna_1.csv", row.names = 1)
stopifnot(ncol(expression_data) >= 21,
          all(vapply(expression_data[1:21], is.numeric, logical(1))))
datExpr <- t(as.matrix(expression_data[, 1:21, drop = FALSE]))

for (mod in modules) {
  hub1 <- read.csv(paste0(mod, "_MM_Pvalue.csv"))
  stopifnot(all(c("Gene_ID", "MM", "Pvalue") %in% names(hub1)))
  if (anyDuplicated(hub1$Gene_ID)) stop("Duplicate Gene_ID in ", mod, " hub input.")
  hub <- hub1 %>% filter(abs(MM) > 0.8 & Pvalue < 0.05)
  top_hubs <- hub %>% arrange(desc(abs(MM))) %>% slice_head(n = 30)
  top15_genes <- top_hubs %>% slice_head(n = 15) %>% pull(Gene_ID)
  write.csv(top_hubs, paste0(mod, "_top30_hubs.csv"), row.names = FALSE)
  write.csv(data.frame(Gene_ID = top15_genes), paste0(mod, "_top15_hubs.csv"), row.names = FALSE)

  genes <- intersect(top_hubs$Gene_ID, colnames(datExpr))
  if (length(genes) < nrow(top_hubs)) {
    warning(mod, ": some selected hubs lack expression profiles.")
  }
  if (length(genes) < 2) {
    message(mod, ": fewer than two available hubs; no network drawn.")
    next
  }
  expr_sub <- datExpr[, genes, drop = FALSE]
  # Preserve original TOMsimilarityFromExpr call. Its defaults may differ
  # from the signed adjacency explicitly used for WGCNA module construction.
  TOM <- TOMsimilarityFromExpr(expr_sub, power = 12)
  dimnames(TOM) <- list(colnames(expr_sub), colnames(expr_sub))
  adj <- TOM
  adj[adj < 0.2] <- 0
  diag(adj) <- 0
  g <- graph_from_adjacency_matrix(adj, mode = "undirected", weighted = TRUE, diag = FALSE)
  g <- delete_vertices(g, degree(g) == 0)
  if (vcount(g) == 0) {
    message(mod, ": no surviving edges at TOM >= 0.2.")
    next
  }
  mm_vec <- setNames(top_hubs$MM, top_hubs$Gene_ID)
  V(g)$MM <- mm_vec[V(g)$name]
  V(g)$size <- scales::rescale(abs(V(g)$MM), to = c(5, 30))
  V(g)$label <- ifelse(V(g)$name %in% top15_genes, V(g)$name, "")
  V(g)$color <- ifelse(V(g)$name %in% top15_genes, "pink", "skyblue")

  # Export the graph as well as the PDF, instead of using the clipboard.
  write.csv(igraph::as_data_frame(g, what = "edges"), paste0(mod, "_hub_network_edges.csv"), row.names = FALSE)
  write.csv(igraph::as_data_frame(g, what = "vertices"), paste0(mod, "_hub_network_nodes.csv"), row.names = FALSE)
  set.seed(1) # reproducible plotting layout only; not an analysis parameter
  pdf(paste0(mod, "_hub_network.pdf"), width = 9, height = 8)
  plot(g, vertex.size = V(g)$size, vertex.label = V(g)$label,
       vertex.label.cex = 1.2, vertex.label.color = "black",
       edge.width = E(g)$weight * 2, edge.color = "grey70")
  dev.off()
}
