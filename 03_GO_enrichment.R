# GO enrichment for WGCNA modules. Change module selection using command-line args.
# Original example used M13 genes despite M9 variable names. This loop avoids
# the mismatch and covers the seven highlighted modules in the analysis.
# Example: Rscript 03_GO_enrichment.R M8 M9 M11 M13
library(clusterProfiler)
library(enrichplot)
library(org.At.tair.db)
library(ggplot2)
library(stringr)

mydata <- read.csv("RPKM_ef_0.3cv_avg_wgcna_1.csv", header = TRUE)
stopifnot(all(c("Gene_ID", "modules") %in% names(mydata)))
selected_modules <- commandArgs(trailingOnly = TRUE)
if (!length(selected_modules)) {
  selected_modules <- c("M6", "M7", "M8", "M9", "M11", "M12", "M13")
}
stopifnot(all(selected_modules %in% mydata$modules))

for (mod in selected_modules) {
  genes <- unique(mydata$Gene_ID[mydata$modules == mod])
  # Original analysis used enrichGO's default annotation-based universe:
  # no explicit universe was supplied. Do not silently change it.
  ego <- enrichGO(
    gene = genes,
    OrgDb = org.At.tair.db,
    keyType = "TAIR",
    ont = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )
  result <- as.data.frame(ego)
  write.csv(result, paste0("GO_enrichment_", mod, ".csv"), row.names = FALSE)
  if (!nrow(result)) {
    message(mod, ": no GO terms passed the original cutoffs.")
    next
  }
  p <- dotplot(ego, showCategory = 10) +
    theme(legend.position = "right", legend.direction = "vertical") +
    scale_y_discrete(labels = function(x) str_wrap(x, width = 40))
  print(p)
  ggsave(paste0("GO_enrichment_", mod, ".pdf"), p, width = 10, height = 8)
}
