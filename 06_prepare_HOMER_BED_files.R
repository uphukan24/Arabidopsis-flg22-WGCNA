# R alternative for preparing the module/background BEDs for HOMER.
# Input promoters_2500bp.bed must already contain strand-specific promoters.
# This duplicates the FUNCTION of 01_prepare_homer_inputs.sh in the HOMER
# shell workflow (not required if that shell script has already made the BEDs).
library(dplyr)

mydata <- read.csv("RPKM_ef_0.3cv_avg_wgcna_1.csv", header = TRUE)
genebed <- read.table("promoters_2500bp.bed", header = FALSE,
                     sep = "\t", quote = "", comment.char = "")
stopifnot(all(c("Gene_ID", "modules") %in% names(mydata)), ncol(genebed) >= 6)
# HOMER needs only the six BED columns. Keep the first entry for each ID.
genebed <- genebed[, 1:6]
genebed <- genebed %>% distinct(V4, .keep_all = TRUE)
selected_modules <- c("M8", "M9", "M11", "M13")

write_bed <- function(genes, filename) {
  bed <- genebed %>% filter(V4 %in% unique(genes))
  write.table(bed, filename, row.names = FALSE, sep = "\t",
              quote = FALSE, col.names = FALSE)
  cat(filename, ":", nrow(bed), "genes exported\n")
  missing <- setdiff(unique(genes), bed$V4)
  if (length(missing)) warning(filename, ": ", length(missing), " genes without promoters.")
}

# One function for all module-specific BED files and the complete background.
for (mod in selected_modules) {
  cluster_genes <- mydata %>% filter(modules == mod) %>% pull(Gene_ID)
  write_bed(cluster_genes, paste0(mod, "_gene.bed"))
}
write_bed(mydata$Gene_ID, "Background_genes.bed")
