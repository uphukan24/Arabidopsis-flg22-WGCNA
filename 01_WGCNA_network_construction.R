# WGCNA analysis of the Hillmer et al. Arabidopsis dataset (GSE78735).
# Input: RPKM_ef.csv (gene IDs in column 1, 63 numeric expression samples).
# This script retains the original network parameters and sample-level input.
# The downstream 21-profile table and manual M1-M15 color-to-module mapping
# are separate inputs; their derivation/mapping was not supplied.

library(WGCNA)
library(matrixStats)

# Filter genes: mean RPKM > 1 across samples and CV > 0.3.
gl_mean <- read.csv("RPKM_ef.csv", header = TRUE, row.names = 1)
stopifnot(ncol(gl_mean) == 63L, all(vapply(gl_mean, is.numeric, logical(1))),
          all(is.finite(as.matrix(gl_mean))), all(as.matrix(gl_mean) >= 0))
n_input_samples <- ncol(gl_mean)
gl_mean16 <- gl_mean[rowSums(gl_mean) > n_input_samples, , drop = FALSE]
gene_sd <- rowSds(as.matrix(gl_mean16))
gene_cv <- gene_sd / rowMeans(gl_mean16)
gl_mean_final <- gl_mean16[gene_cv > 0.3, , drop = FALSE]
write.csv(gl_mean_final, "RPKM_ef_0.3cv.csv")

# Construct the co-expression network using the original 63 sample profiles.
wt <- read.csv("RPKM_ef_0.3cv.csv", header = TRUE, row.names = 1)
datExpr <- t(as.matrix(wt))
gsg <- goodSamplesGenes(datExpr, verbose = 3)
datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]

# Signed adjacency and topological overlap.
softPower <- 12
adjacency <- adjacency(datExpr, power = softPower, type = "signed")
TOM <- TOMsimilarity(adjacency, TOMType = "signed", TOMDenom = "min")
dissTOM <- 1 - TOM

# Hierarchical clustering on TOM dissimilarity.
geneTree <- hclust(as.dist(dissTOM), method = "average")
pdf("genetree_redone.pdf")
plot(geneTree, xlab = "", sub = "", main = "Gene clustering on TOM-based dissimilarity",
     labels = FALSE, hang = 0.04)
dev.off()

# Dynamic tree cut (original settings).
minModuleSize <- 50
dynamicMods <- cutreeDynamic(dendro = geneTree, distM = dissTOM,
                            deepSplit = 1, pamRespectsDendro = FALSE,
                            minClusterSize = minModuleSize)
write.table(table(dynamicMods), "module_numbered_all.txt", quote = FALSE,
            row.names = FALSE, sep = "\t")
dynamicColors <- labels2colors(dynamicMods)
write.table(table(dynamicColors), "module_color_all.txt", quote = FALSE,
            row.names = FALSE, sep = "\t")

pdf("Dendrogene_modules_all.pdf")
plotDendroAndColors(geneTree, dynamicColors, "Dynamic Tree Cut",
                    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE,
                    guideHang = 0.05, main = "Gene dendrogram and module colors")
dev.off()

# Cluster module eigengenes and merge modules at dissimilarity 0.2.
MEList <- moduleEigengenes(datExpr, colors = dynamicColors)
MEs <- MEList$eigengenes
MEDiss <- 1 - cor(MEs)
METree <- hclust(as.dist(MEDiss), method = "average")
pdf("Dendro_ME.pdf", height = 10, width = 18)
plot(METree, main = "Clustering of module eigengenes", xlab = "", sub = "")
dev.off()

MEDissThres <- 0.2
merge <- mergeCloseModules(datExpr, dynamicColors, cutHeight = MEDissThres, verbose = 3)
mergedColors <- merge$colors
mergedMEs <- merge$newMEs

pdf(file = "Dendrogene_modules_all_merged.pdf", width = 9, height = 6)
plotDendroAndColors(geneTree, cbind(dynamicColors, mergedColors),
                    c("Dynamic Tree Cut", "Merged dynamic"),
                    dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
dev.off()

Module_count <- as.data.frame(table(mergedColors))
write.csv(Module_count, "Module_count_merged.csv")

# Retain the WGCNA color-based numerical labels, NOT manual publication labels.
moduleColors <- setNames(mergedColors, colnames(datExpr))
colorOrder <- c("grey", standardColors(50))
moduleLabels <- match(moduleColors, colorOrder) - 1
MEs <- mergedMEs
nGenes <- ncol(datExpr)
nSamples <- nrow(datExpr)

# Sample clustering.
datExpr_tree <- hclust(dist(datExpr), method = "average")
pdf("Dendro_samples.pdf", height = 10, width = 18)
par(mar = c(0, 5, 2, 0))
plot(datExpr_tree, main = "Sample clustering", sub = "", xlab = "",
     cex.lab = 2, cex.axis = 1)
dev.off()

# Module membership and p-values.
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples))
write.csv(geneModuleMembership, "geneModuleMembership.csv")
write.csv(MMPvalue, "MMPvalue.csv")

save(MEs, moduleLabels, moduleColors, geneTree,
     file = "networkConstruction-stepByStep_14k.RData")
# Explicit gene IDs prevent loss of the gene-to-module association.
write.csv(moduleColors, "gene_modules_assign.csv")
write.csv(data.frame(Gene_ID = colnames(datExpr), Module_color = moduleColors,
                     WGCNA_label = moduleLabels),
          "module_assignment_with_colors.csv", row.names = FALSE)
write.csv(MEs, "corr_ME_samples.csv")

# Module eigengene heatmap (same pheatmap package, distinct input from gene heatmaps).
library(pheatmap)
MEs <- read.csv("corr_ME_samples.csv", row.names = 1)
my_colors <- colorRampPalette(c("#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"))(100)
pheatmap(t(MEs), cluster_cols = FALSE, cellwidth = 25, cellheight = 20,
         fontsize = 12, display_numbers = TRUE, legend = TRUE, angle_col = 90,
         color = my_colors, filename = "Module_eigengene_heatmap.pdf")
