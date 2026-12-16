#### Perform WGCNA at age 14 ####
library(WGCNA)
options(stringsAsFactors = FALSE)
allowWGCNAThreads()

# Site and experimental wave have been regressed out
# The first column must contain the actual participant IDs.
datExpr0 <- readRDS("Resid_14_for_WGCNA.rds")
ID <- as.character(datExpr0[,1,drop = TRUE])
stopifnot(!anyNA(ID), !anyDuplicated(ID), !anyDuplicated(colnames(datExpr0)))
datExpr <- as.data.frame(datExpr0[,-1])
rownames(datExpr) <- ID
rm(datExpr0)

# Check samples and probes
gsg <- goodSamplesGenes(datExpr, verbose = 3)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
stopifnot(nrow(datExpr) == 1338, ncol(datExpr) == 372582)

sampleTree <- hclust(dist(datExpr), method = "average")
pdf("Sample clustering.pdf", width = 12, height = 9)
plot(sampleTree, main = "Sample clustering to detect outliers", sub = "", xlab = "")
abline(h = 15, col = "red")
dev.off()

# Network type follows the archived scripts. The original age 14 call was not saved.
powers <- c(1:10, seq(12, 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, blockSize = 50000,
                         networkType = "unsigned", verbose = 5)
save(sft, file = "sft for WGCNA at age 14.RData")
pdf("Soft threshold.pdf", width = 9, height = 5)
par(mfrow = c(1,2));

plot(sft$fitIndices[,1], 
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], 
     -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels = powers,
     cex = 0.9,
     col = "red")
abline(h = 0.80, col = "red")

# Mean connectivity as a function of the soft-thresholding power
plot(sft$fitIndices[,1], 
     sft$fitIndices[,5],
     xlab = "Soft Threshold (power)",
     ylab = "Mean Connectivity", 
     type = "n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], 
     sft$fitIndices[,5], 
     labels = powers, 
     cex = 0.9,
     col = "red")
dev.off()

# Identify modules
bwnet <- blockwiseModules(datExpr, maxBlockSize = 50000,
                          power = 5, networkType = "unsigned", TOMType = "signed",
                          minModuleSize = 30, reassignThreshold = 0,
                          mergeCutHeight = 0.80, numericLabels = TRUE,
                          saveTOMs = FALSE, verbose = 3)
print(table(bwnet$colors))

# Check the assignments before saving the network
library(readxl)
stopifnot(setequal(unique(bwnet$colors), 0:14), sum(bwnet$colors == 0) == 76375)
for (i in 1:14) {
  probes <- read_excel("full list of each module.xlsx", sheet = paste0("module", i))$ProbeID
  if (!setequal(probes, names(bwnet$colors)[bwnet$colors == i]))
    stop("Check input order and network settings. CpGs differ in module ", i)
}
save(bwnet, file = "bwnet_age14_merge80.RData")
write.csv(data.frame(ID = rownames(bwnet$MEs), bwnet$MEs),
          "MEs of each module-merge80.csv", row.names = FALSE)
# Export the residualised CpGs used for fine mapping
for (i in c(8,12,14)) {
  probes <- names(bwnet$colors)[bwnet$colors == i]
  write.csv(data.frame(ID = rownames(datExpr), datExpr[,probes]),
            paste0("datExpr_module",i,".csv"), row.names = FALSE)
}
