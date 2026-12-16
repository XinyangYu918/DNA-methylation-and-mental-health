#### Internal module preservation at age 14 ####
library(WGCNA)
options(stringsAsFactors = FALSE)
load("bwnet_age14_merge80.RData")
datExpr <- readRDS("Resid_14_for_WGCNA.rds")
ID <- as.character(datExpr[,1,drop = TRUE])
stopifnot(!anyDuplicated(ID), !anyNA(ID), !anyDuplicated(colnames(datExpr)),
          setequal(ID, rownames(bwnet$MEs)), length(ID) == 1338)

set.seed(12345)
group1 <- sample(rownames(bwnet$MEs), 669)
group2 <- setdiff(rownames(bwnet$MEs), group1)
module <- bwnet$colors
probes <- character()
for (i in 1:14) {
  tmp <- names(module)[module == i]
  if (length(tmp) > 1000) tmp <- sample(tmp, 1000)
  probes <- c(probes, tmp)
}
stopifnot(all(probes %in% colnames(datExpr)))
multiExpr <- list(Reference = list(data = datExpr[match(group1, ID), probes]),
                  Test = list(data = datExpr[match(group2, ID), probes]))
colors <- labels2colors(module[probes])
multiColor <- list(Reference = colors, Test = colors)
pres <- modulePreservation(multiExpr, multiColor, referenceNetworks = 1,
                           nPermutations = 200, randomSeed = 12345,
                           networkType = "unsigned", verbose = 3)
Z <- pres$preservation$Z[[1]][[2]]
obs <- pres$preservation$observed[[1]][[2]]
key <- labels2colors(1:14)
stopifnot(all(key %in% rownames(Z)), all(key %in% rownames(obs)))
out <- data.frame(Cluster = paste0("C",1:14), CpGs = Z[key,"moduleSize"],
                  Zsummary = Z[key,"Zsummary.pres"],
                  median_rank = obs[key,"medianRank.pres"])
write.csv(out, "Module_preservation_new_split.csv", row.names = FALSE)
save(pres, group1, group2, probes, file = "Preservation_new_split.RData")
