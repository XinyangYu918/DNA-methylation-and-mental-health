#### EWAS of subcortical volumes in twin cohorts ####
# Original ENIGMA protocol by Tianye Jia and Sylvane Desrivieres
# Revised by Xinyang Yu and Antoine Weihs
library(minfi)
# Set COHORT to the analysis code, e.g. Sys.setenv(COHORT = "DBIS")
library(gee)
cohort <- Sys.getenv("COHORT")
if (!nzchar(cohort)) stop("Set COHORT to the cohort name")
load("./Quan-norm.rda")
load("./RGset.rda")

# Probe quality check
# Add SNP info to the data
objectWithSNPinfo <- addSnpInfo(object)

# Drop probes that contain either an SNP at the CpG interrogation or at the single nucleotide extension
objectSNPQCed <- dropLociWithSnps(objectWithSNPinfo, snps=c("SBE", "CpG", "Probe"), maf=0.05)
rm(objectWithSNPinfo)

detP <- detectionP(RGset)
Match1 <- match(colnames(objectSNPQCed),colnames(detP))
Match2 <- match(rownames(objectSNPQCed),rownames(detP))
stopifnot(!anyNA(Match1), !anyNA(Match2))
detPSNPQCed <- detP[Match2, Match1, drop = FALSE]
rm(Match1,Match2,detP)

failed <- !is.finite(detPSNPQCed) | detPSNPQCed > 0.01
rm(detPSNPQCed)
beta <- getBeta(objectSNPQCed)

# Drop probes that failed quality control via the detection p-value in greater than 20% of samples
failedCG02 <- rowMeans(failed)>0.2

# Get the list non-variable CpG sites i.e. those where beta values for all samples are <= 20% or >= 80%
ProbeInvar <- (rowSums(beta<=0.2)==ncol(beta))|(rowSums(beta>=0.8)==ncol(beta))
ListInvarProbe <- rownames(beta)[which(ProbeInvar)]

# Remove sex chromosome probes
keepIndex=!seqnames(objectSNPQCed) %in% c("chrX", "chrY") 
rm(objectSNPQCed)

keepIndex <- keepIndex&(!failedCG02)
rm(failedCG02)

beta[failed] <- NA
rm(failed)

betaQC <- beta[which(keepIndex),]
rm(beta,keepIndex)

# Reformat beta value
Methy <- as.data.frame(t(betaQC))
Methy$Subject <- colnames(betaQC)
rm(betaQC);gc()
Methy <- Methy[,c(ncol(Methy),1:(ncol(Methy)-1))] 
MethyName <- colnames(Methy)[-c(1)]

# Load and format covariates
load("./fast_svd.rda")
PC_Beta <- as.data.frame(ss$v[,1:4])
stopifnot(nrow(PC_Beta) == nrow(Methy))
# For unnamed SVD rows, fast_svd.rda must have the same sample order as Quan-norm.rda
PC_Beta$Subject <- if (is.null(rownames(ss$v))) Methy$Subject else rownames(ss$v)
stopifnot(setequal(PC_Beta$Subject, Methy$Subject))
load("./cellcount.rda") 
tmp <- prcomp(cellcount) 
pc_cell <- as.data.frame(tmp$x[,1:2]) 
pc_cell$Subject <- rownames(pc_cell) 

# Read and format subcortical volumes
Raw_Struc <- read.csv("./LandRvolumes.csv", colClasses = c(SubjID = "character")) 
Struc <- matrix(data=0, ncol=8, nrow=nrow(Raw_Struc)) 
colnames(Struc) <- c("Subject","Mthal", "Mcaud", "Mput", "Mpal", "Mhippo", "Mamyg", "Maccumb") 
Struc <- as.data.frame(Struc) 

Struc$Subject = Raw_Struc$SubjID 
Struc$Mthal <- rowMeans(Raw_Struc[,c("Lthal","Rthal")])
Struc$Mcaud <- rowMeans(Raw_Struc[,c("Lcaud","Rcaud")])
Struc$Mput <- rowMeans(Raw_Struc[,c("Lput","Rput")])
Struc$Mpal <- rowMeans(Raw_Struc[,c("Lpal","Rpal")])
Struc$Mhippo <- rowMeans(Raw_Struc[,c("Lhippo","Rhippo")])
Struc$Mamyg <- rowMeans(Raw_Struc[,c("Lamyg","Ramyg")])
Struc$Maccumb <- rowMeans(Raw_Struc[,c("Laccumb","Raccumb")])
StrucName <- colnames(Struc)[-1]
icv <- intersect(names(Raw_Struc),c("ICV","TIV","eTIV","EstimatedTotalIntraCranialVol"))
stopifnot(length(icv) == 1)
ICV <- Raw_Struc[,c("SubjID",icv)]
colnames(ICV)[1] <- "Subject" 

# Include site and batch indicators and AffectionStatus where applicable
Raw_Cov <- read.csv("SubCortCovs.csv", colClasses = "character")
names(Raw_Cov)[names(Raw_Cov) %in% c("SubjID","IID")] <- "Subject"
stopifnot(sum(names(Raw_Cov) == "Subject") == 1,
          all(c("Age","Sex", "FID") %in% names(Raw_Cov)))
stopifnot(!anyNA(Raw_Cov$FID))
for (i in setdiff(names(Raw_Cov), c("Subject","FID"))) {
  tmp <- as.numeric(Raw_Cov[[i]])
  if (any(is.na(tmp) & !is.na(Raw_Cov[[i]]))) stop("Check coding of ", i)
  Raw_Cov[[i]] <- tmp
}
Raw_Cov$Age_Square <- Raw_Cov$Age^2
Cov <- Raw_Cov
for (x in list(PC_Beta, pc_cell, ICV, Struc, Methy)) {
  stopifnot(!anyNA(x$Subject), !anyDuplicated(x$Subject))
}
stopifnot(!anyDuplicated(Cov$Subject), !anyNA(Cov$Subject))
for (x in list(PC_Beta, pc_cell, ICV)) Cov <- merge(Cov, x, by = "Subject")
Cov <- Cov[Cov$Subject %in% Methy$Subject & Cov$Subject %in% Struc$Subject, ]
Cov <- Cov[order(Cov$FID), ]
stopifnot(nrow(Cov) > 0)
Struc <- Struc[match(Cov$Subject, Struc$Subject), StrucName, drop = FALSE]
Methy <- Methy[match(Cov$Subject, Methy$Subject), MethyName, drop = FALSE]
Cov$Subject <- NULL

# Fit each CpG separately
groups <- list(All = rep(TRUE, nrow(Cov)))

for (group in names(groups)) {
  ind <- groups[[group]]
  if (!any(ind)) next
  covars <- Cov[ind,,drop = FALSE]
  if (group != "All") covars$AffectionStatus <- NULL
  AgeInformation <- data.frame(MinAge = min(covars$Age, na.rm = TRUE),
                               MaxAge = max(covars$Age, na.rm = TRUE),
                               MeanAge = mean(covars$Age, na.rm = TRUE))
  familyID <- match(covars$FID, unique(covars$FID))
  covars$FID <- NULL
  model <- paste("DNAm ~", paste(names(covars), collapse = " + "), "+ Volume")
  Origin_Beta <- Origin_SE <- Origin_P <- Origin_N <-
    matrix(NA_real_, ncol(Methy), ncol(Struc), dimnames = list(MethyName, StrucName))
  for (j in seq_along(Struc)) {
    x <- data.frame(covars, Volume = Struc[ind,j])
    ok <- complete.cases(x)
    for (i in seq_along(Methy)) {
      y <- Methy[ind,i]
      keep <- ok & is.finite(y)
      Origin_N[i,j] <- sum(keep)
      if (sum(keep) <= ncol(x) + 1 || sd(x$Volume[keep]) == 0 || sd(y[keep]) == 0) next
      dat <- data.frame(DNAm = y[keep], x[keep,,drop = FALSE])
      X <- model.matrix(~ ., dat[,-1])
      q <- qr(X)
      if (q$rank < ncol(X)) {
        retained <- colnames(X)[q$pivot[seq_len(q$rank)]]
        if (!"Volume" %in% retained) next
        dat <- dat[,c("DNAm",setdiff(retained,"(Intercept)")), drop = FALSE]
      }
      fid <- familyID[keep]
      fit <- gee(reformulate(names(dat)[-1], "DNAm"), data = dat, id = fid,
                 family = gaussian, corstr = "exchangeable", maxiter = 100)
      if (!is.null(fit$error) && fit$error != 0) next
      out <- summary(fit)$coefficients
      if (!"Volume" %in% rownames(out)) next
      Origin_Beta[i,j] <- out["Volume",1]
      Origin_SE[i,j] <- out["Volume",4]
      Origin_P[i,j] <- 2 * pnorm(-abs(out["Volume",5]))
    }
  }
  filename <- if (group == "All") cohort else paste(cohort,group,"Individuals",sep="_")
  save(Origin_Beta, Origin_SE, Origin_P, Origin_N, model, ListInvarProbe, AgeInformation,
       file = paste0("Output_of_",filename,"_Methylation_and_All_Subcortical_Structure.RData"))
}
