#### C14_2 and subcortical volumes in ENIGMA ####
# One EWAS file per cohort, e.g. DBIS.RData and ADNI.RData
# Specify the sample size for each cohort.
# Sample sizes below are provided as examples.
# Check the EWAS summary statistics, as sample sizes may vary across CpGs and subcortical regions.
N <- c(ADNI = 77, DBIS = 770, FOR2107Marburg = 436, FOR2107Munster = 398,
       GenR = 433, IMAGENE = 188, LBC1936 = 514, MPIP = 557, NTR = 220,
       OATS = 151, PAFIP = 46, PPMI = 164, SHIPTREND = 409, SYS = 381)

volumes <- c("Maccumb","Mthal","Mcaud","Mput")
probes <- c("cg02000318","cg02005600","cg02916332","cg04265576","cg04863892",
            "cg05928186","cg09549073","cg14882265","cg16880946","cg17432857",
            "cg17569124","cg17642941","cg18436984","cg19759481","cg20817131",
            "cg22469274","cg23129930","cg25307665","cg25390165","cg26023912")

# Use the archived cohort estimates to repeat the second step only.
# Set to FALSE to start from the 20 CpG estimates in each RData file.
from.summary <- TRUE
if (from.summary) {
  input <- "cohort_level_results_excluding_QTIM_UCLA.csv"
  if (!file.exists(input)) input <- file.path("..","archive","NewAnalysis",
                          "meta_analysis_excluding_QTIM_UCLA",input)
  results <- read.csv(input)
  stopifnot(all(results$n_cpg == 20), all(results$se > 0),
            all(is.finite(results$beta)), all(is.finite(results$se)),
            max(abs(results$beta / results$se - results$z)) < 1e-7)
  results <- results[,c("cohort","region_code","N","beta","se","z")]
} else {
  # Fixed effect analysis of the 20 CpGs within each cohort
  results <- data.frame()
  for (i in names(N)) {
    dat <- new.env()
    filename <- paste0(i,".RData")
    if (!file.exists(filename))
      filename <- paste0("Output_of_",i,"_Methylation_and_All_Subcortical_Structure.RData")
    load(filename, envir = dat)
    selected <- i %in% c("ADNI","IMAGENE","MPIP")
    Beta <- if (selected) dat$Select_Beta else dat$Origin_Beta
    SE <- if (selected) dat$Select_SE else dat$Origin_SE
    stopifnot(!anyDuplicated(rownames(Beta)), !anyDuplicated(rownames(SE)),
              all(probes %in% rownames(Beta)), all(probes %in% rownames(SE)))
    for (j in if (selected) volumes[1:2] else volumes) {
      b <- Beta[probes,j]
      se <- SE[probes,j]
      stopifnot(all(is.finite(b)), all(is.finite(se)), all(se > 0))
      w <- 1 / se^2
      beta <- sum(w * b) / sum(w)
      s <- sqrt(1 / sum(w))
      results <- rbind(results, data.frame(cohort = i, region_code = j,
                         N = N[[i]], beta = beta, se = s, z = beta / s))
    }
    rm(dat, Beta, SE)
  }
}

# Check cohort availability for each volume
stopifnot(setequal(results$region_code,volumes))
for (j in volumes) {
  expected <- names(N)
  if (j %in% c("Mcaud","Mput")) expected <- setdiff(expected,c("ADNI","IMAGENE","MPIP"))
  ids <- results$cohort[results$region_code == j]
  stopifnot(!anyDuplicated(ids), setequal(ids, expected))
}

results$N_input <- results$N
results$N <- unname(N[results$cohort])
print(subset(results,N_input != N))

# Combine the cohort Z statistics using square root sample size weights
results$weight_pct <- NA_real_
meta <- data.frame()
for (j in volumes) {
  tmp <- results[results$region_code == j, ]
  w <- sqrt(tmp$N)
  results$weight_pct[results$region_code == j] <- 100 * w / sum(w)
  Z <- sum(w * tmp$z) / sqrt(sum(w^2))
  meta <- rbind(meta, data.frame(Volume = j, Cohorts = nrow(tmp), N = sum(tmp$N),
                                  Z = Z, P = 2 * pnorm(-abs(Z))))
}
print(meta)
write.csv(results, "C14_2_by_cohort.csv", row.names = FALSE)
write.csv(meta, "C14_2_meta_analysis.csv", row.names = FALSE)
