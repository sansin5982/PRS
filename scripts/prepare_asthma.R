# Prepare the real asthma case-control study (SNPassoc package) for PRS analysis.
# Run once from the Rmd/ folder:  source("../scripts/prepare_asthma.R")
# Output: ../data/asthma_prs.csv (one row per person) and ../data/asthma_alleles.csv (one row per SNP)

library(SNPassoc)
data(asthma)                                   # 1,578 people, 51 SNPs, real outcomes

snps <- names(asthma)[7:57]                     # the 51 SNP columns, stored as letters, e.g. "GC"

# For each SNP, decide which allele to count: the less common one (the "minor" allele).
count_allele <- function(g) {
  g <- as.character(g)
  alleles <- unlist(strsplit(g[!is.na(g)], ""))  # split "GC" into "G" and "C"
  tab <- sort(table(alleles))                    # count each letter across everyone
  names(tab)[1]                                  # the rarer letter
}
alleles <- data.frame(snp = snps,
                      counted_allele = sapply(asthma[, snps], count_allele))
alleles$other_allele <- sapply(seq_along(snps), function(k) {
  g <- as.character(asthma[[snps[k]]]); a <- unique(unlist(strsplit(g[!is.na(g)], "")))
  setdiff(a, alleles$counted_allele[k])[1]
})

# Dosage = how many copies of the counted allele each person has (0, 1, 2), NA if missing.
dosage <- sapply(seq_along(snps), function(k) {
  g <- as.character(asthma[[snps[k]]])
  ifelse(is.na(g), NA, (substr(g, 1, 1) == alleles$counted_allele[k]) +
                       (substr(g, 2, 2) == alleles$counted_allele[k]))
})
colnames(dosage) <- snps

# A fixed random split, the same for every chapter:
#   50% "base" (to estimate SNP effects), 25% "validation" (to tune methods), 25% "test" (final check).
# Split separately within cases and within controls, so each part has the same case share.
set.seed(2026)
role <- character(nrow(asthma))
for (status in 0:1) {
  idx <- sample(which(asthma$casecontrol == status))
  n <- length(idx)
  role[idx] <- rep(c("base", "validation", "test"), times = c(round(n / 2), round(n / 4), n - round(n / 2) - round(n / 4)))
}

out <- data.frame(id = seq_len(nrow(asthma)), role = role,
                  asthma = asthma$casecontrol, country = asthma$country, gender = asthma$gender,
                  age = asthma$age, bmi = asthma$bmi, smoke = asthma$smoke, dosage)
write.csv(out, "../data/asthma_prs.csv", row.names = FALSE)
write.csv(alleles, "../data/asthma_alleles.csv", row.names = FALSE)
