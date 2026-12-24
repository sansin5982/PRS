# Shared set-up for the asthma method chapters (11-15). Sourced at the top of each chapter.
# Creates: base / val / test data, genotype matrices Xb / Xv / Xt (missing filled with base means),
#          the base GWAS table 'gwas', and helper functions evaluate() and save_scores().
a    <- read.csv("../data/asthma_prs.csv")
snps <- names(a)[9:59]
base <- a[a$role == "base", ]; val <- a[a$role == "validation", ]; test <- a[a$role == "test", ]

fill_missing <- function(d) {                      # missing genotype -> average dosage in the base set
  X <- as.matrix(d[, snps])
  for (k in seq_along(snps)) X[is.na(X[, k]), k] <- mean(base[[snps[k]]], na.rm = TRUE)
  X
}
Xb <- fill_missing(base); Xv <- fill_missing(val); Xt <- fill_missing(test)

# Base GWAS: one logistic regression per SNP, adjusted for country, age and sex.
gwas <- t(sapply(snps, function(s)
  summary(suppressWarnings(glm(asthma ~ Xb[, s] + factor(country) + age + gender,
                               family = binomial, data = base)))$coefficients[2, ]))
gwas <- data.frame(snp = snps, beta = gwas[, 1], se = gwas[, 2], z = gwas[, 3], p = gwas[, 4])

# Effective sample size for a case-control GWAS: 4 / (1/cases + 1/controls)
n_eff <- 4 / (1 / sum(base$asthma == 1) + 1 / sum(base$asthma == 0))

# How well does a score separate cases from controls? AUC of the score alone,
# and the score's odds ratio per SD and p-value after adjusting for country, age and sex.
evaluate <- function(score, d) {
  z <- as.vector(scale(score))
  fit <- suppressWarnings(glm(asthma ~ z + factor(country) + age + gender, family = binomial, data = d))
  c(AUC = as.numeric(pROC::auc(d$asthma, z, direction = "<", quiet = TRUE)),
    OR_per_SD = unname(exp(coef(fit)["z"])), p = summary(fit)$coefficients["z", 4])
}

# Keep each method's chosen score for validation and test people (used in Chapters 15-19).
save_scores <- function(method, val_score, test_score) {
  f <- "../data/asthma_scores.csv"
  s <- if (file.exists(f)) read.csv(f) else data.frame(id = c(val$id, test$id), role = c(val$role, test$role))
  s[[method]] <- c(val_score, test_score)
  write.csv(s, f, row.names = FALSE)
}
