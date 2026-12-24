---
title: "Chapter 11: Method 2: Clumping and Thresholding (C+T)"
nav_order: 12
---

# Chapter 11: Method 2: Clumping and Thresholding (C+T)

# Why this method exists

Chapter 10 used a ready-made list of variants. When there is no such list, we build our own from a GWAS. The first idea is "use all variants". Two problems appear at once:

1. **Echoes.** A GWAS signal shows up as a tower of neighbouring variants in LD (Chapter 3). Adding all of them counts the same signal many times.
2. **Noise.** Most variants have no real effect. Their small, noisy betas add random noise to everyone's score.

**Clumping and thresholding (C+T)** fixes both with two simple rules:

- **Clumping:** in each region, keep only the variant with the strongest evidence and remove its LD echoes.
- **Thresholding:** keep only variants whose p-value is below a cut-off $$P_T$$.

Think of a group photo where some friends appear in several shots. Clumping keeps the sharpest photo of each person (removes duplicates); thresholding keeps only photos that are in focus (removes blur).

# Part A: clumping, worked by hand on the chr22 height tower


``` r
library(bigsnpr); library(data.table)
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds"); G <- obj$genotypes; map <- obj$map
pan <- fread("../data/g1000_population_panel.txt")
pop <- pan[match(obj$fam$sample.ID, pan$sample), ]; eur <- which(pop$super_pop == "EUR")

qc <- fread("../data/height_gwas_chr22_qc.txt.gz")      # QC'd GWAS from Chapter 7
sumstats <- data.frame(chr = qc$CHR, pos = qc$POS, rsid = qc$SNP, a0 = qc$Other_Allele, a1 = qc$Tested_Allele,
                       beta = qc$BETA, beta_se = qc$SE, p = qc$P, n_eff = qc$N)
info <- setNames(map[, c("chromosome", "physical.pos", "allele1", "allele2")], c("chr", "pos", "a1", "a0"))
df <- snp_match(sumstats, info)                       # harmonised, as in Chapter 9
```

## The algorithm

1. Sort all variants by p-value, smallest first.
2. Take the top variant. It is the **index variant** of a new clump.
3. Remove every other variant within a window (here 250,000 letters) that is in LD with it above a threshold (here $$r^2 > 0.1$$).
4. Take the next remaining variant and repeat, until none are left.

## Six variants from the tower


``` r
tw <- df[df$pos > 33.03e6 & df$pos < 33.07e6, ]
tw <- tw[order(tw$p), ][1:6, c("rsid", "pos", "beta", "p", "_NUM_ID_")]
tw
```

```
##            rsid      pos    beta       p _NUM_ID_
## 10602 rs4303813 33046628 -0.0295 3.0e-49    12324
## 10607 rs5754189 33048338 -0.0299 1.1e-48    12330
## 10611  rs717168 33050136 -0.0298 2.1e-48    12335
## 10608 rs1012366 33048925 -0.0298 2.2e-48    12331
## 10613 rs5754190 33050466 -0.0306 8.8e-48    12339
## 10605 rs5749480 33047706 -0.0299 1.2e-45    12328
```

``` r
# r-squared among these six variants, in the 503 Europeans
R2 <- cor(G[eur, tw$`_NUM_ID_`])^2
dimnames(R2) <- list(tw$rsid, tw$rsid)
round(R2, 2)
```

```
##           rs4303813 rs5754189 rs717168 rs1012366 rs5754190 rs5749480
## rs4303813      1.00      0.84     0.84      0.84      0.74      0.78
## rs5754189      0.84      1.00     1.00      1.00      0.82      0.86
## rs717168       0.84      1.00     1.00      1.00      0.82      0.86
## rs1012366      0.84      1.00     1.00      1.00      0.82      0.86
## rs5754190      0.74      0.82     0.82      0.82      1.00      0.97
## rs5749480      0.78      0.86     0.86      0.86      0.97      1.00
```

**Round 1:** the smallest p-value is rs4303813, so it becomes the index variant. Every other variant in the list has $$r^2$$ with it of 0.84, 0.84, 0.84, 0.74, 0.78. All are above 0.1, so all are removed as echoes.

**Result:** from these six significant variants, clumping keeps **one**. Its marginal beta now stands for the whole region.

## Clumping the whole of chr22


``` r
# S = how strong each variant is: here -log10(p), so the strongest variant wins each clump.
# S needs one value per column of G; variants not in the GWAS are excluded anyway.
S <- rep(NA_real_, ncol(G)); S[df$`_NUM_ID_`] <- -log10(df$p)
keep <- snp_clumping(G, infos.chr = map$chromosome, ind.row = eur, S = S,
                     exclude = setdiff(cols_along(G), df$`_NUM_ID_`), thr.r2 = 0.1, size = 250,
                     infos.pos = map$physical.pos, ncores = 1)
kept <- df[match(keep, df$`_NUM_ID_`), ]
c(variants_before = nrow(df), index_variants_after = nrow(kept))
```

```
##      variants_before index_variants_after 
##                25541                 2174
```

Clumping reduces 25,541 variants to 2,174 roughly independent ones.

# Part B: thresholding

After clumping, we choose a p-value cut-off $$P_T$$. Which one? There is no universal answer:

- A strict cut-off (for example $$5 \times 10^{-8}$$) keeps only certain signals but misses many real small effects.
- A loose cut-off (for example 0.5) keeps more real effects but also much more noise.

The best cut-off depends on the trait and the GWAS size, so we try a **grid** of cut-offs and choose the one that predicts best in the **validation** set.


``` r
pt <- c(5e-8, 1e-6, 1e-4, 1e-3, 0.01, 0.05, 0.1, 0.5, 1)
n_snps <- sapply(pt, function(t) sum(kept$p < t))
scores <- sapply(pt, function(t) {
  k <- kept[kept$p < t, ]
  if (nrow(k) == 0) return(rep(0, nrow(G)))
  big_prodVec(G, k$beta, ind.col = k$`_NUM_ID_`)
})
colnames(scores) <- paste0("P<", pt)
data.frame(threshold = pt, variants_in_score = n_snps)
```

```
##   threshold variants_in_score
## 1     5e-08                72
## 2     1e-06               103
## 3     1e-04               170
## 4     1e-03               252
## 5     1e-02               420
## 6     5e-02               709
## 7     1e-01               915
## 8     5e-01              1712
## 9     1e+00              2170
```


``` r
# How similar are the scores at different thresholds? (correlations in Europeans)
round(cor(scores[eur, ])[c(1, 3, 5, 7, 9), c(1, 3, 5, 7, 9)], 2)
```

```
##         P<5e-08 P<1e-04 P<0.01 P<0.1  P<1
## P<5e-08    1.00    0.88   0.80  0.75 0.71
## P<1e-04    0.88    1.00   0.91  0.85 0.82
## P<0.01     0.80    0.91   1.00  0.94 0.90
## P<0.1      0.75    0.85   0.94  1.00 0.97
## P<1        0.71    0.82   0.90  0.97 1.00
```

Scores built at nearby thresholds are similar; scores at very different thresholds are not. **Without measured height in our target sample, we cannot tell which threshold is best for height.** That needs a validation set with the trait measured, which is exactly what Part C does with asthma.

# Part C: the full C+T pipeline on the asthma study

The asthma data has outcomes, so we can do the complete method: GWAS in the base set, clumping, a threshold grid scored in the validation set, and one final check in the test set.


``` r
source("../scripts/asthma_setup.R")                    # base / val / test, GWAS on the base set
head(gwas[order(gwas$p), ], 5)
```

```
##                 snp       beta        se         z          p
## rs512625   rs512625 -0.3006263 0.1498892 -2.005658 0.04489280
## rs184448   rs184448  0.2613734 0.1423028  1.836740 0.06624823
## rs6084432 rs6084432  0.2991462 0.1742475  1.716789 0.08601778
## rs324960   rs324960 -0.2313123 0.1514013 -1.527809 0.12655989
## rs2303063 rs2303063 -0.1978090 0.1354252 -1.460652 0.14411104
```

## Clumping by hand on three asthma SNPs

This dataset gives no chromosome positions, so we clump by LD alone (any distance), using the base set to measure LD.


``` r
ord <- gwas$snp[order(gwas$p)]
R <- cor(Xb)                                           # LD (correlation) among the 51 SNPs, base set
top3 <- ord[1:3]
round(R[top3, top3]^2, 3)
```

```
##           rs512625 rs184448 rs6084432
## rs512625     1.000    0.001     0.035
## rs184448     0.001    1.000     0.000
## rs6084432    0.035    0.000     1.000
```

The three strongest SNPs have $$r^2$$ well below 0.1 with each other, so all three survive as separate index variants.


``` r
clump_ld <- function(order_snps, R2, thr = 0.1) {      # the 4-step algorithm, written out
  remaining <- order_snps; kept <- c()
  while (length(remaining) > 0) {
    idx <- remaining[1]; kept <- c(kept, idx)
    remaining <- remaining[-1]
    remaining <- remaining[R2[idx, remaining] <= thr]  # drop echoes of the index SNP
  }
  kept
}
clumped <- clump_ld(ord, R^2, thr = 0.1)
c(snps_before = length(snps), index_snps_after = length(clumped))
```

```
##      snps_before index_snps_after 
##               51               14
```

## Choose the threshold in the validation set


``` r
pt_a <- c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1)
res <- t(sapply(pt_a, function(t) {
  use <- gwas[gwas$snp %in% clumped & gwas$p < t, ]
  if (nrow(use) == 0) return(c(n = 0, AUC = NA, OR_per_SD = NA, p = NA))
  sv <- Xv[, use$snp, drop = FALSE] %*% use$beta       # validation scores
  c(n = nrow(use), evaluate(sv, val))
}))
res <- data.frame(threshold = pt_a, res); res[, -1] <- round(res[, -1], 3)
res
```

```
##   threshold  n   AUC OR_per_SD     p
## 1      0.01  0    NA        NA    NA
## 2      0.05  1 0.455     0.807 0.107
## 3      0.10  3 0.475     0.966 0.800
## 4      0.20  4 0.486     1.022 0.872
## 5      0.30  6 0.517     1.058 0.674
## 6      0.50 11 0.492     0.943 0.665
## 7      1.00 14 0.503     0.964 0.785
```

``` r
best_t <- pt_a[which.max(res$AUC)]
best_t
```

```
## [1] 0.3
```

The validation set favours $$P_T = 0.3$$. Only now, with the threshold fixed, do we look at the test set, once:


``` r
use <- gwas[gwas$snp %in% clumped & gwas$p < best_t, ]
s_val  <- as.vector(Xv[, use$snp, drop = FALSE] %*% use$beta)
s_test <- as.vector(Xt[, use$snp, drop = FALSE] %*% use$beta)
round(evaluate(s_test, test), 3)
```

```
##       AUC OR_per_SD         p 
##     0.551     1.286     0.078
```

``` r
save_scores("CT", s_val, s_test)
```


``` r
par(mar = c(5, 5, 3, 1), las = 1)
plot(seq_along(pt_a), res$AUC, type = "b", pch = 19, lwd = 2, col = "#0E7C7B", xaxt = "n", ylim = c(0.45, 0.65),
     xlab = "P-value threshold", ylab = "AUC in the validation set", main = "C+T on asthma: choosing the threshold")
axis(1, at = seq_along(pt_a), labels = pt_a); abline(h = 0.5, lty = 2)
```

![plot of chunk fig-grid](figures/ch11-fig-grid-1.png)

As Chapter 6 predicted from the small base sample, the asthma scores barely beat a coin toss (AUC 0.5). The method works correctly; the data simply contain little genetic signal. Here the test AUC (0.551) happens to be higher than the best validation AUC (0.517). With so little signal, both numbers bounce around by chance. In general, though, picking the best of many thresholds **flatters** the validation result, so the test AUC is usually the lower one. **That is why the test set must stay untouched until the end.**

# Running C+T with standard software

The same steps are automated by PLINK (clumping) and PRSice-2 (clumping, thresholding and validation in one go):


``` r
# PLINK 1.9 clumping
system("plink --bfile target --clump gwas.txt --clump-p1 1 --clump-r2 0.1 --clump-kb 250 --out clumped")

# PRSice-2: clumping + a fine threshold grid + validation, in one command
system(paste("Rscript PRSice.R --prsice PRSice_linux --base gwas.txt --snp SNP --A1 A1 --A2 A2",
             "--stat BETA --pvalue P --target target --binary-target T --pheno pheno.txt",
             "--cov covariates.txt --clump-r2 0.1 --clump-kb 250 --out prsice_result"))
```

PRSice-2 tests thousands of thresholds, which makes over-fitting to the validation set worse. Always confirm its best score in a separate test set, or use permutation p-values (its `--perm` option).

# Strengths and weaknesses

| Strengths | Weaknesses |
|---|---|
| Simple, fast, easy to explain | Throws away information: one variant per region, marginal betas only |
| Works with summary statistics and an LD reference | Results depend on the $$r^2$$, window and threshold chosen |
| Widely used, many tools | Needs a validation set; picking the best threshold over-fits |

# References

1. Choi SW, O'Reilly PF. PRSice-2: Polygenic Risk Score software for biobank-scale data. *GigaScience.* 2019;8(7):giz082.
2. International Schizophrenia Consortium. Common polygenic variation contributes to risk of schizophrenia and bipolar disorder. *Nature.* 2009;460(7256):748-752.
3. Privé F, Vilhjálmsson BJ, Aschard H, Blum MGB. Making the most of clumping and thresholding for polygenic scores. *Am J Hum Genet.* 2019;105(6):1213-1221.
