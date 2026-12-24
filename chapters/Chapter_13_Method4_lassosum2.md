---
title: "Chapter 13: Method 4: lassosum2 (Penalised Regression)"
nav_order: 14
---

# Chapter 13: Method 4: lassosum2 (Penalised Regression)

# Why this method exists

LDpred2 (Chapter 12) shrinks every beta, but under its "inf" version no beta ever becomes exactly zero, and its "grid" and "auto" versions need a Bayesian sampler. A different tradition in statistics, **penalised regression**, reaches a similar goal another way: fit all variants jointly, but charge a "penalty" for every unit of effect size. Variants without enough evidence are pushed to exactly zero; the rest shrink.

**lassosum** (Mak et al. 2017) brought this idea to summary statistics; **lassosum2** (Privé et al. 2022) re-implemented it to use the same inputs as LDpred2.

Think of packing a small suitcase for a trip. Every item has a "cost" in space. You only pack things that are worth more than the space they take; the rest stays home. The penalty $$\lambda$$ is how small the suitcase is.

# The idea: the lasso with LD

With individual-level data, the **lasso** finds the weights $$\boldsymbol\beta$$ that fit the trait well while keeping the total size of the weights small:

$$
\min_{\boldsymbol\beta}\; \underbrace{\lVert \mathbf y - \mathbf X \boldsymbol\beta \rVert^2}_{\text{fit}} + \underbrace{2\lambda \sum_j \lvert \beta_j \rvert}_{\text{penalty}}
$$

lassosum rewrites the "fit" part using only GWAS summary statistics and an LD matrix $$\mathbf R$$, and adds a small extra $$\delta$$ that stabilises an imperfect LD reference:

$$
\min_{\boldsymbol\beta}\; \boldsymbol\beta^\top (\mathbf R + \delta \mathbf I) \boldsymbol\beta - 2 \boldsymbol\beta^\top \hat{\boldsymbol\beta}_{\text{GWAS}} + 2\lambda \sum_j \lvert \beta_j \rvert
$$

# Worked by hand: soft-thresholding

The solution is found one variant at a time (**coordinate descent**). For variant $$j$$, first remove what its neighbours already explain:

$$
u_j = \hat\beta_{j,\text{GWAS}} - \sum_{k \ne j} R_{jk}\,\beta_k
$$

then apply the **soft-threshold** rule:

$$
\beta_j = \frac{\operatorname{sign}(u_j)\,\max(\lvert u_j \rvert - \lambda,\; 0)}{1 + \delta}
$$

In words: if the evidence $$|u_j|$$ is smaller than the penalty $$\lambda$$, the weight is **exactly zero**. Otherwise it is the evidence minus the penalty, divided by $$1 + \delta$$.

## Five real chr22 variants, no LD between them


``` r
library(bigsnpr); library(data.table)
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds"); G <- obj$genotypes; map <- obj$map
pan <- fread("../data/g1000_population_panel.txt")
pop <- pan[match(obj$fam$sample.ID, pan$sample), ]; eur <- which(pop$super_pop == "EUR")
qc <- fread("../data/height_gwas_chr22_qc.txt.gz")
sumstats <- data.frame(chr = qc$CHR, pos = qc$POS, rsid = qc$SNP, a0 = qc$Other_Allele, a1 = qc$Tested_Allele,
                       beta = qc$BETA, beta_se = qc$SE, p = qc$P, n_eff = qc$N)
info <- setNames(map[, c("chromosome", "physical.pos", "allele1", "allele2")], c("chr", "pos", "a1", "a0"))
df <- snp_match(sumstats, info)
```


``` r
# Five variants spread along chr22 (far apart, so LD between them is negligible)
pick <- df[df$rsid %in% c("rs9997", "rs4303813", "rs2413485", "rs1000427", "rs5746679"), ]
b_std <- (pick$beta / pick$beta_se) / sqrt(pick$n_eff)   # standardised GWAS effects
soft <- function(u, lambda, delta) sign(u) * pmax(abs(u) - lambda, 0) / (1 + delta)

lambda <- 0.004; delta <- 0.01
data.frame(rsid = pick$rsid, p = signif(pick$p, 2), gwas_effect = round(b_std, 5),
           above_penalty = abs(b_std) > lambda, lassosum = round(soft(b_std, lambda, delta), 5))
```

```
##        rsid       p gwas_effect above_penalty lassosum
## 1 rs5746679 1.5e-01     0.00179         FALSE  0.00000
## 2    rs9997 1.4e-13     0.00897          TRUE  0.00492
## 3 rs4303813 3.0e-49    -0.01773          TRUE -0.01359
## 4 rs1000427 1.7e-03     0.00377         FALSE  0.00000
## 5 rs2413485 1.3e-23     0.01188          TRUE  0.00780
```

**By hand for rs4303813** (the strongest): $$|u| = 0.01773$$ is above $$\lambda = 0.004$$, so

$$
\beta = \frac{0.01773 - 0.004}{1 + 0.01} = 0.01359
$$

(keeping its sign). Variants whose evidence falls below $$\lambda$$ get weight 0: the suitcase is full.


``` r
u <- seq(-0.015, 0.015, length.out = 300)
par(mar = c(5, 5, 3, 1), las = 1)
plot(u, u, type = "l", lty = 2, col = "grey50", xlab = "GWAS effect (standardised)", ylab = "Weight",
     main = "Soft-thresholding: small effects become exactly zero")
lines(u, soft(u, 0.004, 0.01), lwd = 3, col = "#0E7C7B")
lines(u, soft(u, 0.008, 0.01), lwd = 3, col = "#D97706")
legend("topleft", c("no penalty", "lambda = 0.004", "lambda = 0.008"), col = c("grey50", "#0E7C7B", "#D97706"),
       lty = c(2, 1, 1), lwd = c(1, 3, 3), bty = "n")
```

![plot of chunk fig-soft](figures/ch13-fig-soft-1.png)

# Running lassosum2 on chromosome 22 (height)


``` r
corr0 <- snp_cor(G, ind.row = eur, ind.col = df$`_NUM_ID_`, size = 1000,
                 infos.pos = map$physical.pos[df$`_NUM_ID_`], ncores = 1)
corr <- as_SFBM(corr0, tempfile(), compact = TRUE)
df_beta <- data.frame(beta = df$beta, beta_se = df$beta_se, n_eff = df$n_eff)

beta_lasso <- snp_lassosum2(corr, df_beta, delta = c(0.001, 0.01, 0.1, 1), nlambda = 10, maxiter = 500, ncores = 1)
params <- attr(beta_lasso, "grid_param")
params$nonzero <- colSums(beta_lasso != 0, na.rm = TRUE)
head(params[order(params$delta, -params$lambda), c("lambda", "delta", "num_iter", "nonzero")], 10)
```

```
##          lambda delta num_iter nonzero
## 1  0.0111954539 0.001       92      16
## 2  0.0070638538 0.001      165      71
## 3  0.0044569905 0.001      225     228
## 4  0.0028121709 0.001      190     603
## 5  0.0017743599 0.001       22       0
## 6  0.0011195454 0.001       13       0
## 7  0.0007063854 0.001       10       0
## 8  0.0004456990 0.001        8       0
## 9  0.0002812171 0.001        7       0
## 10 0.0001774360 0.001        7       0
```

Notice the rows near the bottom with **0** variants kept even though $$\lambda$$ is small. These are settings where the algorithm did not settle (lassosum2 stops such a run early and returns no weights), which happens on a single chromosome with a weak $$\delta$$. Such settings are simply skipped when we choose the best one.

Each column of the result is one score: one pair of $$(\lambda, \delta)$$. A large $$\lambda$$ keeps few variants; a small $$\lambda$$ keeps many. As with C+T thresholds and the LDpred2 grid, choosing between them needs a validation set with the trait measured.


``` r
sub <- params[params$delta == 0.01, ]
par(mar = c(5, 5, 3, 1), las = 1)
plot(sub$lambda, sub$nonzero, log = "xy", type = "b", pch = 19, col = "#0E7C7B", lwd = 2,
     xlab = "Penalty lambda (log scale)", ylab = "Variants with non-zero weight (log scale)",
     main = "A bigger penalty keeps fewer chr22 variants (delta = 0.01)")
```

![plot of chunk fig-path](figures/ch13-fig-path-1.png)

# Running lassosum2 on the asthma study, with validation


``` r
source("../scripts/asthma_setup.R")
R <- cor(Xb)
corr_a <- as_SFBM(as(Matrix::Matrix(R, sparse = TRUE), "dgCMatrix"), tempfile())
df_beta_a <- data.frame(beta = gwas$beta, beta_se = gwas$se, n_eff = n_eff)

beta_l <- snp_lassosum2(corr_a, df_beta_a, delta = c(0.001, 0.01, 0.1, 1), nlambda = 15, maxiter = 1000, ncores = 1)
pa <- attr(beta_l, "grid_param")
pa$nonzero <- colSums(beta_l != 0, na.rm = TRUE)
# Settings that did not converge give missing weights (NA); skip those, and empty scores
pa$AUC <- apply(beta_l, 2, function(b) if (all(is.finite(b)) && any(b != 0)) evaluate(Xv %*% b, val)["AUC"] else NA)
pa[order(-pa$AUC), c("lambda", "delta", "nonzero", "AUC")][1:5, ]
```

```
##         lambda delta nonzero       AUC
## 40 0.004015420  0.10      46 0.5272106
## 39 0.005458386  0.10      45 0.5259203
## 38 0.007419893  0.10      41 0.5258824
## 21 0.013710847  0.01      26 0.5250095
## 37 0.010086278  0.10      36 0.5250095
```

``` r
best <- which.max(pa$AUC)
```


``` r
round(evaluate(Xt %*% beta_l[, best], test), 3)
```

```
##       AUC OR_per_SD         p 
##     0.524     1.161     0.288
```

``` r
save_scores("lassosum2", as.vector(Xv %*% beta_l[, best]), as.vector(Xt %*% beta_l[, best]))
```

The chosen setting keeps 46 of 51 SNPs. As before, the test AUC is modest, for the reasons explained in Chapter 6.

# Running the original lassosum

The original `lassosum` R package (Mak et al. 2017) works directly with PLINK files and also offers "pseudovalidation", which picks $$\lambda$$ without a validation set:


``` r
library(lassosum)                                  # remotes::install_github("tshmak/lassosum")
cor <- p2cor(p = ss$P, n = ss$N, sign = ss$BETA)   # z-score -> correlation
out <- lassosum.pipeline(cor = cor, chr = ss$CHR, pos = ss$POS, A1 = ss$A1, A2 = ss$A2,
                         ref.bfile = "ref_eur", test.bfile = "target", LDblocks = "EUR.hg19")
v <- validate(out, pheno = pheno)                  # or pseudovalidate(out)
```

# Strengths and weaknesses

| Strengths | Weaknesses |
|---|---|
| Fast; gives sparse scores (many exact zeros) | Needs a validation set to pick $$\lambda$$ and $$\delta$$ |
| Uses the same inputs as LDpred2 | The lasso can pick one of two linked variants somewhat arbitrarily |
| Often performs close to LDpred2 | Pseudovalidation is less reliable than real validation |

# References

1. Tibshirani R. Regression shrinkage and selection via the lasso. *J R Stat Soc B.* 1996;58(1):267-288.
2. Mak TSH, Porsch RM, Choi SW, Zhou X, Sham PC. Polygenic scores via penalized regression on summary statistics. *Genet Epidemiol.* 2017;41(6):469-480.
3. Privé F, Arbel J, Aschard H, Vilhjálmsson BJ. Identifying and correcting for misspecifications in GWAS summary statistics and polygenic scores. *HGG Adv.* 2022;3(4):100136.
