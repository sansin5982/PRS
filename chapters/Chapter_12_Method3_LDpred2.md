---
title: "Chapter 12: Method 3: LDpred2"
nav_order: 13
---

# Chapter 12: Method 3: LDpred2

# Why this method exists

C+T (Chapter 11) keeps one variant per region and throws the rest away. It also uses the marginal betas as they are, even though most of them are inflated by noise. Two things are lost:

1. **Information.** Neighbouring variants can carry extra signal (Chapter 3 showed variants hidden in the marginal view).
2. **Shrinkage.** A GWAS beta is the true effect plus noise. A good score should shrink noisy betas towards zero.

**LDpred2** keeps all variants. It looks at each region as a whole, uses an LD reference to work out how the signal should be shared between linked variants, and shrinks the betas according to how much signal the trait is expected to have.

Think of a teacher grading group projects. C+T gives the whole grade to the student who spoke loudest and zero to the rest. LDpred2 looks at who did what and shares the credit fairly, while being cautious with grades based on little evidence.

# The idea in plain language: Bayesian shrinkage

LDpred2 uses **Bayes' rule**: combine what we expected before seeing the data (the *prior*) with what the data say, to get an updated belief (the *posterior*).

- **Prior:** most variants have tiny effects; total heritability is $$h^2$$, shared over $$M$$ variants.
- **Data:** the GWAS betas, and LD between variants.
- **Posterior:** each variant's best guess of its true effect. This becomes its weight.

Imagine a new restaurant with one five-star review. You do not believe it is the best in town yet; your belief moves only a little above average. With 500 five-star reviews, you believe it much more. Shrinkage is exactly this: a weight moves away from zero only as far as the evidence allows.

# Worked by hand: LDpred-inf on two linked variants

The simplest version, **LDpred-inf**, assumes every variant has a small effect drawn from a normal distribution. For standardised effects, its formula is:

$$
\hat{\boldsymbol\beta}_{\text{post}} = \left( \mathbf{R} + \frac{M}{N h^2}\,\mathbf{I} \right)^{-1} \hat{\boldsymbol\beta}_{\text{GWAS}}
$$

- $$\mathbf{R}$$ is the LD (correlation) matrix of the variants.
- $$\frac{M}{N h^2}$$ is the amount of shrinkage: more variants ($$M$$), smaller GWAS ($$N$$) or lower heritability means more shrinkage.
- $$\mathbf{I}$$ is the identity matrix (1 on the diagonal, 0 elsewhere).

Without LD ($$\mathbf R = \mathbf I$$), each beta is simply multiplied by $$\frac{1}{1 + M/(N h^2)}$$.

## Real numbers

We use the two neighbouring chr22 variants from Chapter 2, **rs4303813** and **rs5754189**.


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
two <- df[df$rsid %in% c("rs4303813", "rs5754189"), ]
two[, c("rsid", "beta", "beta_se", "n_eff")]
```

```
##            rsid    beta beta_se  n_eff
## 10602 rs4303813 -0.0295   0.002 692275
## 10607 rs5754189 -0.0299   0.002 695852
```

``` r
# Standardised GWAS effects: z / sqrt(N)
b_std <- (two$beta / two$beta_se) / sqrt(two$n_eff)
r <- cor(G[eur, two$`_NUM_ID_`])[1, 2]                 # LD between them, Europeans
M <- nrow(df); N <- mean(df$n_eff); h2 <- 0.005         # chr22 h2 is about 0.005 (Chapter 7)
lambda <- M / (N * h2)
round(c(b_std, r = r, lambda = lambda), 5)
```

```
##                          r   lambda 
## -0.01773 -0.01792  0.91800  7.39000
```

So $$\lambda = M/(N h^2) = 25541 / (6.91232 &times; 10<sup>5</sup> \times 0.005) = 7.39$$, and

$$
\mathbf{R} + \lambda \mathbf{I} =
\begin{pmatrix} 1 + 7.39 & 0.918 \\ 0.918 & 1 + 7.39 \end{pmatrix}
$$

For a 2×2 matrix $$\begin{pmatrix} a & b \\ b & a \end{pmatrix}$$ the inverse is $$\frac{1}{a^2 - b^2}\begin{pmatrix} a & -b \\ -b & a \end{pmatrix}$$:


``` r
A <- matrix(c(1 + lambda, r, r, 1 + lambda), 2)
post <- solve(A, b_std)                                # the posterior effects
data.frame(rsid = two$rsid, gwas_effect = round(b_std, 5), ldpred_inf = round(post, 5),
           kept_share = round(post / b_std, 3))
```

```
##        rsid gwas_effect ldpred_inf kept_share
## 1 rs4303813    -0.01773   -0.00190      0.107
## 2 rs5754189    -0.01792   -0.00193      0.108
```

``` r
# What we would get if we ignored LD between them (R = identity)
round(b_std / (1 + lambda), 5)
```

```
## [1] -0.00211 -0.00214
```

Both effects shrink strongly towards zero, because chr22 has many variants and modest heritability. Accounting for LD shrinks them **further**, since the two variants carry the same signal: LDpred splits it between them instead of counting it twice.

# The three versions of LDpred2

| Version | Prior on effects | Settings | Needs validation set? |
|---|---|---|---|
| **LDpred2-inf** | Every variant has a small normal effect | $$h^2$$ | No |
| **LDpred2-grid** | Only a fraction $$p$$ of variants have an effect (the rest are exactly zero) | Grid of $$h^2$$ and $$p$$ | **Yes**: choose the best pair |
| **LDpred2-auto** | Same as grid | Estimates $$h^2$$ and $$p$$ from the data itself | No |

Under the grid and auto prior, each variant's effect is either zero (probability $$1 - p$$) or drawn from a normal distribution (probability $$p$$). This "spike and slab" prior suits traits where only some variants matter.

# Running LDpred2 on chromosome 22 (height)

## Step 1: the LD matrix

LDpred2 needs correlations between each variant and its neighbours, from a reference sample of the same ancestry as the GWAS. We use the 503 Europeans, with a 1 Mb window.


``` r
corr0 <- snp_cor(G, ind.row = eur, ind.col = df$`_NUM_ID_`, size = 1000,
                 infos.pos = map$physical.pos[df$`_NUM_ID_`], ncores = 1)
corr <- as_SFBM(corr0, tempfile(), compact = TRUE)      # stored on disk (a temporary file), fast for LDpred2
dim(corr0)
```

```
## [1] 25541 25541
```

## Step 2: heritability (LDSC), as in Chapter 7


``` r
df_beta <- data.frame(beta = df$beta, beta_se = df$beta_se, n_eff = df$n_eff)
ld <- Matrix::colSums(corr0^2)
ldsc <- snp_ldsc(ld, length(ld), chi2 = (df$beta / df$beta_se)^2, sample_size = df$n_eff, blocks = NULL)
h2_est <- ldsc[["h2"]]
round(ldsc, 4)
```

```
##    int     h2 
## 1.4907 0.0048
```

## Step 3: LDpred2-inf


``` r
beta_inf <- snp_ldpred2_inf(corr, df_beta, h2 = h2_est)
summary(beta_inf)
```

```
##       Min.    1st Qu.     Median       Mean    3rd Qu.       Max. 
## -4.694e-03 -1.130e-04  2.815e-06  1.672e-06  1.248e-04  3.518e-03
```

## Step 4: LDpred2-auto

Auto runs several **chains**: separate runs of the algorithm, each starting from a different guess of $$p$$. Chains that agree give confidence; chains that wander off are discarded.


``` r
set.seed(2026)
multi_auto <- snp_ldpred2_auto(corr, df_beta, h2_init = h2_est,
                               vec_p_init = seq_log(1e-3, 0.5, length.out = 4),
                               burn_in = 300, num_iter = 300, allow_jump_sign = FALSE,
                               shrink_corr = 0.95, use_MLE = FALSE, ncores = 1)
est <- t(sapply(multi_auto, function(x) c(p = x$p_est, h2 = x$h2_est)))
round(est, 4)                                          # one row per chain
```

```
##           p     h2
## [1,] 0.2141 0.0027
## [2,] 0.2213 0.0028
## [3,] 0.2155 0.0027
## [4,] 0.2257 0.0037
```

``` r
# Keep chains that finished and agree with the others (h2 within 50% of the median chain)
ok <- is.finite(est[, "h2"]) & abs(est[, "h2"] / median(est[, "h2"], na.rm = TRUE) - 1) < 0.5
beta_auto <- rowMeans(sapply(multi_auto[ok], function(x) x$beta_est))
sum(ok)
```

```
## [1] 4
```

Three settings make LDpred2-auto more robust, and are recommended by its authors when the LD reference is small or imperfect, as ours is (503 people, one chromosome):

| Setting | What it does |
|---|---|
| `allow_jump_sign = FALSE` | Stops a variant's effect from jumping between positive and negative in one step, which keeps chains stable |
| `shrink_corr = 0.95` | Shrinks the LD correlations slightly, so small errors in the LD reference do less harm |
| `use_MLE = FALSE` | Uses a simpler model for how effect size relates to allele frequency. With the full model, all four chains failed on our data |

Each chain's estimate of $$p$$ (the share of chr22 variants with a non-zero effect) and of chr22 heritability is shown above. The chains agree closely, so all are kept and their weights averaged. The heritability estimate, about 0.0028, is of the same order as the LDSC estimate of 0.0048.

## Comparing the weights


``` r
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), las = 1)
plot(df$beta, beta_inf, pch = 20, cex = 0.4, col = adjustcolor("#2563EB", 0.4),
     xlab = "GWAS beta (marginal)", ylab = "LDpred2-inf weight", main = "LDpred2-inf shrinks every beta")
abline(0, 1, lty = 2); abline(h = 0, col = "grey70")
plot(df$beta, beta_auto, pch = 20, cex = 0.4, col = adjustcolor("#0E7C7B", 0.4),
     xlab = "GWAS beta (marginal)", ylab = "LDpred2-auto weight", main = "LDpred2-auto: most weights near zero")
abline(0, 1, lty = 2); abline(h = 0, col = "grey70")
```

![plot of chunk fig-weights](figures/ch12-fig-weights-1.png)

The dashed line is "weight = GWAS beta". Both versions pull betas far below it; auto pushes most of them almost to zero and keeps larger weights only where the evidence is strong.

## Scores, and how they relate to the published score


``` r
prs_inf  <- big_prodVec(G, beta_inf,  ind.col = df$`_NUM_ID_`)
prs_auto <- big_prodVec(G, beta_auto, ind.col = df$`_NUM_ID_`)

# The published 37-variant score from Chapter 10, for comparison
pub <- fread("../data/height_top3290_cojo.txt.gz")[CHR == 22]
pm <- snp_match(data.frame(chr = 22, pos = pub$POS, a0 = pub$Other_Allele, a1 = pub$Tested_Allele, beta = pub$BETA_COJO), info)
prs_pub <- big_prodVec(G, pm$beta, ind.col = pm$`_NUM_ID_`)

round(cor(cbind(published = prs_pub, ldpred2_inf = prs_inf, ldpred2_auto = prs_auto)[eur, ]), 2)
```

```
##              published ldpred2_inf ldpred2_auto
## published         1.00        0.47         0.46
## ldpred2_inf       0.47        1.00         0.95
## ldpred2_auto      0.46        0.95         1.00
```

The LDpred2 scores agree only partly with the published score. That is expected: they use all 25,541 variants and different weights, while the published score uses 33. **Which one predicts height best can only be judged with measured height**, which 1000 Genomes lacks. Part C does this properly with asthma.

# Running LDpred2 on the asthma study, with validation


``` r
source("../scripts/asthma_setup.R")
# LD among the 51 SNPs, from the base set
R <- cor(Xb)
corr_a <- as_SFBM(as(Matrix::Matrix(R, sparse = TRUE), "dgCMatrix"), tempfile())
df_beta_a <- data.frame(beta = gwas$beta, beta_se = gwas$se, n_eff = n_eff)
```

## LDpred2-grid: try many settings, pick the best in validation


``` r
grid <- expand.grid(p = c(0.01, 0.03, 0.1, 0.3, 1), h2 = c(0.01, 0.05, 0.1, 0.2), sparse = FALSE)
beta_grid <- snp_ldpred2_grid(corr_a, df_beta_a, grid, ncores = 1)
grid$AUC <- apply(beta_grid, 2, function(b) if (all(is.finite(b))) evaluate(Xv %*% b, val)["AUC"] else NA)
grid[order(-grid$AUC), ][1:5, ]
```

```
##      p   h2 sparse       AUC
## 15 1.0 0.10  FALSE 0.5138520
## 10 1.0 0.05  FALSE 0.5090323
## 14 0.3 0.10  FALSE 0.5058824
## 5  1.0 0.01  FALSE 0.5028463
## 4  0.3 0.01  FALSE 0.5020114
```

``` r
best <- which.max(grid$AUC)
```

## LDpred2-inf and LDpred2-auto (no validation needed)


``` r
beta_inf_a <- snp_ldpred2_inf(corr_a, df_beta_a, h2 = 0.05)
set.seed(2026)
auto_a <- snp_ldpred2_auto(corr_a, df_beta_a, h2_init = 0.05, vec_p_init = seq_log(0.01, 0.5, length.out = 4),
                           burn_in = 500, num_iter = 500, allow_jump_sign = FALSE, shrink_corr = 0.95,
                           use_MLE = FALSE, ncores = 1)
beta_auto_a <- rowMeans(sapply(auto_a, function(x) x$beta_est))
round(t(sapply(auto_a, function(x) c(p = x$p_est, h2 = x$h2_est))), 3)
```

```
##          p    h2
## [1,] 0.247 0.001
## [2,] 0.226 0.001
## [3,] 0.254 0.001
## [4,] 0.243 0.001
```

## One look at the test set


``` r
out <- rbind(`LDpred2-inf`  = evaluate(Xt %*% beta_inf_a, test),
             `LDpred2-grid` = evaluate(Xt %*% beta_grid[, best], test),
             `LDpred2-auto` = evaluate(Xt %*% beta_auto_a, test))
round(out, 3)
```

```
##                AUC OR_per_SD     p
## LDpred2-inf  0.526     1.177 0.246
## LDpred2-grid 0.516     1.146 0.331
## LDpred2-auto 0.546     1.269 0.090
```

``` r
save_scores("LDpred2_inf",  as.vector(Xv %*% beta_inf_a),       as.vector(Xt %*% beta_inf_a))
save_scores("LDpred2_grid", as.vector(Xv %*% beta_grid[, best]), as.vector(Xt %*% beta_grid[, best]))
save_scores("LDpred2_auto", as.vector(Xv %*% beta_auto_a),      as.vector(Xt %*% beta_auto_a))
```

As with C+T, the asthma scores are weak because the base sample is small and has only 51 SNPs. LDpred2-auto also struggles to estimate $$p$$ and $$h^2$$ from so few variants; it was designed for genome-wide data with hundreds of thousands of variants.

# Running LDpred2 genome-wide

In real work you use all chromosomes and a precomputed LD reference (the LDpred2 authors provide one for European ancestry, based on about 1 million HapMap3 variants):


``` r
# 1. Read the provided LD reference (one matrix per chromosome) and its variant map
map_ldref <- readRDS("ldref_hm3_plus/map.rds")
# 2. Match your GWAS to it with snp_match(), as in Chapter 9
# 3. Build one big SFBM from the 22 per-chromosome matrices (see the bigsnpr LDpred2 tutorial)
# 4. snp_ldsc() for h2, then snp_ldpred2_auto() with ~30 chains (ncores = number of CPUs)
```

# Strengths and weaknesses

| Strengths | Weaknesses |
|---|---|
| Uses all variants; handles LD properly | Needs an LD reference that matches the GWAS ancestry |
| Shrinks noisy betas sensibly | More computing than C+T |
| LDpred2-auto needs no validation set | Can fail when the GWAS summary statistics have problems (Chapter 7 checks matter) |

# References

1. Vilhjálmsson BJ, Yang J, Finucane HK, et al. Modeling linkage disequilibrium increases accuracy of polygenic risk scores. *Am J Hum Genet.* 2015;97(4):576-592.
2. Privé F, Arbel J, Vilhjálmsson BJ. LDpred2: better, faster, stronger. *Bioinformatics.* 2020;36(22-23):5424-5431.
3. Privé F, Albiñana C, Arbel J, Pasaniuc B, Vilhjálmsson BJ. Inferring disease architecture and predictive ability with LDpred2-auto. *Am J Hum Genet.* 2023;110(12):2042-2055.
