---
title: "Chapter 14: Method 5: PRS-CS (Continuous Shrinkage)"
nav_order: 15
---

# Chapter 14: Method 5: PRS-CS (Continuous Shrinkage)

# Why this method exists

LDpred2-grid and -auto (Chapter 12) assume each variant is either exactly zero or drawn from one normal distribution ("spike and slab"). Real genetic effects are messier: a few variants have sizeable effects, many have tiny ones, and in between there is a smooth range. Forcing every variant into "zero or normal" can either over-shrink the big effects or under-shrink the small ones.

**PRS-CS** (Ge et al. 2019) uses a **continuous shrinkage** prior instead. Each variant gets its own amount of shrinkage, learned from the data: strong signals are left almost untouched, weak ones are squeezed hard towards zero, and everything in between is handled smoothly.

Think of airport security. A spike-and-slab rule says "every bag is either cleared at once or fully searched". Continuous shrinkage is a scanner that looks harder at suspicious bags and barely glances at clean ones, with every level in between.

# The idea: a global-local prior

PRS-CS writes each standardised effect as:

$$
\beta_j \sim \mathcal N\!\left(0,\; \frac{\sigma^2}{N}\,\psi_j\right)
$$

- $$\psi_j$$ is a **local** shrinkage factor, one per variant. Small $$\psi_j$$ squeezes $$\beta_j$$ to zero; large $$\psi_j$$ lets it be big.
- The $$\psi_j$$ come from a "gamma–gamma" distribution with parameters $$a = 1$$ and $$b = 0.5$$, controlled by one **global** parameter $$\phi$$ that sets the overall amount of signal.
- $$\phi$$ can be fixed by the user (and then chosen in a validation set) or learned from the data ("PRS-CS-auto").

So the method learns, for every variant, how much to trust its GWAS effect, while also accounting for LD in blocks of the genome.

# How the algorithm works: a Gibbs sampler

PRS-CS cannot write down its answer in one formula. Instead it runs a **Gibbs sampler**: start with a guess, then update each unknown in turn given the current values of the others, many times. After a "burn-in" period, the average of the updates is the answer.

Think of several people adjusting a shared thermostat in turns, each nudging it towards what they prefer given the current setting. After many rounds, it settles around a value everyone can live with.

Each round updates, in order:

| Unknown | Updated from | Meaning |
|---|---|---|
| $$\boldsymbol\beta$$ (effects, per LD block) | Normal distribution with mean $$(\mathbf R + \boldsymbol\Psi^{-1})^{-1}\hat{\boldsymbol\beta}$$ | Effects shrunk according to LD and each $$\psi_j$$ |
| $$\sigma^2$$ | Inverse-gamma | Residual noise |
| $$\delta_j$$ | Gamma | Helper value for each $$\psi_j$$ |
| $$\psi_j$$ | Generalised inverse Gaussian (GIG) | How much to shrink variant $$j$$ |
| $$\phi$$ (auto only) | Gamma | Global amount of signal |

Compare the first row with LDpred-inf (Chapter 12): there the shrinkage was the same number $$M/(Nh^2)$$ for every variant; here it is $$1/\psi_j$$, different for each.

# A transparent R version of the PRS-CS sampler

The official PRS-CS is a Python program that needs a 4.5 GB LD reference for genome-wide use (commands at the end of this chapter). So that we can see every step on real data, here is the same sampler written in R, following the published algorithm and the official code's update order. It handles one LD block; the official program loops over about 1,700 blocks.


``` r
library(GIGrvg)   # for draws from the generalised inverse Gaussian distribution

prscs_block <- function(beta_mrg, R, n, a = 1, b = 0.5, phi = NULL,
                        n_iter = 1000, n_burnin = 500, thin = 5, seed = 2026) {
  # beta_mrg : standardised marginal GWAS effects of the variants in this LD block
  # R        : LD (correlation) matrix of these variants, from a reference panel
  # n        : GWAS sample size
  # phi      : global shrinkage; NULL means "learn it from the data" (PRS-CS-auto)
  set.seed(seed)
  p <- length(beta_mrg)
  beta <- rep(0, p); psi <- rep(1, p); sigma <- 1
  auto <- is.null(phi); if (auto) phi <- 1
  beta_sum <- rep(0, p); phi_trace <- c(); n_kept <- 0

  for (it in 1:n_iter) {
    # 1. effects: draw from N(mean, covariance) with precision (R + diag(1/psi)) * n / sigma
    P <- R + diag(1 / psi, p)
    L <- chol(P)                                          # upper-triangular: P = t(L) %*% L
    mean_beta <- backsolve(L, forwardsolve(t(L), beta_mrg))
    beta <- mean_beta + backsolve(L, rnorm(p)) * sqrt(sigma / n)

    # 2. residual variance sigma^2
    quad <- as.numeric(t(beta) %*% P %*% beta)
    err  <- max(n / 2 * (1 - 2 * sum(beta * beta_mrg) + quad), n / 2 * sum(beta^2 / psi))
    sigma <- 1 / rgamma(1, shape = (n + p) / 2, rate = err)

    # 3. helper values delta_j
    delta <- rgamma(p, shape = a + b, rate = psi + phi)

    # 4. local shrinkage psi_j (generalised inverse Gaussian), capped at 1 as in the official code
    psi <- sapply(1:p, function(j) rgig(1, lambda = a - 0.5, chi = n * beta[j]^2 / sigma, psi = 2 * delta[j]))
    psi <- pmin(psi, 1)

    # 5. global shrinkage phi (auto version only)
    if (auto) {
      w   <- rgamma(1, shape = 1, rate = phi + 1)
      phi <- rgamma(1, shape = p * b + 0.5, rate = sum(delta) + w)
    }

    # keep every 'thin'-th draw after burn-in
    if (it > n_burnin && (it - n_burnin) %% thin == 0) {
      beta_sum <- beta_sum + beta; n_kept <- n_kept + 1; phi_trace <- c(phi_trace, phi)
    }
  }
  list(beta = beta_sum / n_kept, phi = mean(phi_trace), phi_trace = phi_trace)
}
```

# Worked example: three real linked variants

To see continuous shrinkage at work, take three chr22 height variants in the tower near 33.05 Mb plus two weak ones nearby.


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
# A 1 Mb block around the tower
blk <- df[df$pos > 32.6e6 & df$pos < 33.6e6, ]
b_std <- (blk$beta / blk$beta_se) / sqrt(blk$n_eff)     # standardised marginal effects
R_blk <- cor(G[eur, blk$`_NUM_ID_`])
n_gwas <- round(mean(blk$n_eff))
c(variants_in_block = nrow(blk), gwas_n = n_gwas)
```

```
## variants_in_block            gwas_n 
##              1133            693809
```

``` r
fit <- prscs_block(b_std, R_blk, n = n_gwas, phi = NULL, n_iter = 1000, n_burnin = 500)
round(fit$phi, 6)                                       # learned global shrinkage
```

```
## [1] 0.00039
```

``` r
show <- order(blk$p)[c(1:3, round(nrow(blk) / 2), nrow(blk))]  # 3 strongest, one middling, the weakest
data.frame(rsid = blk$rsid[show], p = signif(blk$p[show], 2), gwas_effect = round(b_std[show], 5),
           prscs = round(fit$beta[show], 5), kept_share = round(ifelse(abs(b_std[show]) > 1e-6, fit$beta[show] / b_std[show], NA), 3))  # NA: GWAS effect is 0, so a share is undefined
```

```
##        rsid       p gwas_effect    prscs kept_share
## 1 rs4303813 3.0e-49    -0.01773 -0.00275      0.155
## 2 rs5754189 1.1e-48    -0.01792 -0.00084      0.047
## 3  rs717168 2.1e-48    -0.01785 -0.00320      0.179
## 4 rs2076043 1.7e-01    -0.00163 -0.00002      0.010
## 5 rs9619326 1.0e+00     0.00000  0.00001         NA
```


``` r
par(mar = c(5, 5, 3, 1), las = 1)
plot(b_std, fit$beta, pch = 19, col = adjustcolor("#0E7C7B", 0.6), cex = 0.9,
     xlab = "GWAS effect (standardised, marginal)", ylab = "PRS-CS effect",
     main = "PRS-CS on a real 1 Mb block of chr22 (height)")
abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey80")
```

![plot of chunk fig-shrink](figures/ch14-fig-shrink-1.png)

Most variants are squeezed to nearly zero. Within the tower, PRS-CS concentrates the signal on a few variants instead of spreading it over all the linked echoes, and their effects shrink much less than the weak variants'. That is continuous shrinkage: **each variant gets its own amount of shrinkage.**

# PRS-CS on the asthma study, with validation

The asthma data has only 51 SNPs, which we treat as one block with LD from the base set. We run PRS-CS-auto, and also a small grid of fixed $$\phi$$ values chosen in the validation set (as the PRS-CS authors suggest when validation data exist).


``` r
source("../scripts/asthma_setup.R")
sd_b <- apply(Xb, 2, sd)
# Standardised marginal effects for a case-control GWAS: sign(beta) x |z| / sqrt(n)
b_a <- sign(gwas$beta) * abs(qnorm(gwas$p / 2)) / sqrt(n_eff)
R_a <- cor(Xb)

fits <- c(list(auto = prscs_block(b_a, R_a, n = n_eff, phi = NULL)),
          lapply(c(1e-4, 1e-3, 1e-2, 1e-1, 1), function(ph) prscs_block(b_a, R_a, n = n_eff, phi = ph)))
names(fits) <- c("auto", paste0("phi=", c(1e-4, 1e-3, 1e-2, 1e-1, 1)))

# Weights on the standardised scale -> per-allele weights: divide by each SNP's SD
w <- sapply(fits, function(f) f$beta / sd_b)
round(sapply(fits, function(f) f$phi), 5)               # phi used or learned
```

```
##      auto phi=1e-04 phi=0.001  phi=0.01   phi=0.1     phi=1 
##   0.00397   0.00010   0.00100   0.01000   0.10000   1.00000
```

``` r
val_auc <- apply(w, 2, function(b) evaluate(Xv %*% b, val)["AUC"])
round(val_auc, 3)
```

```
##      auto phi=1e-04 phi=0.001  phi=0.01   phi=0.1     phi=1 
##     0.519     0.510     0.498     0.486     0.513     0.504
```


``` r
best_phi <- names(which.max(val_auc[-1])) ; best_phi
```

```
## [1] "phi=0.1"
```

``` r
out <- rbind(`PRS-CS-auto` = evaluate(Xt %*% w[, "auto"], test),
             `PRS-CS (best phi)` = evaluate(Xt %*% w[, best_phi], test))
round(out, 3)
```

```
##                     AUC OR_per_SD     p
## PRS-CS-auto       0.564     1.345 0.037
## PRS-CS (best phi) 0.535     1.174 0.251
```

``` r
save_scores("PRScs_auto", as.vector(Xv %*% w[, "auto"]), as.vector(Xt %*% w[, "auto"]))
save_scores("PRScs_phi",  as.vector(Xv %*% w[, best_phi]), as.vector(Xt %*% w[, best_phi]))
```

# Running the official PRS-CS genome-wide


``` r
# 1. Get the program: git clone https://github.com/getian107/PRScs.git  (Python 3, scipy, h5py)
# 2. Download an LD reference from the PRS-CS GitHub page, e.g. ldblk_1kg_eur (1000 Genomes Europeans)
#    or ldblk_ukbb_eur (UK Biobank Europeans); unpack it.
# 3. Summary statistics file: columns SNP A1 A2 BETA P (or OR instead of BETA)
# 4. Run (one chromosome at a time is convenient; PRS-CS-auto when phi is not given):
system(paste("python PRScs/PRScs.py --ref_dir=ldblk_1kg_eur --bim_prefix=target",
             "--sst_file=height_sumstats.txt --n_gwas=700000 --chrom=22 --out_dir=prscs_out/height"))
# 5. The output file has SNP, A1 and the posterior effect for each variant: score it with PLINK (Chapter 10)
system("plink2 --bfile target --score prscs_out/height_pst_eff_a1_b0.5_phiauto_chr22.txt 2 4 6 --out height_prscs")
```

# Strengths and weaknesses

| Strengths | Weaknesses |
|---|---|
| Each variant gets its own shrinkage; handles big and tiny effects well | Slower than C+T and lassosum2 |
| PRS-CS-auto needs no validation set | Needs a matching LD reference (large download) |
| Very good accuracy in many published comparisons | Results vary slightly between runs (random sampler): fix the seed |

# References

1. Ge T, Chen CY, Ni Y, Feng YCA, Smoller JW. Polygenic prediction via Bayesian regression and continuous shrinkage priors. *Nat Commun.* 2019;10(1):1776.
2. Carvalho CM, Polson NG, Scott JG. The horseshoe estimator for sparse signals. *Biometrika.* 2010;97(2):465-480.
3. Armagan A, Clyde M, Dunson DB. Generalized beta mixtures of Gaussians. *Adv Neural Inf Process Syst.* 2011;24:523-531.
