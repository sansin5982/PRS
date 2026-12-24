---
title: "Chapter 15: Portability Across Ancestries, Multi-Ancestry Methods, and Comparing All Methods"
nav_order: 16
---

# Chapter 15: Portability Across Ancestries, Multi-Ancestry Methods, and Comparing All Methods

# Why this chapter matters

Almost 80% of people in GWAS so far have been of European ancestry, while most of the world's people are not. A PRS built from European data is used in India, Africa and East Asia every day. **Does it work as well there?** This chapter measures, with real 1000 Genomes data, why it does not; shows the methods designed to fix it; and finally compares every method from Part III on the asthma study.

# Part A: why a European score does not transfer

There are four reasons. We can see the first three directly in our data.

| Reason | Plain meaning |
|---|---|
| 1. Allele frequencies differ | The same "increasing" allele is common in one population and rare in another |
| 2. LD differs | The variant in the score may be a good stand-in for the true causal variant in Europeans, but a poor one elsewhere |
| 3. Some variants do not vary | A variant fixed in a population adds nothing to anyone's score there |
| 4. Effects may differ | Diet, environment and other genes can change how much a variant matters |

Think of a road map of London used to drive in Mumbai. Some roads exist in both cities; many do not, and the ones that do may lead to different places. The map is not wrong; it was drawn for somewhere else.


``` r
library(bigsnpr); library(data.table)
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds"); G <- obj$genotypes; map <- obj$map
pan <- fread("../data/g1000_population_panel.txt")
pop <- pan[match(obj$fam$sample.ID, pan$sample), ]
groups <- split(seq_len(nrow(G)), pop$super_pop)
info <- setNames(map[, c("chromosome", "physical.pos", "allele1", "allele2")], c("chr", "pos", "a1", "a0"))

# The published chr22 height score (Chapter 10)
pub <- fread("../data/height_top3290_cojo.txt.gz")[CHR == 22]
sc <- snp_match(data.frame(chr = 22, pos = pub$POS, rsid = pub$SNP, a0 = pub$Other_Allele,
                           a1 = pub$Tested_Allele, beta = pub$BETA_COJO), info)
```

## Reason 1: allele frequencies differ


``` r
af <- sapply(groups, function(r) big_colstats(G, ind.row = r, ind.col = sc$`_NUM_ID_`)$sum / (2 * length(r)))
# Average absolute frequency difference from Europeans, over the score's variants
round(colMeans(abs(af - af[, "EUR"])), 3)
```

```
##   AFR   AMR   EAS   EUR   SAS 
## 0.142 0.064 0.134 0.000 0.085
```


``` r
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), las = 1)
for (g in c("SAS", "AFR")) {
  plot(af[, "EUR"], af[, g], pch = 19, col = "#0E7C7B", xlim = c(0, 1), ylim = c(0, 1),
       xlab = "Allele frequency in Europeans", ylab = paste("Allele frequency in", g),
       main = paste("Published height variants: EUR vs", g))
  abline(0, 1, lty = 2)
}
```

![plot of chunk fig-af](figures/ch15-fig-af-1.png)

Points on the dashed line would mean "same frequency". South Asian frequencies stay fairly close to European ones; African frequencies scatter much more.

## Reason 2: LD differs

A score variant is often not the causal variant itself, but a neighbour in LD with it. How fast LD fades with distance depends on population history: African populations, the oldest, have the shortest LD blocks.


``` r
# r-squared between pairs of nearby variants, for 1,500 consecutive chr22 variants
cols <- 12000:13499
pos <- map$physical.pos[cols]
pairs <- which(outer(pos, pos, "-") > 0 & outer(pos, pos, "-") < 100000, arr.ind = TRUE)
dist_kb <- (pos[pairs[, 1]] - pos[pairs[, 2]]) / 1000
bins <- cut(dist_kb, seq(0, 100, 10))
decay <- sapply(names(groups), function(g) {
  R2 <- cor(G[groups[[g]], cols])^2
  tapply(R2[pairs], bins, mean, na.rm = TRUE)
})
round(decay, 3)
```

```
##            AFR   AMR   EAS   EUR   SAS
## (0,10]   0.201 0.293 0.356 0.301 0.301
## (10,20]  0.093 0.172 0.209 0.177 0.167
## (20,30]  0.050 0.114 0.130 0.122 0.106
## (30,40]  0.030 0.076 0.082 0.085 0.069
## (40,50]  0.022 0.056 0.055 0.063 0.046
## (50,60]  0.020 0.048 0.048 0.055 0.038
## (60,70]  0.016 0.040 0.041 0.043 0.030
## (70,80]  0.015 0.035 0.035 0.034 0.026
## (80,90]  0.012 0.029 0.028 0.028 0.021
## (90,100] 0.011 0.026 0.022 0.026 0.017
```


``` r
cl <- c(AFR = "#D97706", AMR = "#9333EA", EAS = "#2563EB", EUR = "#0E7C7B", SAS = "#B91C1C")
par(mar = c(5, 5, 3, 1), las = 1)
matplot(seq(5, 95, 10), decay, type = "b", pch = 19, lty = 1, lwd = 2, col = cl[colnames(decay)],
        xlab = "Distance between two variants (kb)", ylab = "Average r-squared",
        main = "LD fades fastest in African populations (chr22)")
legend("topright", colnames(decay), col = cl[colnames(decay)], lwd = 2, pch = 19, bty = "n")
```

![plot of chunk fig-decay](figures/ch15-fig-decay-1.png)

The real example from Chapter 2 says the same in one line: the two tower variants rs4303813 and rs5754189 have $$r^2 \approx 0.84$$ in Europeans but only about 0.17 in Africans. A score that relies on one as a stand-in for the other works in Europeans and fails in Africans.

## Reason 3: variants that do not vary


``` r
af_all <- sapply(groups, function(r) big_colstats(G, ind.row = r)$sum / (2 * length(r)))
colSums(af_all == 0 | af_all == 1)        # chr22 variants (of 29,745) with no variation, per population
```

```
##  AFR  AMR  EAS  EUR  SAS 
##   94    4 1793    0   64
```

## What the score looks like in each population


``` r
prs <- big_prodVec(G, sc$beta, ind.col = sc$`_NUM_ID_`)
summ <- t(sapply(groups, function(r) c(mean = mean(prs[r]), sd = sd(prs[r]))))
round(summ, 4)
```

```
##       mean     sd
## AFR 0.1520 0.0962
## AMR 0.1686 0.0647
## EAS 0.1634 0.0690
## EUR 0.1582 0.0586
## SAS 0.1787 0.0850
```

Both the average and the spread differ between populations. If we standardise everyone against Europeans (as Chapters 4 and 10 did), these differences look like "genetic height differences". **They are not.** Martin et al. (2017) showed, with these same 1000 Genomes populations, that average PRS differences between continents mostly reflect allele frequency drift and the European discovery sample, and often point in the wrong direction compared with real measured differences.

## A fairer way: standardise within ancestry

Two common fixes:

1. **Ancestry-specific reference:** standardise each person against people of the same ancestry.
2. **Principal-component adjustment:** in a diverse reference sample, regress the score on the genetic principal components (Chapter 8) and keep the residual. Each person is then compared with people of similar genetic background, even in mixed populations.


``` r
# 1. Within-ancestry z-scores
z_within <- ave(prs, pop$super_pop, FUN = function(x) (x - mean(x)) / sd(x))

# 2. PC adjustment: PCs from Chapter 8, then remove what ancestry predicts of the score
svd <- snp_autoSVD(G, infos.chr = map$chromosome, infos.pos = map$physical.pos, k = 6, thr.r2 = 0.2,
                   ncores = 1, verbose = FALSE)
pcs <- predict(svd)
fit_mean <- lm(prs ~ pcs)                                # the average score expected from ancestry
fit_sd   <- lm(abs(residuals(fit_mean)) ~ pcs)           # how spread out scores are at that ancestry
z_pc <- residuals(fit_mean) / (fitted(fit_sd) * sqrt(pi / 2))

round(rbind(raw_vs_EUR = tapply((prs - mean(prs[groups$EUR])) / sd(prs[groups$EUR]), pop$super_pop, mean),
            within_ancestry = tapply(z_within, pop$super_pop, mean),
            PC_adjusted = tapply(z_pc, pop$super_pop, mean)), 2)
```

```
##                   AFR  AMR  EAS   EUR  SAS
## raw_vs_EUR      -0.11 0.18 0.09  0.00 0.35
## within_ancestry  0.00 0.00 0.00  0.00 0.00
## PC_adjusted      0.01 0.03 0.00 -0.03 0.00
```

After either adjustment, every population is centred near zero. A person's position then means "compared with people of similar ancestry", which is the only comparison the score can support.

## Closer look: South Asian populations


``` r
sas <- groups$SAS
data.frame(population = c("BEB Bengali", "GIH Gujarati", "ITU Telugu", "PJL Punjabi", "STU Sri Lankan Tamil"),
           n = as.vector(table(pop$pop[sas])),
           mean_raw_z_vs_EUR = round(tapply((prs[sas] - mean(prs[groups$EUR])) / sd(prs[groups$EUR]), pop$pop[sas], mean), 2),
           mean_PC_adjusted = round(tapply(z_pc[sas], pop$pop[sas], mean), 2))
```

```
##               population   n mean_raw_z_vs_EUR mean_PC_adjusted
## BEB          BEB Bengali  86              0.15            -0.15
## GIH         GIH Gujarati 103              0.58             0.19
## ITU           ITU Telugu 102              0.24            -0.10
## PJL          PJL Punjabi  96              0.18            -0.10
## STU STU Sri Lankan Tamil 102              0.55             0.15
```


``` r
f <- factor(pop$pop[sas])
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), las = 1)
boxplot((prs[sas] - mean(prs[groups$EUR])) / sd(prs[groups$EUR]) ~ f, col = "#FCA5A5", ylim = c(-3.5, 3.5),
        xlab = "", ylab = "z-score", main = "Against a European reference")
abline(h = 0, lty = 2)
boxplot(z_pc[sas] ~ f, col = "#86EFAC", ylim = c(-3.5, 3.5), xlab = "", ylab = "z-score",
        main = "After PC adjustment")
abline(h = 0, lty = 2)
```

![plot of chunk fig-sas](figures/ch15-fig-sas-1.png)

Against a European reference, South Asian groups appear shifted, by different amounts in different groups. After PC adjustment they are centred. For South Asian users of a European-derived PRS, this matters a lot: **a "top 10%" result calculated against Europeans is not a "top 10%" result among South Asians.**

## How much accuracy is lost?

We cannot measure height accuracy in 1000 Genomes (no height data), but large studies have. Martin et al. (2019), using UK Biobank, found that prediction accuracy of European-derived scores was, on average, about **2-fold lower in East Asian** and about **4.5-fold lower in African** ancestry individuals compared with Europeans. Accuracy also falls steadily with genetic distance from the GWAS population (Privé et al. 2022).

# Part B: multi-ancestry methods

All of these need **GWAS from more than one ancestry**, which is why we cannot run them on our data: we have only a European height GWAS. Here is what each does and how it is run.

| Method | Idea | Inputs |
|---|---|---|
| **Ancestry-matched LD** | Run LDpred2 / PRS-CS with an LD reference from the target ancestry | One GWAS + target-ancestry LD |
| **Weighted combination** | Build one score per ancestry's GWAS, then combine them with weights chosen in the target population | GWAS per ancestry + validation data |
| **PRS-CSx** | PRS-CS for several GWAS at once; variants share a continuous-shrinkage prior across ancestries, so a signal seen in two ancestries is trusted more | GWAS + LD reference per ancestry |
| **PROSPER** | Penalised regression (like lassosum) across ancestries, with a penalty that encourages similar effects; then combines scores | GWAS per ancestry + tuning data |
| **CT-SLEB** | Two-dimensional C+T across ancestries, then empirical Bayes and a "super learner" to combine | GWAS per ancestry + tuning data |
| **BridgePRS** | Uses the European score as a prior, then updates it with a smaller target-ancestry GWAS | Large EUR GWAS + small target GWAS |

## Worked by hand: combining two ancestry-specific scores

Suppose a South Asian validation set has, for each person, a score from a European GWAS ($$S_{\text{EUR}}$$) and one from a South Asian GWAS ($$S_{\text{SAS}}$$), both standardised. A linear regression of the trait on both gives the weights:

$$
\text{trait}_i = w_0 + w_1 S_{\text{EUR},i} + w_2 S_{\text{SAS},i} + \varepsilon_i
\qquad\Rightarrow\qquad
S_{\text{combined},i} = w_1 S_{\text{EUR},i} + w_2 S_{\text{SAS},i}
$$

If, say, the regression gave $$w_1 = 0.20$$ and $$w_2 = 0.35$$, a person with $$S_{\text{EUR}} = 1.0$$ and $$S_{\text{SAS}} = 0.5$$ would get $$0.20 \times 1.0 + 0.35 \times 0.5 = 0.375$$. The weights tell you how much each GWAS helps in this population. (These weights are illustrative; real ones come from your validation data.)

## Running PRS-CSx


``` r
# git clone https://github.com/getian107/PRScsx.git ; download LD references for each ancestry (e.g. ldblk_1kg_eur, ldblk_1kg_sas)
system(paste("python PRScsx/PRScsx.py --ref_dir=ld_refs --bim_prefix=target",
             "--sst_file=height_EUR.txt,height_SAS.txt --n_gwas=700000,50000 --pop=EUR,SAS",
             "--chrom=22 --phi=1e-2 --meta=TRUE --out_dir=prscsx_out --out_name=height"))
# Output: one set of weights per ancestry (+ a meta-analysed set). Score each with PLINK,
# then combine them with weights chosen in a target-ancestry validation set (as in the hand example).
```

# Part C: comparing every method on the asthma study

Chapters 11–14 each saved their chosen asthma score for the validation and test people. Now we compare them side by side.


``` r
source("../scripts/asthma_setup.R")
sc_all <- read.csv("../data/asthma_scores.csv")
methods <- setdiff(names(sc_all), c("id", "role"))
vs <- sc_all[sc_all$role == "validation", ]; ts <- sc_all[sc_all$role == "test", ]
stopifnot(all(vs$id == val$id), all(ts$id == test$id))

cmp <- t(sapply(methods, function(m) {
  ci <- pROC::ci.auc(test$asthma, ts[[m]], direction = "<", quiet = TRUE)
  c(validation_AUC = as.numeric(pROC::auc(val$asthma, vs[[m]], direction = "<", quiet = TRUE)),
    test_AUC = ci[2], test_AUC_lower = ci[1], test_AUC_upper = ci[3],
    test_OR_per_SD = evaluate(ts[[m]], test)[["OR_per_SD"]])
}))
round(cmp[order(-cmp[, "validation_AUC"]), ], 3)
```

```
##              validation_AUC test_AUC test_AUC_lower test_AUC_upper
## lassosum2             0.527    0.524          0.454          0.594
## PRScs_auto            0.519    0.564          0.497          0.632
## CT                    0.517    0.551          0.481          0.622
## LDpred2_grid          0.514    0.516          0.447          0.586
## PRScs_phi             0.513    0.535          0.465          0.604
## LDpred2_inf           0.511    0.526          0.455          0.596
## LDpred2_auto          0.501    0.546          0.476          0.616
##              test_OR_per_SD
## lassosum2             1.161
## PRScs_auto            1.345
## CT                    1.286
## LDpred2_grid          1.146
## PRScs_phi             1.174
## LDpred2_inf           1.177
## LDpred2_auto          1.269
```


``` r
o <- order(cmp[, "test_AUC"])
par(mar = c(5, 9, 3, 1), las = 1)
plot(cmp[o, "test_AUC"], seq_along(o), xlim = c(0.4, 0.7), pch = 15, cex = 1.6, col = "#0E7C7B", yaxt = "n",
     ylab = "", xlab = "AUC in the test set (95% CI)", main = "All methods on the asthma test set")
segments(cmp[o, "test_AUC_lower"], seq_along(o), cmp[o, "test_AUC_upper"], seq_along(o), lwd = 3, col = "#0E7C7B")
axis(2, at = seq_along(o), labels = methods[o]); abline(v = 0.5, lty = 2)
```

![plot of chunk fig-compare](figures/ch15-fig-compare-1.png)

Every confidence interval includes or nearly includes 0.5. With 789 base people and 51 SNPs, **no method can create signal that the GWAS does not contain** (Chapter 6 predicted an $$R^2$$ near zero). On genome-wide data with large GWAS, published comparisons usually find LDpred2, lassosum2 and PRS-CS ahead of C+T, and all of them far ahead of chance.

## Choosing the final score, honestly

The final score is chosen by **validation** performance only, never by test performance. Part IV uses it.


``` r
final <- names(which.max(cmp[, "validation_AUC"]))
final
```

```
## [1] "lassosum2"
```

``` r
save_scores("final", vs[[final]], ts[[final]])
```

# A summary of the methods

| Method | Uses all variants? | Handles LD by | Needs validation set? | Main settings |
|---|---|---|---|---|
| Published score (Ch 10) | Only listed ones | The original authors | No | None |
| C+T (Ch 11) | No (one per clump) | Clumping | Yes | $$r^2$$, window, $$P_T$$ |
| LDpred2-inf (Ch 12) | Yes | LD matrix | No | $$h^2$$ |
| LDpred2-grid (Ch 12) | Yes | LD matrix | Yes | $$h^2$$, $$p$$ |
| LDpred2-auto (Ch 12) | Yes | LD matrix | No | Learned |
| lassosum2 (Ch 13) | Yes (many set to 0) | LD matrix | Yes | $$\lambda$$, $$\delta$$ |
| PRS-CS (Ch 14) | Yes | LD blocks | Optional ($$\phi$$) | $$\phi$$ or auto |
| PRS-CSx, PROSPER, CT-SLEB (Ch 15) | Yes | Per-ancestry LD | Usually | Several |

# References

1. Martin AR, Gignoux CR, Walters RK, et al. Human demographic history impacts genetic risk prediction across diverse populations. *Am J Hum Genet.* 2017;100(4):635-649.
2. Martin AR, Kanai M, Kamatani Y, et al. Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet.* 2019;51(4):584-591.
3. Privé F, Aschard H, Carmi S, et al. Portability of 245 polygenic scores when derived from the UK Biobank and applied to 9 ancestry groups from the same cohort. *Am J Hum Genet.* 2022;109(1):12-23.
4. Ruan Y, Lin YF, Feng YCA, et al. Improving polygenic prediction in ancestrally diverse populations. *Nat Genet.* 2022;54(5):573-580.
5. Zhang J, Zhan J, Jin J, et al. An ensemble penalized regression method for multi-ancestry polygenic risk prediction. *Nat Commun.* 2024;15(1):3238.
6. Zhang H, Zhan J, Jin J, et al. A new method for multiancestry polygenic prediction improves performance across diverse populations. *Nat Genet.* 2023;55(10):1757-1768.
7. Hoggart CJ, Choi SW, García-González J, et al. BridgePRS leverages shared genetic effects across ancestries to increase polygenic risk score portability. *Nat Genet.* 2024;56(1):180-186.
8. Popejoy AB, Fullerton SM. Genomics is failing on diversity. *Nature.* 2016;538(7624):161-164.
