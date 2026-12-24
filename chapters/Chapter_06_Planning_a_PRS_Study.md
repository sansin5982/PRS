---
title: "Chapter 6: Planning a PRS Study"
nav_order: 7
---

# Chapter 6: Planning a PRS Study

# Why this chapter matters

Most PRS mistakes happen before any code is written: the wrong data in the wrong role, the same people used twice, or a study far too small to work. A builder checks the plan before pouring concrete. This chapter is that check.

# The four roles data can play

| Role | What it is used for | In this book |
|---|---|---|
| **Base data** | The GWAS that gives each variant its weight | Height: GIANT + UK Biobank (about 700,000 people). Asthma: the "base" half of the asthma study |
| **Target data** | The people whose scores we calculate | Height: 1000 Genomes (2,504 people). Asthma: validation and test parts |
| **Validation set** | Used to choose settings (for example, a p-value threshold) | Asthma: 395 people |
| **Test set** | Used **once**, at the end, to judge the final score honestly | Asthma: 394 people |

Think of an exam. The base data is the textbook the student learns from. The validation set is the practice tests used to decide how to study. The test set is the final exam, which the student has never seen. If the practice tests are reused as the final exam, the grade looks better than the student really is.

# Rule 1: never let the same people play two roles

If a person is in the base GWAS **and** in the target sample, their own trait value helped make the weights. Their score then "predicts" their trait partly because it was built from it. This is called **sample overlap**, and it inflates accuracy, sometimes hugely.

| Check | How |
|---|---|
| Same study in both? | Read the GWAS paper's list of cohorts |
| Same biobank? | For example, UK Biobank participants should not be in both |
| Relatives across sets? | Close relatives share DNA and environment, so they leak information too (Chapter 8) |

**In our data:** the height GWAS used European-ancestry cohorts and UK Biobank. The 1000 Genomes participants were recruited separately, so we treat them as independent. For asthma, we split one study into separate, non-overlapping parts.

# Rule 2: match ancestry where possible

A PRS works best in people of the same ancestry as the base GWAS, because allele frequencies and LD patterns differ between populations (Chapter 2). Our height GWAS is from people of European ancestry, so its scores will be most accurate in the European 1000 Genomes samples. Chapter 15 measures how much accuracy is lost in other groups.

# Rule 3: is the base GWAS big enough?

## The idea

Each GWAS weight is an estimate with noise. With thousands of variants, small errors add up. Bigger GWAS means less noise, and a more accurate score.

## The formula (Daetwyler et al. 2008)

The expected accuracy of a PRS, measured as the share of trait variance it explains ($$R^2$$), is roughly:

$$
R^2_{\text{expected}} = \frac{h^2_{\text{SNP}}}{1 + \dfrac{M}{N \, h^2_{\text{SNP}}}}
$$

- $$h^2_{\text{SNP}}$$ is the **SNP heritability**: the share of the trait's variation that common variants could explain at most.
- $$N$$ is the number of people in the base GWAS.
- $$M$$ is the effective number of independent regions in the genome, often taken as about 60,000.

## Worked by hand: height versus asthma


``` r
expected_r2 <- function(h2, N, M = 60000) h2 / (1 + M / (N * h2))

# Height: SNP heritability around 0.5, base GWAS of about 700,000 people
r2_height <- expected_r2(h2 = 0.5, N = 700000)

# Asthma in our base half: SNP heritability (liability scale) around 0.1, only 789 people
r2_asthma <- expected_r2(h2 = 0.1, N = 789)

round(c(height = r2_height, asthma = r2_asthma), 4)
```

```
## height asthma 
## 0.4268 0.0001
```

**For height, step by step:**

$$
\frac{M}{N h^2} = \frac{60{,}000}{700{,}000 \times 0.5} = 0.171
\qquad
R^2 = \frac{0.5}{1 + 0.171} = 0.427
$$

**For asthma:**

$$
\frac{M}{N h^2} = \frac{60{,}000}{789 \times 0.1} = 760
\qquad
R^2 = \frac{0.1}{1 + 760} = 1.3 &times; 10<sup>-4</sup>
$$

A genome-wide height score built from 700,000 people could explain over 42% of height variation. An asthma score built from 789 people is expected to explain almost nothing. **This is the single most important number to check before starting.** Our asthma data will still teach us every method, but we should expect weak results, and we will see them.


``` r
N <- 10^seq(3, 6.5, length.out = 100)
par(mar = c(5, 5, 3, 1), las = 1)
plot(N, expected_r2(0.5, N), log = "x", type = "l", lwd = 3, col = "#0E7C7B", ylim = c(0, 0.5),
     xlab = "Base GWAS sample size (log scale)", ylab = "Expected R-squared of the PRS",
     main = "Bigger GWAS, better PRS (Daetwyler formula, M = 60,000)")
lines(N, expected_r2(0.2, N), lwd = 3, col = "#D97706")
lines(N, expected_r2(0.1, N), lwd = 3, col = "#B91C1C")
abline(v = c(789, 7e5), lty = 2, col = "grey50")
text(789, 0.45, "asthma base\n(789)", pos = 4, cex = 0.8); text(7e5, 0.45, "height\n(700,000)", pos = 2, cex = 0.8)
legend("topleft", c("h2 = 0.5", "h2 = 0.2", "h2 = 0.1"), col = c("#0E7C7B", "#D97706", "#B91C1C"), lwd = 3, bty = "n")
```

![plot of chunk fig-power](figures/ch06-fig-power-1.png)

# Our two real datasets, in their roles

## Height (genome-scale example)

- **Base:** GIANT + UK Biobank GWAS, chr22: 29,924 variants.
- **Target:** 1000 Genomes, chr22, 2,504 people.
- **Limit:** 1000 Genomes has no height measurements, so we can calculate scores and study how they behave across populations, but we cannot measure their accuracy for height. Real studies would use a target sample with measured height.

## Asthma (full prediction example)

The asthma study comes with R's `SNPassoc` package: 1,578 adults from 10 countries, 51 SNPs, asthma status, age, sex, BMI and smoking. It has both genotypes and outcomes, so we can do everything, including measuring accuracy.

We split it once, at random, into fixed parts, separately within cases and controls so that every part has the same share of cases.


``` r
# This script converts the letter genotypes (e.g. "GC") into dosages (0, 1, 2)
# and writes ../data/asthma_prs.csv. It only needs to be run once.
source("../scripts/prepare_asthma.R")
```


``` r
a <- read.csv("../data/asthma_prs.csv")
addmargins(table(role = a$role, asthma = a$asthma))
```

```
##             asthma
## role            0    1  Sum
##   base        619  170  789
##   test        309   85  394
##   validation  310   85  395
##   Sum        1238  340 1578
```

``` r
round(prop.table(table(a$role, a$asthma), 1)[, "1"] * 100, 1)   # % cases in each part
```

```
##       base       test validation 
##       21.5       21.6       21.5
```

Every part has about the same share of cases (21.5% overall), as intended.

# The full PRS workflow

![plot of chunk fig-workflow](figures/ch06-fig-workflow-1.png)

# A planning checklist

| Question | Our height example | Our asthma example |
|---|---|---|
| Is the base GWAS large enough? | Yes (700,000) | No (789): expect weak scores |
| Same ancestry in base and target? | Europeans: yes. Others: no (Chapter 15) | Yes (all European) |
| Any sample overlap? | Not expected | No: parts are separate |
| Is there a separate test set? | No phenotype in target | Yes: 394 people |
| Are genome builds the same? | Both hg19 (Chapter 9) | Not needed (same study) |

# Summary

| Idea | Meaning |
|---|---|
| Roles | Base gives weights; target receives scores; validation tunes; test judges once |
| Overlap | Same people in base and target inflates accuracy |
| Ancestry | Scores work best in the base GWAS's ancestry |
| Sample size | Expected $$R^2$$: height 0.43, asthma about 10<sup>-4</sup> |

# References

1. Daetwyler HD, Villanueva B, Woolliams JA. Accuracy of predicting the genetic risk of disease using a genome-wide approach. *PLoS One.* 2008;3(10):e3395.
2. Wray NR, Yang J, Goddard ME, Visscher PM. The genetic interpretation of area under the ROC curve in genomic profiling. *PLoS Genet.* 2010;6(2):e1000864.
3. Choi SW, Mak TSH, O'Reilly PF. Tutorial: a guide to performing polygenic risk score analyses. *Nat Protoc.* 2020;15(9):2759-2772.
4. Wray NR, Yang J, Hayes BJ, et al. Pitfalls of predicting complex traits from SNPs. *Nat Rev Genet.* 2013;14(7):507-515.
