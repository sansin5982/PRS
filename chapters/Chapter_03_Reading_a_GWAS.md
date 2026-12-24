---
title: "Chapter 3: From GWAS to PRS: Reading the Weights"
nav_order: 4
---

# Chapter 3: From GWAS to PRS: Reading the Weights

# Why this chapter matters

The PRS formula needs a weight ($$\beta$$) for every variant. Those weights come from a **genome-wide association study (GWAS)**. If we misread the GWAS file, for example by taking the wrong allele or the wrong column, every score we build will be wrong. So we learn to read one properly, using the real height GWAS of about 700,000 people.

# What a GWAS does

A GWAS tests every variant, one at a time, to see whether people with more copies of an allele tend to have a higher or lower trait value.

For a measured trait like height, each test is a simple linear regression:

$$
\text{height}_i = \alpha + \beta \times G_{i} + \text{(covariates)} + \varepsilon_i
$$

- $$G_i$$ is person $$i$$'s dosage (0, 1 or 2) of the tested allele.
- $$\beta$$ is the **average change in height per extra copy** of that allele. This is the weight a PRS uses.
- Covariates such as age, sex and ancestry are included so that $$\beta$$ is not distorted by them.

Think of comparing the average height of people with 0, 1 and 2 copies. If the averages rise steadily, the slope of that rise is $$\beta$$.

For a disease (yes/no), the same idea uses logistic regression, and $$\beta$$ is a **log odds ratio**. Exponentiating it, $$e^{\beta}$$, gives the odds ratio per copy.

# Reading the real height GWAS


``` r
library(data.table)

# Chromosome 22 part of the height GWAS (Yengo et al. 2018): 29,924 variants.
h22 <- fread("../data/height_gwas_chr22.txt.gz")
nrow(h22)
```

```
## [1] 29924
```

``` r
head(h22, 4)
```

```
##      CHR      POS       SNP Tested_Allele Other_Allele
##    <int>    <int>    <char>        <char>       <char>
## 1:    22 28273339 rs1000112             C            G
## 2:    22 36890105 rs1000427             A            G
## 3:    22 24026845 rs1000470             A            C
## 4:    22 20202729 rs1000539             A            G
##    Freq_Tested_Allele_in_HRS    BETA     SE      P      N
##                        <num>   <num>  <num>  <num>  <int>
## 1:                   0.08326 -0.0052 0.0026 0.0480 696790
## 2:                   0.11180  0.0073 0.0023 0.0017 707773
## 3:                   0.10740 -0.0046 0.0025 0.0590 690331
## 4:                   0.29330 -0.0007 0.0016 0.6900 684778
```

| Column | Meaning |
|---|---|
| `SNP` | The variant's ID (rs number) |
| `CHR`, `POS` | Chromosome and position, on genome build hg19 |
| `Tested_Allele` | **The allele that the effect refers to.** Always check this one |
| `Other_Allele` | The other allele |
| `Freq_Tested_Allele_in_HRS` | Frequency of the tested allele in a reference study (HRS) |
| `BETA` | Effect of one copy of the tested allele on height, in SD units |
| `SE` | Standard error: how precise `BETA` is |
| `P` | p-value: how surprising this effect would be if the true effect were zero |
| `N` | Number of people behind this estimate |

## Worked by hand: from BETA and SE to z, p and a confidence interval

Take **rs9997** on chr22.


``` r
s <- h22[SNP == "rs9997"]
s
```

```
##      CHR      POS    SNP Tested_Allele Other_Allele Freq_Tested_Allele_in_HRS
##    <int>    <int> <char>        <char>       <char>                     <num>
## 1:    22 20796175 rs9997             T            C                     0.651
##       BETA     SE       P      N
##      <num>  <num>   <num>  <int>
## 1: -0.0113 0.0015 1.4e-13 705184
```

**Step 1. The z-score**, how many standard errors the effect is away from zero:

$$
z = \frac{\beta}{SE} = \frac{-0.0113}{0.0015} = -7.53
$$

**Step 2. The p-value**, the chance of a z at least this far from zero if the true effect were zero, counting both directions:

$$
p = 2 \times P(Z < -|z|) = 2 \times P(Z < -7.53)
$$

**Step 3. The 95% confidence interval** for $$\beta$$:

$$
\beta \pm 1.96 \times SE = -0.0113 \pm 1.96 \times 0.0015 = -0.0142 \text{ to } -0.0084
$$


``` r
z <- s$BETA / s$SE
c(z = z,
  p = 2 * pnorm(-abs(z)),
  lower = s$BETA - 1.96 * s$SE,
  upper = s$BETA + 1.96 * s$SE)
```

```
##             z             p         lower         upper 
## -7.533333e+00  4.946113e-14 -1.424000e-02 -8.360000e-03
```

Our p-value is close to the one in the file (1.4 &times; 10<sup>-13</sup>) but not identical. That is because `BETA` and `SE` were rounded to four decimals in the file; the study computed the p-value from unrounded numbers. Small differences like this are normal.

**In words:** each copy of the T allele at rs9997 is linked to 0.0113 SD shorter height, roughly 1 mm. The interval excludes zero, and the p-value is tiny, so this is a clear (but small) effect.

# How small must a p-value be?

A GWAS runs millions of tests. With a cut-off of 0.05, about 1 in 20 null variants would look "significant" by chance alone: tens of thousands of false findings. Because the human genome contains roughly one million independent regions, the field uses:

$$
\frac{0.05}{1{,}000{,}000} = 5 \times 10^{-8}
$$

This is **genome-wide significance**.


``` r
# How many chr22 variants pass genome-wide significance?
sum(h22$P < 5e-8)
```

```
## [1] 1296
```

``` r
round(mean(h22$P < 5e-8) * 100, 1)   # as a percentage
```

```
## [1] 4.3
```

## The Manhattan plot

The standard picture of a GWAS. Each dot is a variant: its position (x) and its $$-\log_{10}(p)$$ (y), so that smaller p-values sit higher.


``` r
par(mar = c(5, 5, 3, 1), las = 1)
plot(h22$POS / 1e6, -log10(h22$P), pch = 20, cex = 0.5,
     col = ifelse(h22$P < 5e-8, "#B91C1C", "#6B7280"),
     xlab = "Position on chromosome 22 (million base pairs)",
     ylab = expression(-log[10](p)),
     main = "Height GWAS, chromosome 22 (Yengo et al. 2018)")
abline(h = -log10(5e-8), lty = 2, col = "#B91C1C")
legend("topleft", c("p < 5e-8", "not significant", "5e-8 line"), pch = c(20, 20, NA),
       lty = c(NA, NA, 2), col = c("#B91C1C", "#6B7280", "#B91C1C"), bty = "n")
```

![plot of chunk fig-manhattan](figures/ch03-fig-manhattan-1.png)

The significant variants come in **towers**, not single dots. Each tower is one region where many neighbouring variants, all in LD (Chapter 2), share the same signal. This is the first sign of a problem for PRS: if we add every variant in a tower, we count one signal many times.

# Two kinds of beta: BETA versus BETA_COJO

The file of 3,290 top variants has **two** effect columns. Understanding the difference is the key to the PRS methods in Part III.

| Column | What it measures | Everyday comparison |
|---|---|---|
| `BETA` (marginal) | The variant's effect **tested alone**, ignoring its neighbours | Judging a player's contribution by the team's score whenever they were on the field |
| `BETA_COJO` (conditional, joint) | The variant's effect **after accounting for nearby variants**, estimated jointly with GCTA-COJO | Judging each player's own contribution, separating it from teammates who were always on the field at the same time |

When two variants are in strong LD, each one's marginal `BETA` picks up the other's effect too. The conditional `BETA_COJO` shares out the credit properly.


``` r
top <- fread("../data/height_top3290_cojo.txt.gz")

# How similar are the two kinds of beta across all 3,290 variants?
round(cor(top$BETA, top$BETA_COJO), 3)
```

```
## [1] 0.573
```

``` r
# Variants whose marginal effect is NOT significant but whose conditional effect is
hidden <- top[P > 0.05 & P_COJO < 5e-8]
nrow(hidden)
```

```
## [1] 222
```

``` r
head(hidden[order(P)], 3)[, .(SNP, CHR, BETA, P, BETA_COJO, P_COJO)]
```

```
##          SNP   CHR    BETA     P  BETA_COJO      P_COJO
##       <char> <int>   <num> <num>      <num>       <num>
## 1: rs4313171     8 -0.0084 0.051 -0.0518156 1.08196e-20
## 2: rs6743661     2 -0.0033 0.051 -0.0508296 1.18094e-49
## 3: rs7990378    13 -0.0049 0.051 -0.0386259 4.03229e-27
```

## A real example worked through


``` r
ex <- top[SNP == "rs10003497", .(SNP, CHR, POS, BETA, SE, P, BETA_COJO, SE_COJO, P_COJO)]
ex
```

```
##           SNP   CHR      POS    BETA     SE     P  BETA_COJO   SE_COJO
##        <char> <int>    <int>   <num>  <num> <num>      <num>     <num>
## 1: rs10003497     4 88429759 -0.0016 0.0016  0.34 -0.0104795 0.0017487
##         P_COJO
##          <num>
## 1: 2.06301e-09
```

Tested alone, rs10003497 seems to do nothing ($$\beta = -0.0016$$, $$p = 0.34$$). Tested together with its neighbours, its effect is about six times larger ($$\beta_{COJO} = -0.0105$$, $$p = 2.1 &times; 10<sup>-9</sup>$$). A nearby variant with the opposite effect was masking it. The marginal view hides it; the joint view reveals it.

## The two betas side by side


``` r
par(mar = c(5, 5, 3, 1), las = 1)
plot(top$BETA, top$BETA_COJO, pch = 20, cex = 0.6,
     col = ifelse(top$P > 0.05, "#D97706", "#0E7C7B"),
     xlab = "Marginal BETA (variant tested alone)",
     ylab = "Conditional BETA_COJO (joint with neighbours)",
     main = "3,290 height variants: marginal vs conditional effect")
abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey80")
legend("topleft", c("Marginal p > 0.05", "Marginal p <= 0.05", "Equal effects line"),
       pch = c(20, 20, NA), lty = c(NA, NA, 2), col = c("#D97706", "#0E7C7B", "black"), bty = "n")
```

![plot of chunk fig-cojo](figures/ch03-fig-cojo-1.png)

Most points lie near the diagonal: for most variants the two betas agree. The orange points, close to zero on the x-axis but not on the y-axis, are the "hidden" variants like rs10003497.

## The same idea in the chr22 tower


``` r
# How many marginally significant variants sit in the chr22 tower near 33.0 Mb,
# and how many of them did COJO keep as independent signals?
tower <- h22[POS > 32.5e6 & POS < 33.5e6]
c(marginal_significant = sum(tower$P < 5e-8),
  kept_by_COJO = sum(top$CHR == 22 & top$POS > 32.5e6 & top$POS < 33.5e6))
```

```
## marginal_significant         kept_by_COJO 
##                  104                    2
```

The tower holds 104 significant variants, but COJO kept only 2 independent signal(s). The rest were echoes of the same signal through LD.

**Why this matters for PRS:** there are two broad ways to handle LD.

1. **Keep only one variant per region**, and use its marginal beta (Chapter 11, clumping).
2. **Keep all variants but adjust their betas jointly**, like COJO does (Chapters 12 to 14: LDpred2, lassosum2, PRS-CS).

# Summary

| Idea | Meaning | Real example |
|---|---|---|
| GWAS beta | Change in trait per copy of the tested allele | rs9997: -0.0113 SD per copy |
| z, p, CI | Precision and evidence of each effect | z = -7.53 |
| Genome-wide significance | $$p < 5\times10^{-8}$$ | 1296 chr22 variants |
| Marginal vs conditional | Alone vs jointly with neighbours | rs10003497: -0.0016 vs -0.0105 |

**Next chapter:** using these weights to calculate a PRS by hand.

# References

1. Yengo L, et al. Meta-analysis of genome-wide association studies for height and body mass index in ~700,000 individuals of European ancestry. *Hum Mol Genet.* 2018;27(20):3641-3649.
2. Yang J, Ferreira T, Morris AP, et al. Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies additional variants influencing complex traits. *Nat Genet.* 2012;44(4):369-375.
3. Uffelmann E, Huang QQ, Munung NS, et al. Genome-wide association studies. *Nat Rev Methods Primers.* 2021;1:59.
4. Pe'er I, Yelensky R, Altshuler D, Daly MJ. Estimation of the multiple testing burden for genomewide association studies of nucleotide and copy number variants. *Genet Epidemiol.* 2008;32(4):381-385.
