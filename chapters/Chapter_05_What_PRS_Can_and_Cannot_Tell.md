---
title: "Chapter 5: What a PRS Can and Cannot Tell You"
nav_order: 6
---

# Chapter 5: What a PRS Can and Cannot Tell You

# Why this chapter matters

A PRS is easy to compute and easy to misread. Newspapers report "a gene test that predicts heart disease", and patients hear "you will get it". Both are wrong. Before learning more methods, we need to know what a score actually says. This chapter uses the real asthma study (1,578 adults from 10 countries) to show each point with real numbers.


``` r
a <- read.csv("../data/asthma_prs.csv")        # made by ../scripts/prepare_asthma.R (Chapter 6)
snps <- names(a)[9:59]                          # the 51 SNP dosage columns
table(role = a$role, asthma = a$asthma)         # base / validation / test split, cases = 1
```

```
##             asthma
## role           0   1
##   base       619 170
##   test       309  85
##   validation 310  85
```

# A first asthma score (a preview)

To have something to interpret, we build a simple score now. Part III builds better ones properly.

1. In the **base** half, estimate each SNP's effect on asthma (log odds ratio), adjusting for country.
2. In the **test** quarter, add up dosage × effect for every person.


``` r
base <- a[a$role == "base", ]; test <- a[a$role == "test", ]

# Step 1: one logistic regression per SNP, adjusted for country. Keep the SNP's coefficient.
beta <- sapply(snps, function(s)
  coef(glm(base$asthma ~ base[[s]] + factor(base$country), family = binomial))[2])

# Missing genotypes in the test set: fill with the average dosage from the base set (Chapter 8).
X <- as.matrix(test[, snps])
for (k in seq_along(snps)) X[is.na(X[, k]), k] <- mean(base[[snps[k]]], na.rm = TRUE)

# Step 2: weighted sum, then standardise so that 1 unit = 1 SD of the score.
test$prs <- as.vector(X %*% beta)
test$prs_z <- (test$prs - mean(test$prs)) / sd(test$prs)
summary(test$prs_z)
```

```
##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
## -2.640417 -0.681154 -0.001096  0.000000  0.702743  2.651552
```

# Point 1: a PRS describes a group tendency, not a certainty


``` r
par(mar = c(5, 5, 3, 1), las = 1)
d0 <- density(test$prs_z[test$asthma == 0]); d1 <- density(test$prs_z[test$asthma == 1])
plot(d0, lwd = 3, col = "#2563EB", ylim = c(0, max(d0$y, d1$y)),
     main = "Asthma PRS in the test set: people with and without asthma",
     xlab = "Standardised PRS (SD units)")
lines(d1, lwd = 3, col = "#B91C1C")
legend("topright", c("No asthma", "Asthma"), col = c("#2563EB", "#B91C1C"), lwd = 3, bty = "n")
```

![plot of chunk fig-overlap](figures/ch05-fig-overlap-1.png)

``` r
round(c(mean_no_asthma = mean(test$prs_z[test$asthma == 0]),
        mean_asthma    = mean(test$prs_z[test$asthma == 1])), 2)
```

```
## mean_no_asthma    mean_asthma 
##          -0.03           0.11
```

The two curves almost lie on top of each other. People with asthma have, on average, a slightly higher score, but **most people with a high score do not have asthma, and many people with a low score do.** Even for strong scores, such as those for heart disease, the curves overlap heavily. A PRS shifts the odds for a group; it cannot tell you who in that group will be affected.

Think of a weather forecast that says "70% chance of rain". It is useful for planning, but on any given day it may stay dry.

# Point 2: relative risk versus absolute risk

These two are confused more than anything else in this field.

| Term | Question it answers | Example wording |
|---|---|---|
| **Relative risk** | Compared with others, how much higher are my odds? | "Twice the odds of someone in the middle" |
| **Absolute risk** | Out of 100 people like me, how many will be affected? | "8 in 100 over the next 10 years" |

A doubling of a small risk is still a small risk: going from 1 in 100 to 2 in 100 is "twice the risk", but 98 of those 100 people stay healthy.

## Worked with real numbers: risk by score group

We split the test set into five equal groups by score (quintiles) and look at how many in each group have asthma.


``` r
test$quintile <- cut(rank(test$prs_z, ties.method = "first"), 5, labels = 1:5)   # five equal groups by rank
tab <- aggregate(asthma ~ quintile, data = test, FUN = function(x) c(n = length(x), cases = sum(x)))
tab <- data.frame(quintile = tab$quintile, n = tab$asthma[, "n"], cases = tab$asthma[, "cases"])
tab$absolute_risk_percent <- round(tab$cases / tab$n * 100, 1)
tab$odds <- round(tab$cases / (tab$n - tab$cases), 3)
tab$odds_ratio_vs_q1 <- round(tab$odds / tab$odds[1], 2)
tab
```

```
##   quintile  n cases absolute_risk_percent  odds odds_ratio_vs_q1
## 1        1 79    15                  19.0 0.234             1.00
## 2        2 79    15                  19.0 0.234             1.00
## 3        3 78    16                  20.5 0.258             1.10
## 4        4 79    18                  22.8 0.295             1.26
## 5        5 79    21                  26.6 0.362             1.55
```

**By hand, top fifth versus bottom fifth:**

$$
\text{odds}_{Q5} = \frac{21}{79 - 21} = 0.362 \qquad
\text{odds}_{Q1} = \frac{15}{79 - 15} = 0.234
$$

$$
\text{odds ratio} = \frac{0.362}{0.234} = 1.55
$$

The **relative** comparison sounds impressive ("1.55 times the odds"). The **absolute** numbers tell the fuller story: 26.6% versus 19%.

**A caution about these absolute numbers:** this is a case-control study, which deliberately recruited many people with asthma (about 22% here, much higher than in the general population). Absolute risks from such a study do not apply to the general public. Chapter 18 shows how to correct for this.

# Point 3: genes are one part of the story


``` r
# Share with asthma in each country (all 1,578 people)
round(sort(tapply(a$asthma, a$country, mean) * 100, decreasing = TRUE), 1)
```

```
##     Belgium     Estonia          UK      Sweden   Australia Switzerland 
##       100.0       100.0        45.5        35.6        35.4        29.0 
##       Spain      France      Norway     Germany 
##        13.0        11.9         5.1         3.9
```

The share of cases ranges hugely between countries. In Belgium and Estonia every participant in this data is a case, so those centres contributed only people with asthma. The differences come mostly from of how each centre recruited people and differences in environment, not because of DNA. In this data, **where someone was recruited says far more about their asthma status than their PRS.** That is why a PRS should always be judged next to non-genetic factors (Chapter 16).

# Point 4: a score is only as portable as its data

Weights estimated in one population work best in that population. Chapter 4 already showed that the same height score gives different averages in different continents, for reasons that have nothing to do with real height differences. Chapter 15 measures this properly.

# What a PRS can and cannot do

| A PRS can… | A PRS cannot… |
|---|---|
| Rank people by inherited tendency within a population | Tell you whether a particular person will get a disease |
| Find groups with higher average risk | Replace family history, lifestyle or clinical measurements |
| Add information to existing risk models | Be compared directly across ancestries without care |
| Help research on shared genetics between traits | Capture rare high-impact mutations (for example, in BRCA1) |

# Summary

| Point | Real evidence from the asthma study |
|---|---|
| Group tendency, not certainty | Case and control score curves almost overlap |
| Relative vs absolute risk | Top vs bottom fifth: odds ratio 1.55, absolute 26.6% vs 19% |
| Genes are one part | Case share by country ranges from 4% to 100% |

**Next chapter (Part II):** planning a PRS study properly.

# References

1. Lewis CM, Vassos E. Polygenic risk scores: from research tools to clinical instruments. *Genome Med.* 2020;12(1):44.
2. Wray NR, Lin T, Austin J, et al. From basic science to clinical application of polygenic risk scores: a primer. *JAMA Psychiatry.* 2021;78(1):101-109.
3. González JR, Armengol L, Solé X, et al. SNPassoc: an R package to perform whole genome association studies. *Bioinformatics.* 2007;23(5):644-645.
