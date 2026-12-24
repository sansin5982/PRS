---
title: "Chapter 1: What Is a Polygenic Risk Score?"
nav_order: 2
---

# Chapter 1: What Is a Polygenic Risk Score?

# Why this chapter matters

Before learning any method, we need to answer one question in plain words: **what problem does a polygenic risk score (PRS) solve?** Everything later in this book, every formula and every line of code, is a better answer to that same problem.

# The problem: one gene rarely tells the story

Some conditions are caused by a single gene. Cystic fibrosis and sickle cell disease are examples. If you carry the faulty versions of that one gene, you almost always get the condition.

Most traits people care about are not like that. Height, blood pressure, type 2 diabetes, heart disease, asthma and depression are each shaped by **thousands of small differences in DNA**, plus lifestyle and environment. Each difference nudges the trait by a tiny amount. No single one tells you much about a person.

Height is the clearest example, and the one we use throughout this book. Tall parents tend to have tall children, so height is clearly inherited. Yet there is no "height gene". The largest study of height at the time (Yengo et al. 2018, about 700,000 people) found **3,290 independent DNA differences** linked to height, each with a small effect.

# The everyday picture: a grocery bill

Think of your monthly grocery bill. No single item decides whether the bill is high: a packet of rice, a bottle of milk, a bar of soap. But add up hundreds of small items and the total can be very different from your neighbour's.

A polygenic risk score works the same way:

| Grocery bill | Polygenic risk score |
|---|---|
| Each item on the bill | Each DNA variant |
| How many of that item you bought (0, 1 or 2) | How many copies of the "increasing" version you carry (0, 1 or 2) |
| The price of the item | The variant's effect size, from a large study |
| Quantity × price | The variant's contribution to your score |
| The total bill | **Your PRS** |

So a PRS is simply a **weighted sum**: for each variant, multiply how many copies a person carries by how much that variant matters, then add everything up.

$$
\text{PRS}_i = \sum_{j=1}^{M} \beta_j \times G_{ij}
$$

- $$i$$ is one person, and $$j$$ is one variant, out of $$M$$ variants in total.
- $$G_{ij}$$ is how many copies (0, 1 or 2) of the effect allele person $$i$$ carries at variant $$j$$.
- $$\beta_j$$ (beta) is the effect of one copy of that allele, taken from a large genetic study.

Chapter 4 works this formula out by hand on real people.

# Seeing it in real data: how small are the effects?

Let us look at the 3,290 published height variants. If effects are tiny, we will see it at once.


``` r
# data.table reads large text files quickly.
library(data.table)

# The 3,290 independent height variants from Yengo et al. (2018), GIANT + UK Biobank.
top <- fread("../data/height_top3290_cojo.txt.gz")

# How many variants, and which columns do we have?
nrow(top)
```

```
## [1] 3290
```

``` r
names(top)
```

```
##  [1] "SNP"                       "CHR"                      
##  [3] "POS"                       "Tested_Allele"            
##  [5] "Other_Allele"              "Freq_Tested_Allele_in_HRS"
##  [7] "BETA"                      "SE"                       
##  [9] "P"                         "N"                        
## [11] "BETA_COJO"                 "SE_COJO"                  
## [13] "P_COJO"
```

The column `BETA_COJO` is each variant's effect on height, in **standard deviation (SD) units** of height. One SD of adult height is roughly 7 to 9 cm, depending on the population and sex. (Chapter 3 explains why there are two beta columns.)


``` r
# Effect sizes ignore direction here: we only ask "how big?", so we take the absolute value.
eff <- abs(top$BETA_COJO)

# Summary of the effect sizes, in SD of height per copy of the allele.
round(summary(eff), 4)
```

```
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.0081  0.0119  0.0163  0.0239  0.0257  0.3841
```

``` r
# What share of variants move height by less than 0.02 SD per copy?
round(mean(eff < 0.02) * 100, 1)
```

```
## [1] 62.9
```

The median variant changes height by about **0.016 SD per copy**, roughly 1 to 2 millimetres. **63%** of the variants have an effect below 0.02 SD. Only a handful of variants have larger effects; the largest, 0.38 SD per copy (around 3 cm), is a rare exception (60 variants exceed 0.1 SD). Individually, almost all of them are like single grocery items.


``` r
# A histogram shows how many variants fall in each range of effect size.
par(mar = c(5, 5, 3, 1), las = 1)
hist(eff, breaks = 60, col = "#0E7C7B", border = "white",
     xlab = "Effect on height per copy (SD units, absolute value)",
     ylab = "Number of variants",
     main = "3,290 height variants: almost all have tiny effects")
abline(v = median(eff), col = "#B91C1C", lwd = 2, lty = 2)
legend("topright", sprintf("Median = %.3f SD", median(eff)), col = "#B91C1C", lwd = 2, lty = 2, bty = "n")
```

![plot of chunk fig-effects](figures/ch01-fig-effects-1.png)

# Why add them up?

If each variant does so little, why bother? Because small effects add up. Suppose a person carries one extra "increasing" copy at each of 200 variants, each worth 0.01 SD. Together that is:

$$
200 \times 0.01 = 2 \text{ SD}
$$

That is a difference of roughly 14 to 18 cm, the gap between a short and a tall person. No single variant could predict that. The total can.


``` r
# Sort the effects from largest to smallest and add them up one at a time.
# This shows how the "total" grows as we include more variants.
cum <- cumsum(sort(eff, decreasing = TRUE))

par(mar = c(5, 5, 3, 1), las = 1)
plot(seq_along(cum), cum, type = "l", lwd = 3, col = "#0E7C7B",
     xlab = "Number of variants included (largest effects first)",
     ylab = "Sum of effect sizes (SD units)",
     main = "Many small effects add up to a large total")
```

![plot of chunk fig-cumulative](figures/ch01-fig-cumulative-1.png)

The line keeps climbing. The first few hundred variants matter most, but the long tail of small effects still adds a lot. This is the core idea of a polygenic score.

# Where PRS is used in real life

| Area | Example use |
|---|---|
| Research | Testing whether a trait shares genetics with another (for example, whether genes for education also relate to health) |
| Heart disease | Finding people with high inherited risk who might benefit from earlier cholesterol checks or statins |
| Breast cancer | Adding a PRS to family history to decide who should start screening earlier |
| Clinical trials | Choosing participants with high genetic risk so that a trial needs fewer people |
| Drug research | Checking whether a drug works differently in people with high or low genetic risk |

# What a PRS is not

A PRS is **not a diagnosis** and **not a destiny**. It describes an inherited tendency, compared with other people. Someone with a high height score can be short because of poor childhood nutrition. Someone with a high heart-disease score can stay healthy for life with a good diet and exercise. Chapter 5 explains these limits carefully, because they are the most misunderstood part of the whole topic.

# Summary

| Idea | Meaning |
|---|---|
| Polygenic | Many genes, each with a small effect |
| PRS | Weighted sum: copies of each allele × its effect, added over many variants |
| Why it works | Tiny effects add up to a meaningful total |
| Real data | 3,290 height variants; median effect about 0.016 SD per copy |

**Next chapter:** the genetics you need to understand where the copies (0, 1, 2) and the effects come from.

# References

1. Yengo L, Sidorenko J, Kemper KE, et al. Meta-analysis of genome-wide association studies for height and body mass index in ~700,000 individuals of European ancestry. *Hum Mol Genet.* 2018;27(20):3641-3649.
2. Choi SW, Mak TSH, O'Reilly PF. Tutorial: a guide to performing polygenic risk score analyses. *Nat Protoc.* 2020;15(9):2759-2772.
3. Torkamani A, Wineinger NE, Topol EJ. The personal and clinical utility of polygenic risk scores. *Nat Rev Genet.* 2018;19(9):581-590.
4. Khera AV, Chaffin M, Aragam KG, et al. Genome-wide polygenic scores for common diseases identify individuals with risk equivalent to monogenic mutations. *Nat Genet.* 2018;50(9):1219-1224.
