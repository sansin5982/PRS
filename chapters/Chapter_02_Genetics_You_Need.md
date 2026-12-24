---
title: "Chapter 2: The Genetics You Need for PRS"
nav_order: 3
---

# Chapter 2: The Genetics You Need for PRS

# Why this chapter matters

A PRS multiplies "number of copies" by "effect size". Before we can do that, we need to know exactly what a copy is, how it is counted, and why neighbouring pieces of DNA travel together. This chapter builds those ideas one at a time, each with real DNA from the 1000 Genomes Project.

# The words you need

| Word | Plain meaning | Everyday comparison |
|---|---|---|
| **DNA** | The instruction book inside every cell, written with four letters: A, C, G, T | A very long recipe book |
| **Chromosome** | One volume of the book. Humans have 22 numbered pairs, plus X and Y | One volume in a set of encyclopaedias |
| **Variant (SNP)** | A position where people differ by one letter. SNP = single nucleotide polymorphism | A spelling difference in one word between two copies of the same book |
| **Allele** | One version of the letter at that position, for example C or G | "colour" versus "color" |
| **Genotype** | The two alleles a person carries, one from each parent | Which spelling is in your mother's copy and which in your father's |
| **Dosage** | How many copies of a chosen allele a person carries: 0, 1 or 2 | How many of your two books use the spelling "colour" |
| **Allele frequency** | How common an allele is in a population | The share of books in a library that use "colour" |

Because everyone has two copies of each chromosome, the dosage of an allele can only be 0, 1 or 2. **This dosage is the $$G_{ij}$$ in the PRS formula.**

# Our real DNA data

We use chromosome 22 from the **1000 Genomes Project**: 2,504 people from 26 populations on five continents. To keep the files small, we kept only the variants that also appear in the height study, so that every variant here can later get a weight.


``` r
# bigsnpr reads PLINK genotype files and stores them efficiently on disk.
library(bigsnpr)
library(data.table)

# Convert the PLINK files (.bed/.bim/.fam) to bigsnpr's format, only the first time.
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds")

G   <- obj$genotypes   # the genotype matrix: people in rows, variants in columns
map <- obj$map         # one row per variant: chromosome, position, alleles
dim(G)                 # number of people, number of variants
```

```
## [1]  2504 29745
```

``` r
# Which population is each person from?
pan <- fread("../data/g1000_population_panel.txt")
pop <- pan[match(obj$fam$sample.ID, pan$sample), ]
table(pop$super_pop)   # AFR African, AMR American, EAS East Asian, EUR European, SAS South Asian
```

```
## 
## AFR AMR EAS EUR SAS 
## 661 347 504 503 489
```

## What the genotype matrix looks like

Each cell is a dosage: how many copies of `allele1` (from the map) the person carries.


``` r
# First 6 people, first 5 variants. Row names = people, column names = variants.
peek <- G[1:6, 1:5]
dimnames(peek) <- list(obj$fam$sample.ID[1:6], map$marker.ID[1:5])
peek
```

```
##         22:17057138:G:T 22:17080378:A:G 22:17093947:C:A 22:17094749:A:C
## HG00096               2               2               0               2
## HG00097               2               2               0               2
## HG00099               2               1               0               2
## HG00100               2               1               0               2
## HG00101               2               1               1               2
## HG00102               2               1               1               2
##         22:17096707:C:G
## HG00096               1
## HG00097               1
## HG00099               1
## HG00100               1
## HG00101               1
## HG00102               1
```

A `0` means the person carries no copy of that allele, `1` means one copy (from one parent), and `2` means two copies.

# Allele frequency, worked by hand

The **allele frequency** is the share of all chromosome copies that carry the allele. With $$n$$ people there are $$2n$$ copies, so:

$$
p = \frac{\text{sum of all dosages}}{2n}
$$

Let us take a real height variant, **rs4303813** (position 33,046,628 on chr22), and the first 10 Europeans.


``` r
j <- which(map$physical.pos == 33046628)       # column of rs4303813
eur <- which(pop$super_pop == "EUR")

# Dosages of the first 10 Europeans
d10 <- G[eur[1:10], j]
d10
```

```
##  [1] 0 0 0 0 0 0 1 0 0 0
```

``` r
# By hand: add the dosages and divide by 2 x number of people
sum(d10)
```

```
## [1] 1
```

``` r
sum(d10) / (2 * 10)
```

```
## [1] 0.05
```

So in these 10 people, the frequency of C is $$1 / 20 = 0.05$$. With all 503 Europeans the estimate becomes much more precise:


``` r
# The same formula, in every super-population
round(tapply(G[, j], pop$super_pop, sum) / (2 * table(pop$super_pop)), 3)
```

```
##   AFR   AMR   EAS   EUR   SAS 
## 0.187 0.398 0.682 0.156 0.187
```

The same allele can be common in one population and rare in another. This matters a lot for PRS. A score built in one population can behave differently in another, which Chapter 15 explores in detail.

# Hardy-Weinberg equilibrium: a check on the data

If people pair up at random, and nothing unusual is going on, genotype counts follow a simple rule. With allele frequency $$p$$ and $$q = 1 - p$$:

$$
\text{expected share with dosage } 0, 1, 2 = q^2,\; 2pq,\; p^2
$$

This is **Hardy-Weinberg equilibrium (HWE)**. Large departures usually mean a genotyping error, so it is used as a quality check (Chapter 8).

**By hand for rs4303813 in the 503 Europeans:**


``` r
g_eur <- G[eur, j]
obs <- table(factor(g_eur, levels = 0:2))     # observed counts of dosage 0, 1, 2
obs
```

```
## 
##   0   1   2 
## 357 135  11
```

``` r
p <- sum(g_eur) / (2 * length(g_eur)); q <- 1 - p
expected <- length(g_eur) * c(q^2, 2 * p * q, p^2)
round(expected, 1)
```

```
## [1] 358.3 132.5  12.3
```

``` r
# Chi-square: sum of (observed - expected)^2 / expected, 1 degree of freedom
chi <- sum((obs - expected)^2 / expected)
round(c(p = p, chi_square = chi, p_value = pchisq(chi, df = 1, lower.tail = FALSE)), 4)
```

```
##          p chi_square    p_value 
##     0.1561     0.1794     0.6719
```

With $$p = 0.156$$, the expected counts are $$503 \times (0.844^2,\ 2 \times 0.156 \times 0.844,\ 0.156^2)$$. The observed counts are close, and the p-value is large, so this variant is in HWE.

# Linkage disequilibrium: neighbours travel together

## The idea

DNA is passed from parent to child in long pieces, not letter by letter. Variants that sit close together on a chromosome are usually inherited together for many generations. So if you know a person's allele at one variant, you can often guess the allele at its neighbour.

This is called **linkage disequilibrium (LD)**. Think of a family that always travels together: if you see one member at the airport, the others are probably nearby.

LD is the single most important complication in PRS. If two variants are in strong LD and we add both to a score, we count the same signal twice. Every method in Part III is, at heart, a different way of handling LD.

## Measuring LD: the correlation r

LD between two variants is measured by the **correlation** between their dosages across people:

$$
r = \frac{\sum (x_i - \bar x)(y_i - \bar y)}{\sqrt{\sum (x_i - \bar x)^2 \; \sum (y_i - \bar y)^2}}
$$

$$r$$ runs from −1 to 1, and $$r^2$$ from 0 (independent) to 1 (perfectly linked).

## Worked by hand on 8 real people

We take two height variants only about 1,700 letters apart: **rs4303813** (position 33,046,628) and **rs5754189** (position 33,048,338).

Most Europeans carry 0 copies of the counted allele at both variants, and a correlation needs some variation. So for the hand calculation we take the first 4 Europeans who carry at least one copy at rs4303813, plus the first 4 who carry none.


``` r
k <- which(map$physical.pos == 33048338)       # column of rs5754189
carriers     <- eur[G[eur, j] > 0][1:4]           # 4 Europeans with 1 or 2 copies at rs4303813
non_carriers <- eur[G[eur, j] == 0][1:4]          # 4 Europeans with 0 copies
eight <- c(carriers, non_carriers)
x <- G[eight, j]; y <- G[eight, k]

ld_tab <- data.frame(person = obj$fam$sample.ID[eight], x = x, y = y,
                     x_dev = x - mean(x), y_dev = y - mean(y))
ld_tab$product <- ld_tab$x_dev * ld_tab$y_dev
ld_tab
```

```
##    person x y  x_dev y_dev product
## 1 HG00103 1 0  0.375  -0.5 -0.1875
## 2 HG00108 1 1  0.375   0.5  0.1875
## 3 HG00109 2 2  1.375   1.5  2.0625
## 4 HG00111 1 1  0.375   0.5  0.1875
## 5 HG00096 0 0 -0.625  -0.5  0.3125
## 6 HG00097 0 0 -0.625  -0.5  0.3125
## 7 HG00099 0 0 -0.625  -0.5  0.3125
## 8 HG00100 0 0 -0.625  -0.5  0.3125
```

``` r
# The formula, piece by piece
num <- sum(ld_tab$product)
den <- sqrt(sum(ld_tab$x_dev^2) * sum(ld_tab$y_dev^2))
c(numerator = num, denominator = den, r = num / den)
```

```
##   numerator denominator           r 
##   3.5000000   3.9370039   0.8890009
```

In these 8 people, $$r = 0.889$$. Eight people is a tiny sample, so we now use all 503 Europeans:


``` r
# The same correlation in all 503 Europeans, and r-squared
r_eur <- cor(G[eur, j], G[eur, k])
round(c(r = r_eur, r2 = r_eur^2), 3)
```

```
##     r    r2 
## 0.918 0.843
```

These two variants are strongly linked in Europeans ($$r^2 = 0.84$$). They carry essentially the same information. A score that added both with their full effects would double-count this region. That is exactly why the height study reported both of them as significant (Chapter 3), and why PRS methods must deal with LD.

## LD differs between populations


``` r
# r-squared between the same two variants, in each super-population
round(sapply(split(seq_len(nrow(G)), pop$super_pop),
             function(rows) cor(G[rows, j], G[rows, k])^2), 3)
```

```
##   AFR   AMR   EAS   EUR   SAS 
## 0.167 0.826 0.759 0.843 0.952
```

LD patterns depend on population history, so they differ between continents. This is one more reason why a PRS built in Europeans does not transfer perfectly to other groups.

## A picture of LD


``` r
# Correlation among 40 neighbouring variants around rs4303813, in Europeans.
cols <- (j - 20):(j + 19)
R2 <- cor(G[eur, cols])^2

par(mar = c(4, 4, 3, 1))
image(1:40, 1:40, R2, col = hcl.colors(50, "YlOrRd", rev = TRUE), zlim = c(0, 1),
      xlab = "Variant (ordered by position)", ylab = "Variant (ordered by position)",
      main = "LD (r-squared) among 40 neighbouring chr22 variants, Europeans")
```

![plot of chunk fig-ld](figures/ch02-fig-ld-1.png)

Dark blocks along the diagonal are groups of variants that travel together. Light areas are where recombination has broken the links.

# Summary

| Idea | Meaning | Real example |
|---|---|---|
| Dosage | 0, 1 or 2 copies of an allele | The G matrix of 2,504 people |
| Allele frequency | Share of copies carrying the allele | rs4303813: differs a lot by population |
| HWE | Expected genotype shares $$q^2, 2pq, p^2$$ | rs4303813 passes in Europeans |
| LD | Neighbouring variants inherited together | rs4303813 and rs5754189: $$r^2 = 0.84$$ in Europeans |

**Next chapter:** where the effect sizes come from, and how to read a genome-wide association study.

# References

1. The 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature.* 2015;526(7571):68-74.
2. Slatkin M. Linkage disequilibrium: understanding the evolutionary past and mapping the medical future. *Nat Rev Genet.* 2008;9(6):477-485.
3. Privé F, Aschard H, Ziyatdinov A, Blum MGB. Efficient analysis of large-scale genome-wide data with two R packages: bigstatsr and bigsnpr. *Bioinformatics.* 2018;34(16):2781-2787.
