---
title: "Chapter 4: How a PRS Is Calculated, Step by Step"
nav_order: 5
---

# Chapter 4: How a PRS Is Calculated, Step by Step

# Why this chapter matters

This is the heart of the book. Every method in Part III, however advanced, ends with the same final step: **multiply each dosage by a weight and add**. If you can do that by hand for three people and five variants, you understand what every PRS software does at the end.

We use real people from the 1000 Genomes Project and the real published height weights.


``` r
library(bigsnpr); library(data.table)

# Genotypes (chr22) of 2,504 people, created in Chapter 2
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds"); G <- obj$genotypes; map <- obj$map
pan <- fread("../data/g1000_population_panel.txt")
pop <- pan[match(obj$fam$sample.ID, pan$sample), ]

# Published height weights: the 3,290 independent variants, keep chromosome 22
top22 <- fread("../data/height_top3290_cojo.txt.gz")[CHR == 22]
nrow(top22)
```

```
## [1] 37
```

# Step 1: match the weights to the genotypes

The weight belongs to the **tested allele**. Our genotype file counts `allele1`. So for each variant we must check which allele the genotype counts, and turn it around when needed:

| Situation | What we do | Why |
|---|---|---|
| Genotype counts the tested allele | Dosage = G | Already the right allele |
| Genotype counts the other allele | Dosage = 2 − G | Someone with 0 copies of one allele has 2 of the other |
| Alleles are A/T or C/G ("ambiguous") | Drop the variant | We cannot tell which strand was used (Chapter 9) |
| Variant missing in our data | Drop it, or fill in the average | Chapter 9 |


``` r
# Find each published variant in our genotype map by position
top22$col <- match(top22$POS, map$physical.pos)

# Is the variant ambiguous (A/T or C/G)?
ambiguous <- paste0(top22$Tested_Allele, top22$Other_Allele) %in% c("AT", "TA", "CG", "GC")

# Which way round: does our genotype count the tested allele (+1) or the other one (-1)?
a1 <- map$allele1[top22$col]; a2 <- map$allele2[top22$col]
top22$direction <- ifelse(a1 == top22$Tested_Allele & a2 == top22$Other_Allele,  1,
                   ifelse(a2 == top22$Tested_Allele & a1 == top22$Other_Allele, -1, NA))

# Keep variants that are present, unambiguous and whose alleles match
use <- top22[!is.na(col) & !ambiguous & !is.na(direction)]
c(published = nrow(top22), missing = sum(is.na(top22$col)), ambiguous = sum(ambiguous), usable = nrow(use))
```

```
## published   missing ambiguous    usable 
##        37         0         4        33
```

# Step 2: the calculation by hand, for 3 people and 5 variants

We pick three real people from three continents and five published variants.


``` r
people <- c("HG00096", "NA20847", "NA18486")            # one British, one Gujarati (India), one Yoruba (Nigeria)
rows <- match(people, obj$fam$sample.ID)
pop[rows, ]
```

```
##     sample    pop super_pop gender
##     <char> <char>    <char> <char>
## 1: HG00096    GBR       EUR   male
## 2: NA20847    GIH       SAS female
## 3: NA18486    YRI       AFR   male
```

``` r
five <- use[order(P_COJO)][1:5]                          # the five strongest chr22 signals
five[, .(SNP, POS, Tested_Allele, Other_Allele, BETA_COJO)]
```

```
##           SNP      POS Tested_Allele Other_Allele  BETA_COJO
##        <char>    <int>        <char>       <char>      <num>
## 1:  rs5762891 29311706             A            G -0.1286410
## 2: rs10483138 28264377             A            C  0.1406750
## 3:  rs9625551 29140529             A            G  0.1689440
## 4:  rs2413485 38193920             T            C  0.0173536
## 5:  rs6007043 45838646             T            C -0.0213298
```

## The dosage table

For each person and variant: how many copies of the **tested** allele?


``` r
# Turn the stored dosage around when the genotype counts the other allele
dos <- sapply(seq_len(nrow(five)), function(v) {
  g <- G[rows, five$col[v]]
  if (five$direction[v] == 1) g else 2 - g
})
dimnames(dos) <- list(people, five$SNP)
dos
```

```
##         rs5762891 rs10483138 rs9625551 rs2413485 rs6007043
## HG00096         0          2         0         1         2
## NA20847         0          2         0         2         2
## NA18486         1          2         0         2         0
```

## Multiply each dosage by its weight


``` r
w <- five$BETA_COJO                                       # the five weights
contrib <- sweep(dos, 2, w, `*`)                           # dosage x weight, cell by cell
round(contrib, 4)
```

```
##         rs5762891 rs10483138 rs9625551 rs2413485 rs6007043
## HG00096    0.0000     0.2814         0    0.0174   -0.0427
## NA20847    0.0000     0.2814         0    0.0347   -0.0427
## NA18486   -0.1286     0.2814         0    0.0347    0.0000
```

## Add up each row


``` r
round(rowSums(contrib), 4)
```

```
## HG00096 NA20847 NA18486 
##  0.2560  0.2734  0.1874
```

**Worked out in full for the first person (HG00096):**

$$
\text{PRS} = \sum_j \beta_j G_j = (-0.1286 \times 0) + (0.1407 \times 2) + (0.1689 \times 0) + (0.0174 \times 1) + (-0.0213 \times 2) = 0.256
$$

That is all a PRS is. The other two people get 0.2734 and 0.1874.

# Step 3: all usable variants, all 2,504 people

Doing this by hand for 33 variants and 2,504 people would take days. A computer does it as one **matrix multiplication**: the genotype matrix times the vector of weights.


``` r
# Weight for the allele our genotype counts: flip the sign when direction is -1.
# Then add 2 x beta for flipped variants, because 2 - G turns into a constant.
w_counted <- use$BETA_COJO * use$direction
offset    <- sum(use$BETA_COJO[use$direction == -1] * 2)

prs <- big_prodVec(G, w_counted, ind.col = use$col) + offset
summary(prs)
```

```
##      Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
## -0.365083 -0.005083  0.044465  0.035714  0.084887  0.377372
```

``` r
# Check: the first three people match our hand calculation when we use only those five variants
check <- big_prodVec(G, five$BETA_COJO * five$direction, ind.row = rows, ind.col = five$col) +
         sum(five$BETA_COJO[five$direction == -1] * 2)
round(check, 4)
```

```
## [1] 0.2560 0.2734 0.1874
```

The computer gives exactly the same numbers as our hand calculation for the five-variant score. Good: we know what the software is doing.

# Step 4: sum or average?

Some software (PLINK's `--score` by default) divides the sum by the number of alleles counted. The ranking of people does not change, only the scale:

$$
\text{PRS}_{\text{avg}} = \frac{\sum_j \beta_j G_j}{2M}
$$


``` r
prs_avg <- prs / (2 * nrow(use))
round(cor(prs, prs_avg), 3)        # identical ordering of people
```

```
## [1] 1
```

Always say which one you report.

# Step 5: making the number meaningful

A raw score such as 0.062 means nothing on its own. We compare it with a **reference group**. Because the weights came from people of European ancestry, the natural reference here is the 503 Europeans.

## Standardising (z-score)

$$
z_i = \frac{\text{PRS}_i - \text{mean}_{\text{ref}}}{\text{SD}_{\text{ref}}}
$$

## Percentile

The share of the reference group with a lower score.


``` r
eur <- pop$super_pop == "EUR"
m <- mean(prs[eur]); s <- sd(prs[eur])
z   <- (prs - m) / s
pct <- sapply(prs, function(x) mean(prs[eur] < x) * 100)

data.frame(person = people, population = pop$pop[rows],
           raw_prs = round(prs[rows], 3), z = round(z[rows], 2), percentile = round(pct[rows]))
```

```
##    person population raw_prs     z percentile
## 1 HG00096        GBR   0.062  0.53         71
## 2 NA20847        GIH   0.050  0.33         62
## 3 NA18486        YRI   0.010 -0.35         33
```

**By hand for HG00096:** $$z = (0.062 - 0.031) / 0.059 = 0.53$$.


``` r
par(mar = c(5, 5, 3, 1), las = 1)
hist(z[eur], breaks = 30, col = "#0E7C7B", border = "white",
     xlab = "Standardised height PRS (chr22 only, European reference)",
     ylab = "Number of Europeans", main = "Distribution of a real PRS in 503 Europeans")
abline(v = z[rows[1]], col = "#B91C1C", lwd = 3)
text(z[rows[1]], par("usr")[4] * 0.9, people[1], pos = 4, col = "#B91C1C")
```

![plot of chunk fig-dist](figures/ch04-fig-dist-1.png)

The scores form a bell-shaped curve. This is expected: adding up many small independent pieces always gives a bell shape (the central limit theorem).

# A warning before we compare continents


``` r
par(mar = c(5, 5, 3, 1), las = 1)
boxplot(z ~ pop$super_pop, col = c("#D97706", "#9333EA", "#2563EB", "#0E7C7B", "#B91C1C"),
        xlab = "Super-population", ylab = "Standardised height PRS (chr22)",
        main = "The same score in five super-populations")
abline(h = 0, lty = 2)
```

![plot of chunk fig-by-pop](figures/ch04-fig-by-pop-1.png)

The average score differs between continents. **This does not mean these groups differ in height by these amounts.** The weights were estimated in Europeans, allele frequencies and LD differ between populations (Chapter 2), and this score uses only one chromosome. Comparing raw PRS values across ancestries is one of the most common mistakes in the field. Chapter 15 explains why in detail.

# Summary

| Step | What happens | Real result |
|---|---|---|
| Match | Align each weight to the allele our data counts | 33 of 37 variants usable |
| Multiply and add | $$\sum \beta_j G_{ij}$$ | HG00096: 0.256 from 5 variants |
| Matrix form | Genotypes × weights | All 2,504 people at once |
| Standardise | Compare with a reference group | z-scores and percentiles |

**Next chapter:** what a PRS can and cannot tell you.

# References

1. Choi SW, Mak TSH, O'Reilly PF. Tutorial: a guide to performing polygenic risk score analyses. *Nat Protoc.* 2020;15(9):2759-2772.
2. Purcell S, Neale B, Todd-Brown K, et al. PLINK: a tool set for whole-genome association and population-based linkage analyses. *Am J Hum Genet.* 2007;81(3):559-575.
3. Yengo L, et al. Meta-analysis of genome-wide association studies for height and body mass index in ~700,000 individuals of European ancestry. *Hum Mol Genet.* 2018;27(20):3641-3649.
