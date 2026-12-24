---
title: "Chapter 10: Method 1: Applying a Published Score"
nav_order: 11
---

# Chapter 10: Method 1: Applying a Published Score

# Why this method exists

Running a GWAS and building a score needs very large datasets. Often someone has already done that work and published the final list of variants and weights. Using that list directly is the simplest PRS method of all: **no GWAS, no tuning, just match and add.**

Think of a recipe published in a cookbook. You do not invent the recipe; you buy the ingredients listed and follow the quantities. Your only job is to read the list correctly and measure accurately.

## Where published scores live: the PGS Catalog

The **PGS Catalog** (www.pgscatalog.org) collects published scores. Each has an ID (for example, PGS000001), a scoring file with variants and weights, the genome build, the ancestry of the GWAS behind it, and how well it performed. Always report the PGS ID you used, so others can repeat your work.

| Step | What you do |
|---|---|
| 1 | Find a score for your trait; read its paper, ancestry and build |
| 2 | Download the scoring file (variant, effect allele, weight) |
| 3 | Harmonise it with your genotypes (Chapter 9) |
| 4 | Multiply and add (Chapter 4), with software or by hand |
| 5 | Report how many variants of the original score you could use |

Our published score is the list of **3,290 independent height variants with their joint (COJO) weights** from Yengo et al. (2018). We use the 37 on chromosome 22.


``` r
library(bigsnpr); library(data.table)
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds"); G <- obj$genotypes; map <- obj$map
pan <- fread("../data/g1000_population_panel.txt")
pop <- pan[match(obj$fam$sample.ID, pan$sample), ]
score_file <- fread("../data/height_top3290_cojo.txt.gz")[CHR == 22]
score_file[, .(SNP, POS, Tested_Allele, Other_Allele, BETA, BETA_COJO)][1:5]
```

```
##           SNP      POS Tested_Allele Other_Allele    BETA  BETA_COJO
##        <char>    <int>        <char>       <char>   <num>      <num>
## 1: rs10483138 28264377             A            C  0.0153  0.1406750
## 2: rs10483213 42339525             A            G -0.0238 -0.0238829
## 3:    rs13268 45996298             A            G -0.0235 -0.0342977
## 4:   rs136029 46236425             A            G  0.0168  0.0166313
## 5:   rs138351 41262852             T            C  0.0053  0.0118945
```

# Step 3: harmonise


``` r
sumstats <- data.frame(chr = 22, pos = score_file$POS, rsid = score_file$SNP,
                       a0 = score_file$Other_Allele, a1 = score_file$Tested_Allele,
                       beta = score_file$BETA_COJO, beta_marginal = score_file$BETA)
info <- setNames(map[, c("chromosome", "physical.pos", "allele1", "allele2")], c("chr", "pos", "a1", "a0"))
sc <- snp_match(sumstats, info)
```


``` r
# snp_match flips 'beta' when it swaps alleles; flip the marginal beta the same way
flip <- sign(sc$beta) != sign(sumstats$beta[match(sc$pos, sumstats$pos)])
sc$beta_marginal <- ifelse(flip, -sc$beta_marginal, sc$beta_marginal)
c(variants_in_score = nrow(score_file), usable = nrow(sc))
```

```
## variants_in_score            usable 
##                37                33
```

33 of 37 variants are usable; 4 are ambiguous (A/T or C/G) and were dropped. Always report this coverage: a score using 89% of its variants is not exactly the published score.

# Step 4a: calculate in R


``` r
prs_cojo <- big_prodVec(G, sc$beta, ind.col = sc$`_NUM_ID_`)
summary(prs_cojo)
```

```
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
## -0.2377  0.1223  0.1718  0.1631  0.2122  0.5047
```

# Step 4b: calculate with PLINK

PLINK is the most widely used tool for this step. It needs a three-column scoring file: variant ID, the allele the weight refers to, and the weight.


``` r
# Our genotype IDs look like 22:33046536:C:G. The weight now refers to the counted allele (allele1).
score_tab <- data.frame(ID = map$marker.ID[sc$`_NUM_ID_`], A1 = map$allele1[sc$`_NUM_ID_`], BETA = sc$beta)
fwrite(score_tab, "height_chr22_score.txt", sep = "\t")

if (nzchar(Sys.which("plink2"))) {
  system(paste("plink2 --bfile ../data/g1000_chr22_height --score height_chr22_score.txt 1 2 3",
               "header cols=+scoresums --out height_chr22_plink > /dev/null 2>&1"))
  plink_out <- fread("height_chr22_plink.sscore")
  head(plink_out, 3)
  # PLINK's SCORE1_SUM column is the plain sum; it should equal our R score
  round(cor(plink_out$SCORE1_SUM, prs_cojo), 6)
}
```

```
## [1] 1
```

PLINK reports both the sum (`SCORE1_SUM`) and the average per allele (`SCORE1_AVG`, Chapter 4). The sum agrees exactly with our R calculation.

# Which weights? BETA or BETA_COJO

Chapter 3 showed that the file has two effect columns. Which one should a score use?

- `BETA_COJO` is each variant's effect **given the other selected variants**. Since all 3,290 variants are used together, this is the right weight for this score.
- `BETA` is each variant's effect **alone**. Using it here would double-count signals shared between nearby variants.

## Worked by hand for one person


``` r
i <- match("NA20847", obj$fam$sample.ID)             # a Gujarati woman (GIH), from Chapter 4
d <- G[i, sc$`_NUM_ID_`]                              # her dosages of the counted alleles
tab <- data.frame(rsid = sc$rsid, dosage = d, beta_cojo = round(sc$beta, 4), beta_marginal = round(sc$beta_marginal, 4))
head(tab[tab$dosage > 0, ], 6)
```

```
##        rsid dosage beta_cojo beta_marginal
## 1 rs2051670      2    0.0111        0.0098
## 2 rs1633445      1   -0.0102       -0.0101
## 3  rs743409      2    0.0096        0.0099
## 4 rs2000469      1    0.0086        0.0080
## 8 rs5997579      2    0.0185        0.0157
## 9 rs4820044      2    0.0191        0.0149
```

``` r
c(score_with_BETA_COJO = sum(d * sc$beta), score_with_BETA = sum(d * sc$beta_marginal))
```

```
## score_with_BETA_COJO      score_with_BETA 
##            0.1774377            0.1722000
```

## Across everyone


``` r
prs_marg <- big_prodVec(G, sc$beta_marginal, ind.col = sc$`_NUM_ID_`)
eur <- pop$super_pop == "EUR"
round(c(correlation_in_EUR = cor(prs_cojo[eur], prs_marg[eur])), 3)
```

```
## correlation_in_EUR 
##              0.836
```


``` r
par(mar = c(5, 5, 3, 1), las = 1)
plot(scale(prs_marg[eur]), scale(prs_cojo[eur]), pch = 20, col = adjustcolor("#0E7C7B", 0.5),
     xlab = "Score with marginal BETA (standardised)", ylab = "Score with joint BETA_COJO (standardised)",
     main = "Same variants, two kinds of weight (503 Europeans)")
abline(0, 1, lty = 2)
```

![plot of chunk fig-betas](figures/ch10-fig-betas-1.png)

The two versions rank people similarly (correlation 0.84) but not identically. With measured height we would expect the COJO version to predict better, because it does not double-count. This is the same reasoning that leads to the methods in Chapters 12–14.

# The published score across populations


``` r
z <- (prs_cojo - mean(prs_cojo[eur])) / sd(prs_cojo[eur])     # European reference
round(tapply(z, pop$super_pop, mean), 2)
```

```
##   AFR   AMR   EAS   EUR   SAS 
## -0.11  0.18  0.09  0.00  0.35
```

``` r
sas <- pop$super_pop == "SAS"
round(tapply(z[sas], pop$pop[sas], mean), 2)
```

```
##  BEB  GIH  ITU  PJL  STU 
## 0.15 0.58 0.24 0.18 0.55
```


``` r
ord <- c("GBR", "CEU", "FIN", "IBS", "TSI", "BEB", "GIH", "ITU", "PJL", "STU", "CHB", "CHS", "CDX", "JPT", "KHV",
         "YRI", "LWK", "GWD", "MSL", "ESN", "ASW", "ACB", "MXL", "PUR", "CLM", "PEL")
sp_col <- c(EUR = "#0E7C7B", SAS = "#B91C1C", EAS = "#2563EB", AFR = "#D97706", AMR = "#9333EA")
f <- factor(pop$pop, levels = ord)
par(mar = c(6, 5, 3, 1), las = 2)
boxplot(z ~ f, col = sp_col[pan$super_pop[match(ord, pan$pop)]], outline = FALSE, ylab = "Standardised score",
        xlab = "", main = "Published chr22 height score in 26 populations (European reference)")
abline(h = 0, lty = 2)
legend("topright", names(sp_col), fill = sp_col, bty = "n", cex = 0.8, horiz = TRUE)
```

![plot of chunk fig-pop](figures/ch10-fig-pop-1.png)

Again: the averages differ between populations, but this is **not** evidence of height differences. Chapter 15 shows why, using these same people.

# Strengths and weaknesses

| Strengths | Weaknesses |
|---|---|
| Simplest method; no GWAS or tuning needed | Fixed to the original study's ancestry and build |
| Comparable across studies when the same PGS ID is used | Some variants may be missing or ambiguous in your data |
| Weights already validated by the authors | Cannot be improved for your population without new data |

# References

1. Lambert SA, Gil L, Jupp S, et al. The Polygenic Score Catalog as an open database for reproducibility and systematic evaluation. *Nat Genet.* 2021;53(4):420-425.
2. Yengo L, et al. Meta-analysis of genome-wide association studies for height and body mass index in ~700,000 individuals of European ancestry. *Hum Mol Genet.* 2018;27(20):3641-3649.
3. Chang CC, Chow CC, Tellier LC, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience.* 2015;4:7.
