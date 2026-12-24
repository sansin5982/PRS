---
title: "Chapter 7: Quality Control of the Base GWAS"
nav_order: 8
---

# Chapter 7: Quality Control of the Base GWAS

# Why this chapter matters

Every weight in a PRS comes from the base GWAS. If a weight is wrong because of a typing error, a mislabelled allele, a tiny sample or a poorly measured variant, it goes straight into everyone's score. Cooking with spoiled ingredients ruins the dish however good the recipe. Quality control (QC) checks the ingredients first.

We apply each standard check, in order, to the real chr22 height GWAS, and count what each one removes.


``` r
library(data.table)
ss <- fread("../data/height_gwas_chr22.txt.gz")
n_start <- nrow(ss)
n_start
```

```
## [1] 29924
```

# Check 1: is the trait heritable enough?

**Why:** if common variants explain almost none of a trait's variation, a PRS cannot work, however good the method. The usual rule of thumb is a SNP heritability above 0.05.

**How:** LD score regression (LDSC) estimates heritability from summary statistics alone. Its idea is simple: variants that are in LD with many other variants (high **LD score**) pick up more of the polygenic signal, so their test statistics ($$\chi^2 = z^2$$) should be higher on average:

$$
E[\chi^2_j] = 1 + \frac{N \, h^2}{M} \, \ell_j
$$

where $$\ell_j$$ is variant $$j$$'s LD score (the sum of its $$r^2$$ with all neighbours). The slope of $$\chi^2$$ against LD score gives $$h^2$$.

We estimate it for chromosome 22 only, using the 503 Europeans of 1000 Genomes to compute LD scores.


``` r
library(bigsnpr)
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds"); G <- obj$genotypes; map <- obj$map
pan <- fread("../data/g1000_population_panel.txt")
eur <- which(pan$super_pop[match(obj$fam$sample.ID, pan$sample)] == "EUR")

# Match GWAS variants to the genotype data (alleles in either order; ambiguous removed)
sumstats <- data.frame(chr = ss$CHR, pos = ss$POS, a0 = ss$Other_Allele, a1 = ss$Tested_Allele,
                       beta = ss$BETA, beta_se = ss$SE, n_eff = ss$N, p = ss$P)
info <- setNames(map[, c("chromosome", "physical.pos", "allele1", "allele2")], c("chr", "pos", "a1", "a0"))
m <- snp_match(sumstats, info)

# LD score of each variant: sum of r-squared with neighbours within 1 Mb, in Europeans
ld <- snp_ld_scores(G, ind.row = eur, ind.col = m$`_NUM_ID_`, size = 1000,
                    infos.pos = map$physical.pos[m$`_NUM_ID_`], ncores = 1)

# LD score regression: chi-square = (beta / SE)^2
ldsc <- snp_ldsc(ld, length(ld), chi2 = (m$beta / m$beta_se)^2, sample_size = m$n_eff, blocks = NULL)
round(ldsc, 4)
```

```
##    int     h2 
## 1.4870 0.0048
```


``` r
chi2 <- (m$beta / m$beta_se)^2
bins <- cut(ld, quantile(ld, 0:20 / 20), include.lowest = TRUE)
par(mar = c(5, 5, 3, 1), las = 1)
plot(tapply(ld, bins, mean), tapply(chi2, bins, mean), pch = 19, col = "#0E7C7B", cex = 1.4,
     xlab = "LD score (average within bin)", ylab = expression("Average " * chi^2),
     main = "Variants with more LD carry more height signal (chr22)")
```

![plot of chunk fig-ldsc](figures/ch07-fig-ldsc-1.png)

The heritability carried by chromosome 22 alone is about **0.005**. Chromosome 22 holds only about 1.5% of the genome, so a small number is expected; summed over all chromosomes, height is one of the most heritable human traits, so this check passes.

The **intercept** is meant to capture inflation from things other than polygenic signal, such as population structure, and is ideally close to 1. Here it is 1.49. Do not read too much into that: with one chromosome and only 503 reference people, LDSC cannot separate intercept from slope precisely, and in very large GWAS part of the intercept reflects real signal. In real work, run LDSC genome-wide, with the precomputed European LD scores the LDSC authors provide.

# Check 2: which allele is the effect allele?

**Why:** if we take the wrong allele, every weight changes sign, and the score is turned upside down.

**How:** read the README. Here it states that `Tested_Allele` is the allele corresponding to `BETA`. We also check that the frequency column refers to the same allele, by comparing it with European frequencies in 1000 Genomes.


``` r
# Frequency, in 1000 Genomes Europeans, of the allele that the genotype file counts
af_counted <- big_colstats(G, ind.row = eur, ind.col = m$`_NUM_ID_`)$sum / (2 * length(eur))

# snp_match() turned some variants around (it flips the sign of beta when it does).
# For those, the GWAS tested allele is the OTHER allele, so its frequency is 1 - af_counted.
reversed <- sign(m$beta) != sign(sumstats$beta[match(m$pos, sumstats$pos)])
af_1kg   <- ifelse(reversed, 1 - af_counted, af_counted)      # 1000G frequency of the tested allele
af_gwas  <- ss$Freq_Tested_Allele_in_HRS[match(m$pos, ss$POS)]
round(cor(af_gwas, af_1kg), 3)
```

```
## [1] 0.989
```


``` r
par(mar = c(5, 5, 3, 1), las = 1)
plot(af_1kg, af_gwas, pch = 20, cex = 0.3, col = adjustcolor("#2563EB", 0.3),
     xlab = "Allele frequency in 1000 Genomes Europeans", ylab = "Tested allele frequency in the GWAS (HRS)",
     main = "Frequencies agree: we have the right allele")
abline(0, 1, col = "#B91C1C", lwd = 2)
```

![plot of chunk fig-freq](figures/ch07-fig-freq-1.png)

The points lie along the diagonal, so the frequencies refer to the same allele. If they lay on the opposite diagonal (from top-left to bottom-right), the allele labels would be swapped.

# Check 3: file integrity

**Why:** downloads can be cut short, and files can contain duplicated rows or missing values.


``` r
c(duplicated_ids = sum(duplicated(ss$SNP)),
  duplicated_positions = sum(duplicated(ss$POS)),
  missing_values = sum(!complete.cases(ss)),
  zero_or_negative_se = sum(ss$SE <= 0),
  p_outside_0_1 = sum(ss$P < 0 | ss$P > 1))
```

```
##       duplicated_ids duplicated_positions       missing_values 
##                    0                    0                    0 
##  zero_or_negative_se        p_outside_0_1 
##                    0                    0
```


``` r
# Remove any variant whose ID or position appears more than once (we cannot tell which row is right)
keep <- !(ss$SNP %in% ss$SNP[duplicated(ss$SNP)]) & !(ss$POS %in% ss$POS[duplicated(ss$POS)])
ss <- ss[keep]
n_after_dup <- nrow(ss)
```

# Check 4: remove rare variants (MAF filter)

**Why:** effects of rare variants are estimated from few carriers, so they are noisy. A rare variant with a large noisy weight can dominate a few people's scores. A common rule is to keep variants with **minor allele frequency (MAF) at least 0.01**.

$$
\text{MAF} = \min(p, 1 - p)
$$


``` r
maf <- pmin(ss$Freq_Tested_Allele_in_HRS, 1 - ss$Freq_Tested_Allele_in_HRS)
table(MAF_at_least_0.01 = maf >= 0.01)
```

```
## MAF_at_least_0.01
## FALSE  TRUE 
##     3 29921
```

``` r
ss <- ss[maf >= 0.01]
n_after_maf <- nrow(ss)
```

# Check 5: imputation quality (INFO score)

**Why:** most GWAS variants are not measured directly but **imputed**: guessed from nearby measured variants. A poorly imputed variant has an unreliable effect. The usual rule keeps variants with an INFO score of at least 0.8.

**In our data:** the height file has no INFO column, so we cannot apply this check here. When your GWAS file has one, filter it with `ss <- ss[INFO >= 0.8]`. The next check (sample size) partly catches the same problem, because poorly imputed variants are often dropped by some cohorts.

# Check 6: sample size per variant

**Why:** a variant tested in far fewer people than the rest was missing from some cohorts, often because of poor quality there. A common rule removes variants with $$N$$ below about two-thirds of the largest $$N$$.


``` r
n_cut <- 0.67 * max(ss$N)
c(max_N = max(ss$N), cut_off = round(n_cut), removed = sum(ss$N < n_cut))
```

```
##   max_N cut_off removed 
##  709675  475482       0
```

``` r
ss <- ss[N >= n_cut]
n_after_n <- nrow(ss)
```

# Check 7: ambiguous (A/T and C/G) variants

**Why:** for these variants, the two alleles are each other's complement on the opposite DNA strand, so we cannot tell from the letters alone whether two files used the same strand (Chapter 9 explains this fully). The safe default is to remove them.


``` r
ambiguous <- paste0(ss$Tested_Allele, ss$Other_Allele) %in% c("AT", "TA", "CG", "GC")
sum(ambiguous)
```

```
## [1] 4244
```

``` r
ss <- ss[!ambiguous]
n_after_amb <- nrow(ss)
```

# Check 8: are the standard errors consistent with N and allele frequency?

**Why:** for a trait in SD units, the standard error of a variant's effect is predictable from its frequency $$p$$ and sample size $$N$$:

$$
SE_{\text{expected}} \approx \frac{1}{\sqrt{2 \, p (1-p) \, N}}
$$

Variants whose reported SE is far from this value often have wrong $$N$$, wrong frequency or another problem (Privé et al. 2022).

**By hand for rs9997** ($$p = 0.651$$, $$N = 705{,}184$$):

$$
SE_{\text{expected}} = \frac{1}{\sqrt{2 \times 0.651 \times 0.349 \times 705{,}184}} = 0.00177
$$

The file reports 0.0015, a ratio of $$0.0015 / 0.00177 = 0.85$$.


``` r
p <- ss$Freq_Tested_Allele_in_HRS
ratio <- ss$SE / (1 / sqrt(2 * p * (1 - p) * ss$N))
summary(ratio)
```

```
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.6053  0.8567  0.8721  0.8721  0.8857  3.1969
```

Almost every variant has a ratio near 0.87, not 1. A shift shared by all variants just means the trait's scale is not exactly 1 SD as the formula assumes (for example, because each cohort standardised height slightly differently). What matters is a variant that differs from **the others**, so we compare each ratio with the typical (median) ratio:


``` r
relative <- ratio / median(ratio)
bad_se <- relative < 0.7 | relative > 1.5   # more than 30% below or 50% above the typical variant
sum(bad_se)
```

```
## [1] 12
```

``` r
ss <- ss[!bad_se]
n_after_se <- nrow(ss)
```


``` r
par(mar = c(5, 5, 3, 1), las = 1)
hist(relative, breaks = 80, col = "#0E7C7B", border = "white", xlim = c(0.5, 2),
     xlab = "SE ratio, relative to the typical variant", main = "Standard errors agree with N and frequency")
abline(v = c(0.7, 1.5), col = "#B91C1C", lty = 2, lwd = 2)
```

![plot of chunk fig-se](figures/ch07-fig-se-1.png)

# What each check removed


``` r
qc <- data.frame(
  step = c("Start (chr22)", "Duplicates removed", "MAF >= 0.01", "N >= 0.67 x max", "Ambiguous removed", "SE consistent"),
  variants_left = c(n_start, n_after_dup, n_after_maf, n_after_n, n_after_amb, n_after_se))
qc$removed <- c(NA, -diff(qc$variants_left))
qc
```

```
##                 step variants_left removed
## 1      Start (chr22)         29924      NA
## 2 Duplicates removed         29924       0
## 3        MAF >= 0.01         29921       3
## 4    N >= 0.67 x max         29921       0
## 5  Ambiguous removed         25677    4244
## 6      SE consistent         25665      12
```

``` r
# Save the cleaned file for Part III
fwrite(ss, "../data/height_gwas_chr22_qc.txt.gz", sep = "\t")
```

We kept **25,665** of 29,924 variants (86%). The biggest loss was the ambiguous variants, which Chapter 9 shows can sometimes be rescued.

# Summary

| Check | Why | Removed here |
|---|---|---|
| Heritability | No signal, no PRS | chr22 $$h^2 \approx$$ 0.005: passes (one chromosome) |
| Effect allele | Wrong allele flips every weight | Frequencies agree |
| Integrity | Broken or duplicated rows | 0 |
| MAF | Rare variants are noisy | 3 |
| INFO | Poorly imputed variants | Not available in this file |
| N | Variants missing from many cohorts | 0 |
| Ambiguous | Strand cannot be determined | 4244 |
| SE check | Inconsistent statistics | 12 |

# References

1. Choi SW, Mak TSH, O'Reilly PF. Tutorial: a guide to performing polygenic risk score analyses. *Nat Protoc.* 2020;15(9):2759-2772.
2. Bulik-Sullivan BK, Loh PR, Finucane HK, et al. LD Score regression distinguishes confounding from polygenicity in genome-wide association studies. *Nat Genet.* 2015;47(3):291-295.
3. Privé F, Arbel J, Aschard H, Vilhjálmsson BJ. Identifying and correcting for misspecifications in GWAS summary statistics and polygenic scores. *HGG Adv.* 2022;3(4):100136.
4. Winkler TW, Day FR, Croteau-Chonka DC, et al. Quality control and conduct of genome-wide association meta-analyses. *Nat Protoc.* 2014;9(5):1192-1212.
