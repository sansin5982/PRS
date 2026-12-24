---
title: "Chapter 8: Quality Control of the Target Genotypes"
nav_order: 9
---

# Chapter 8: Quality Control of the Target Genotypes

# Why this chapter matters

Chapter 7 checked the weights. Now we check the people and the genotypes we will apply them to. A badly genotyped variant gives wrong dosages; a contaminated DNA sample gives a nonsense score; two relatives counted as independent people make results look more certain than they are. Each check below catches one of these problems.

We use the 1000 Genomes chr22 data (2,504 people). Some checks cannot be done on this data; for those, we explain the step and show the command you would run.

# Step 1: from VCF to PLINK format

**Why:** genotype data usually arrives as a VCF file (Variant Call Format), which is large and slow to read. PRS tools use the compact binary PLINK format (`.bed` genotypes, `.bim` variant list, `.fam` people list).

**How:** we ran PLINK 2 once on the 200 MB chr22 VCF from 1000 Genomes. The command keeps only two-allele SNPs at positions present in the height GWAS:


``` r
# Run once, outside this chapter (needs PLINK 2: https://www.cog-genomics.org/plink/2.0/).
# height_chr22_ranges.txt lists chromosome, start, end and ID of every chr22 variant in the height GWAS.
system(paste(
  "plink2 --vcf ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
  "--snps-only just-acgt",          # single-letter changes only (no insertions/deletions)
  "--max-alleles 2",                # variants with exactly two alleles
  "--extract range height_chr22_ranges.txt",
  "--set-all-var-ids '@:#:$r:$a'",  # name variants chromosome:position:ref:alt
  "--make-bed --out g1000_chr22_height"))
```

PLINK reported **29,745 variants** kept out of about 1.06 million on chr22, for all 2,504 people. These are the files in `../data/`.


``` r
library(bigsnpr); library(data.table)
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds"); G <- obj$genotypes; map <- obj$map
pan <- fread("../data/g1000_population_panel.txt")
pop <- pan[match(obj$fam$sample.ID, pan$sample), ]
dim(G)
```

```
## [1]  2504 29745
```

# Step 2: missing genotypes (call rate)

**Why:** a variant that failed in many people was probably badly measured. A person with many failed variants probably had a poor DNA sample. Typical rules remove variants missing in more than 2% of people, and people missing more than 2% of variants.

$$
\text{call rate} = 1 - \frac{\text{number of missing genotypes}}{\text{number of genotypes expected}}
$$


``` r
counts <- big_counts(G)                                # rows: dosage 0, 1, 2 and NA
missing_per_variant <- counts[4, ] / nrow(G)
c(variants_with_any_missing = sum(missing_per_variant > 0),
  max_missing_rate = max(missing_per_variant))
```

```
## variants_with_any_missing          max_missing_rate 
##                         0                         0
```

**In our data:** no genotype is missing. 1000 Genomes phase 3 genotypes were statistically completed (phased and imputed) by the project, so this check passes trivially. On a real genotyping array you would run:


``` r
system("plink2 --bfile mydata --geno 0.02 --mind 0.02 --make-bed --out mydata_qc")
```

# Step 3: allele frequency within each population

**Why:** very rare variants give noisy scores (Chapter 7). In a multi-ancestry sample, a variant can be common in one population and absent in another, so frequencies should be checked per population.


``` r
groups <- split(seq_len(nrow(G)), pop$super_pop)
af <- sapply(groups, function(r) big_colstats(G, ind.row = r)$sum / (2 * length(r)))
maf <- pmin(af, 1 - af)
rbind(monomorphic = colSums(maf == 0), rare_below_1pct = colSums(maf < 0.01))
```

```
##                  AFR AMR  EAS EUR SAS
## monomorphic       94   4 1793   0  64
## rare_below_1pct 2263 235 4552 107 921
```

These are variants chosen from a **European** GWAS, so almost all vary in Europeans. In East Asians, 1793 of them do not vary at all. Those variants add nothing to East Asians' scores: part of the European score simply does not exist in that population. Chapter 15 returns to this.

# Step 4: Hardy-Weinberg equilibrium, within populations

**Why:** large departures from HWE (Chapter 2) usually mean genotyping errors. A common rule removes variants with an HWE p-value below $$10^{-6}$$.

**A trap:** HWE must be tested **within** one population. Mixing populations with different allele frequencies creates an apparent excess of homozygotes even when every population is perfectly in HWE (the **Wahlund effect**). Our real data shows it clearly.


``` r
hwe_test <- function(g) {
  obs <- tabulate(g + 1, 3); n <- sum(obs); p <- (obs[2] + 2 * obs[3]) / (2 * n)
  exp <- n * c((1 - p)^2, 2 * p * (1 - p), p^2)
  pchisq(sum((obs - exp)^2 / exp), df = 1, lower.tail = FALSE)
}
j <- which(map$physical.pos == 33046536)               # rs4373007, the top chr22 height variant
c(all_2504_people_pooled = hwe_test(G[, j]),
  europeans_only = hwe_test(G[groups$EUR, j]),
  east_asians_only = hwe_test(G[groups$EAS, j]))
```

```
## all_2504_people_pooled         europeans_only       east_asians_only 
##           2.149298e-15           6.719259e-01           2.109989e-02
```

Pooled, this variant fails badly ($$p$$ far below $$10^{-6}$$). Within Europeans and within East Asians it is fine. The "failure" comes only from mixing groups whose allele frequencies differ (0.16 versus 0.67).


``` r
# HWE p-value for every variant, within Europeans
hwe_eur <- apply(G[groups$EUR, ], 2, hwe_test)
c(failing_1e6_in_EUR = sum(hwe_eur < 1e-6, na.rm = TRUE))
```

```
## failing_1e6_in_EUR 
##                  3
```

# Step 5: heterozygosity (DNA quality and inbreeding)

**Why:** a person with far too many heterozygous genotypes (dosage 1) may have a contaminated DNA sample (two people's DNA mixed). Far too few may mean inbreeding or a sample problem. We compute each person's inbreeding coefficient:

$$
F = 1 - \frac{\text{observed heterozygous genotypes}}{\text{expected heterozygous genotypes}}
$$

and flag people more than 3 SD from their population's average.


``` r
F_coef <- numeric(nrow(G))
for (g in names(groups)) {
  r <- groups[[g]]; p <- af[, g]; keep <- p > 0.01 & p < 0.99
  expected_het <- sum(2 * p[keep] * (1 - p[keep]))
  observed_het <- rowSums(G[r, which(keep)] == 1)      # count of dosage-1 genotypes per person
  F_coef[r] <- 1 - observed_het / expected_het
}
z <- ave(F_coef, pop$super_pop, FUN = function(x) (x - mean(x)) / sd(x))
table(super_pop = pop$super_pop, outlier = abs(z) > 3)
```

```
##          outlier
## super_pop FALSE TRUE
##       AFR   651   10
##       AMR   346    1
##       EAS   501    3
##       EUR   499    4
##       SAS   481    8
```


``` r
par(mar = c(5, 5, 3, 1), las = 1)
boxplot(F_coef ~ pop$super_pop, col = c("#D97706", "#9333EA", "#2563EB", "#0E7C7B", "#B91C1C"),
        xlab = "Super-population", ylab = "Inbreeding coefficient F (chr22)",
        main = "Heterozygosity by population")
abline(h = 0, lty = 2)
```

![plot of chunk fig-het](figures/ch08-fig-het-1.png)

Each population has its own typical level, which is why the outlier rule is applied within populations.

# Step 6: relatedness

**Why:** relatives share large stretches of DNA and often their environment too. If relatives are counted as independent people, results look more precise than they are, and if a relative of a target person is in the base GWAS, accuracy is inflated (Chapter 6). The usual rule removes one person from each pair closer than second-degree relatives (KING kinship above 0.0884).

| Relationship | Expected kinship coefficient |
|---|---|
| Same person or identical twins | 0.5 |
| Parent–child or full siblings | 0.25 |
| Second degree (grandparent, half-sibling) | 0.125 |
| Third degree (first cousins) | 0.0625 |
| Unrelated | 0 |

**How:** PLINK 2's KING method, run within each super-population.


``` r
if (nzchar(Sys.which("plink2"))) {
  kin <- do.call(rbind, lapply(names(groups), function(g) {
    writeLines(paste(0, obj$fam$sample.ID[groups[[g]]]), "keep_tmp.txt")
    system(paste("plink2 --bfile ../data/g1000_chr22_height --keep keep_tmp.txt --maf 0.05",
                 "--make-king-table --king-table-filter 0.0884 --out king_tmp > /dev/null 2>&1"))
    k <- if (file.exists("king_tmp.kin0")) fread("king_tmp.kin0") else NULL
    unlink(c("king_tmp.kin0", "keep_tmp.txt"))
    if (!is.null(k) && nrow(k) > 0) cbind(super_pop = g, k) else NULL
  }))
  if (is.null(kin)) "No pairs closer than second-degree relatives" else kin[, .(super_pop, IID1, IID2, KINSHIP)]
} else "PLINK 2 not found: install it to run this step"
```

```
##      super_pop    IID1    IID2   KINSHIP
##         <char>  <char>  <char>     <num>
##   1:       AFR HG02337 HG02054 0.0898095
##   2:       AFR HG02479 HG02429 0.3877410
##   3:       AFR HG02501 HG02332 0.0971551
##   4:       AFR HG02502 HG02334 0.1088930
##   5:       AFR HG03159 HG03115 0.0972791
##  ---                                    
## 376:       SAS NA21142 HG01586 0.0896217
## 377:       SAS NA21142 NA20899 0.0918612
## 378:       SAS NA21143 NA21142 0.1260260
## 379:       SAS NA21144 NA21127 0.0973903
## 380:       SAS NA21144 NA21142 0.0942597
```


``` r
if (exists("kin") && !is.null(kin)) {
  c(pairs_above_second_degree_cutoff = nrow(kin),
    pairs_above_first_degree_cutoff = sum(kin$KINSHIP > 0.177))   # 0.177 = halfway between 0.125 and 0.25
}
```

```
## pairs_above_second_degree_cutoff  pairs_above_first_degree_cutoff 
##                              380                               19
```

One chromosome is far too little DNA to measure relatedness well, so many of these pairs are false alarms: random sharing on chr22 can push kinship over 0.0884 by chance. Pairs with very high values (above about 0.177, the first-degree range) are more likely to be genuine relatives; 1000 Genomes phase 3 is known to contain a small number of related individuals. **In a real study, run this step on genome-wide data**, then remove one person from each related pair. Here we keep all 2,504 people, because our later use of 1000 Genomes is to compare score distributions between populations, not to test associations.

# Step 7: sex check

**Why:** if the sex recorded for a person does not match their genetic sex, the sample may have been swapped with someone else's. Genetic sex is read from the X chromosome.

**In our data:** this step needs X-chromosome genotypes, and we only have chromosome 22. On genome-wide data you would run:


``` r
system("plink --bfile mydata --check-sex --out sexcheck")   # PLINK 1.9; flags PROBLEM rows
```

# Step 8: ancestry, with principal component analysis (PCA)

**Why:** a PRS behaves differently in different ancestries (Chapters 4 and 15), and ancestry differences can also create false associations. PCA summarises each person's genetic background in a few numbers, called principal components (PCs). People with similar ancestry get similar PC values.

Think of describing a city's location with just two numbers, latitude and longitude, instead of a long address. PCA finds the two (or more) "directions" along which people's DNA differs most.

**How:** variants in strong LD would dominate the PCA, so `snp_autoSVD()` first thins them out, then computes the PCs.


``` r
svd <- snp_autoSVD(G, infos.chr = map$chromosome, infos.pos = map$physical.pos, k = 6,
                   thr.r2 = 0.2, ncores = 1, verbose = FALSE)
pcs <- predict(svd)
round(svd$d^2 / sum(svd$d^2) * 100, 1)       # relative size of each of the first 6 PCs (they add up to 100)
```

```
## [1] 55.4 25.7  8.6  7.1  1.7  1.6
```


``` r
cols <- c(AFR = "#D97706", AMR = "#9333EA", EAS = "#2563EB", EUR = "#0E7C7B", SAS = "#B91C1C")
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), las = 1)
plot(pcs[, 1], pcs[, 2], pch = 20, cex = 0.6, col = cols[pop$super_pop], xlab = "PC1", ylab = "PC2",
     main = "Ancestry from chr22 alone: PC1 vs PC2")
legend("topright", names(cols), col = cols, pch = 20, bty = "n", cex = 0.8)
plot(pcs[, 3], pcs[, 4], pch = 20, cex = 0.6, col = cols[pop$super_pop], xlab = "PC3", ylab = "PC4",
     main = "PC3 vs PC4")
```

![plot of chunk fig-pca](figures/ch08-fig-pca-1.png)

Even from one chromosome, the five continental groups separate clearly. Real studies use genome-wide data and then include the first PCs as covariates when testing a PRS (Chapter 16).

## A closer look at South Asian populations


``` r
sas <- which(pop$super_pop == "SAS")
sas_cols <- c(BEB = "#B91C1C", GIH = "#2563EB", ITU = "#0E7C7B", PJL = "#D97706", STU = "#9333EA")
par(mar = c(5, 5, 3, 1), las = 1)
plot(pcs[sas, 1], pcs[sas, 2], pch = 20, col = sas_cols[pop$pop[sas]], xlab = "PC1", ylab = "PC2",
     main = "South Asian samples in 1000 Genomes (chr22)")
legend("topright", c("BEB Bengali (Bangladesh)", "GIH Gujarati (in Houston)", "ITU Telugu (in UK)",
                     "PJL Punjabi (Lahore)", "STU Sri Lankan Tamil (in UK)"),
       col = sas_cols, pch = 20, bty = "n", cex = 0.8)
```

![plot of chunk fig-sas](figures/ch08-fig-sas-1.png)

The South Asian groups overlap a lot on chr22 alone, with some spread along the axes. Within South Asia there is real genetic structure, which genome-wide data shows more clearly.

# Summary

| Step | Why | Our data |
|---|---|---|
| VCF to PLINK | Fast, compact format | 29,745 variants, 2,504 people |
| Missingness | Failed variants or samples | None (completed genotypes) |
| MAF per population | Rare variants are noisy | 1793 variants absent in East Asians |
| HWE within populations | Genotyping errors | Pooled test fails from mixing (Wahlund effect) |
| Heterozygosity | Contamination or inbreeding | Checked within each population |
| Relatedness | Relatives are not independent | KING within populations |
| Sex check | Sample swaps | Needs chromosome X: command shown |
| PCA | Ancestry | Five continental groups separate |

# References

1. Anderson CA, Pettersson FH, Clarke GM, et al. Data quality control in genetic case-control association studies. *Nat Protoc.* 2010;5(9):1564-1573.
2. Manichaikul A, Mychaleckyj JC, Rich SS, et al. Robust relationship inference in genome-wide association studies. *Bioinformatics.* 2010;26(22):2867-2873.
3. Chang CC, Chow CC, Tellier LC, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. *GigaScience.* 2015;4:7.
4. Privé F, Luu K, Blum MGB, McGrath JJ, Vilhjálmsson BJ. Efficient toolkit implementing best practices for principal component analysis of population genetic data. *Bioinformatics.* 2020;36(16):4449-4457.
5. The 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature.* 2015;526(7571):68-74.
