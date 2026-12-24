---
title: "Chapter 9: Harmonising the GWAS and the Genotypes"
nav_order: 10
---

# Chapter 9: Harmonising the GWAS and the Genotypes

# Why this chapter matters

The GWAS says "each copy of allele **C** adds 0.03 SD". Our genotype file counts copies of some allele at the same position. If the two files are not talking about the same allele, the weight is applied the wrong way round, and that variant pushes the score in the wrong direction. **Harmonisation** makes sure that, for every variant, the weight and the dosage refer to the same allele.

Think of two shops pricing the same product, one in rupees and one in dollars. Before comparing, you must convert to one currency. Harmonisation converts both files to the same "allele currency".


``` r
library(bigsnpr); library(data.table)
if (!file.exists("g1000_chr22_height.rds")) {
  invisible(snp_readBed("../data/g1000_chr22_height.bed", backingfile = "g1000_chr22_height"))
}
obj <- snp_attach("g1000_chr22_height.rds"); G <- obj$genotypes; map <- obj$map
pan <- fread("../data/g1000_population_panel.txt")
eur <- which(pan$super_pop[match(obj$fam$sample.ID, pan$sample)] == "EUR")
ss  <- fread("../data/height_gwas_chr22.txt.gz")         # all chr22 GWAS variants, before QC
```

# The possible situations

DNA has two strands, and each letter pairs with its complement: **A with T, C with G**. A variant reported as A/G on one strand is T/C on the other. So when we compare a GWAS variant with a genotype-file variant at the same position, five things can happen:

| Situation | GWAS (tested/other) | Genotype file (counted/other) | What to do |
|---|---|---|---|
| **Exact match** | A / G | A / G | Use as is |
| **Swapped (reversed)** | A / G | G / A | Use, but flip the sign of beta (or use 2 − dosage) |
| **Strand flip** | A / G | T / C | Complement the letters, then treat as a match |
| **Strand flip and swapped** | A / G | C / T | Complement, then flip the sign |
| **Ambiguous** | A / T or C / G | A / T or C / G | The complement is the same pair: cannot tell. Remove, or rescue by frequency |
| **Mismatch** | A / G | A / C | Different variants at the same position: remove |

# Classifying every chr22 variant


``` r
comp <- c(A = "T", T = "A", C = "G", G = "C")              # complement of each letter
pos_match <- match(ss$POS, map$physical.pos)

classify <- function(t, o, c1, c2) {                      # tested, other, counted, other-in-genotype
  if (is.na(c1)) return("missing in genotypes")
  if (paste0(t, o) %in% c("AT", "TA", "CG", "GC")) return("ambiguous")
  if (t == c1 && o == c2) return("exact match")
  if (t == c2 && o == c1) return("swapped")
  if (comp[t] == c1 && comp[o] == c2) return("strand flip")
  if (comp[t] == c2 && comp[o] == c1) return("strand flip and swapped")
  "mismatch"
}
ss$situation <- mapply(classify, ss$Tested_Allele, ss$Other_Allele,
                       map$allele1[pos_match], map$allele2[pos_match])
sort(table(ss$situation), decreasing = TRUE)
```

```
## 
##          exact match              swapped            ambiguous 
##                13810                11745                 4190 
## missing in genotypes 
##                  179
```

## Real examples of each situation found


``` r
ex <- ss[, .SD[1], by = situation][, .(situation, SNP, POS, Tested_Allele, Other_Allele)]
ex$genotype_counted <- map$allele1[match(ex$POS, map$physical.pos)]
ex$genotype_other   <- map$allele2[match(ex$POS, map$physical.pos)]
ex
```

```
##               situation       SNP      POS Tested_Allele Other_Allele
##                  <char>    <char>    <int>        <char>       <char>
## 1:            ambiguous rs1000112 28273339             C            G
## 2:          exact match rs1000427 36890105             A            G
## 3:              swapped rs1000815 26831077             A            G
## 4: missing in genotypes rs1003083 43858978             A            T
##    genotype_counted genotype_other
##              <char>         <char>
## 1:                C              G
## 2:                A              G
## 3:                G              A
## 4:             <NA>           <NA>
```

**Swapped**, worked through: suppose the GWAS says each copy of allele A adds $$\beta = 0.01$$, but our genotype file counts allele G. A person with dosage $$G_{\text{file}} = 2$$ (two G) has $$2 - 2 = 0$$ copies of A. So their contribution is:

$$
\beta \times (2 - G_{\text{file}}) = 0.01 \times 0 = 0
$$

and equivalently, $$-\beta \times G_{\text{file}} + 2\beta = -0.02 + 0.02 = 0$$. Flipping the sign of beta and adding a constant gives the same answer; the constant is the same for everyone, so it does not change anyone's rank.

**Strand flips:** our data has 0 of them, because both the height GWAS and 1000 Genomes report alleles on the same (forward) strand. Data from older genotyping arrays often use other strand conventions, and then flips are common. The rule is the same: complement the letters, then match.

# Ambiguous variants: why they are a problem, and a rescue

For an A/T variant, the complement of A/T is T/A, the same pair. So we cannot tell a strand flip from a swap. If we guess wrongly, the weight goes the wrong way.

## Rescue by allele frequency

If the variant is clearly not near 50% frequency, frequency tells us which allele is which. Take the strongest height signal on chr22, **rs4373007** (C/G):


``` r
x <- ss[SNP == "rs4373007", .(SNP, POS, Tested_Allele, Other_Allele, Freq_Tested_Allele_in_HRS, BETA)]
x
```

```
##          SNP      POS Tested_Allele Other_Allele Freq_Tested_Allele_in_HRS
##       <char>    <int>        <char>       <char>                     <num>
## 1: rs4373007 33046536             C            G                    0.8346
##      BETA
##     <num>
## 1: 0.0297
```

``` r
j <- match(x$POS, map$physical.pos)
c(genotype_counted_allele = map$allele1[j],
  freq_counted_in_1000G_EUR = round(mean(G[eur, j]) / 2, 3))
```

```
##   genotype_counted_allele freq_counted_in_1000G_EUR 
##                       "G"                   "0.156"
```

In the GWAS, the tested allele C has frequency 0.8346. In 1000 Genomes Europeans, the counted allele G has frequency 0.156, so the other allele C has frequency 0.844. That matches C's frequency in the GWAS. So the files agree when we read the genotype file's C as the GWAS's C: this variant is **swapped**, on the same strand.

This works only when the frequency is far from 0.5. At 50%, both alleles look the same. A common rule rescues ambiguous variants with MAF below about 0.4 whose frequencies agree within 0.1 or so.


``` r
amb <- ss[situation == "ambiguous" & !is.na(pos_match)]
jj <- match(amb$POS, map$physical.pos)
f_counted <- big_colstats(G, ind.row = eur, ind.col = jj)$sum / (2 * length(eur))
f_gwas <- amb$Freq_Tested_Allele_in_HRS
maf_gwas <- pmin(f_gwas, 1 - f_gwas)

same_allele <- abs(f_gwas - f_counted) < 0.1 & maf_gwas < 0.4         # tested = counted
swapped     <- abs(f_gwas - (1 - f_counted)) < 0.1 & maf_gwas < 0.4   # tested = other
c(ambiguous = nrow(amb), rescued_as_same = sum(same_allele), rescued_as_swapped = sum(swapped),
  still_unclear = sum(!same_allele & !swapped))
```

```
##          ambiguous    rescued_as_same rescued_as_swapped      still_unclear 
##               4190               1766               1772                652
```

About 84% of the ambiguous variants can be rescued this way. Many pipelines simply drop all of them, which is safe but throws away information, including here the strongest chr22 height signal. In Part III we use the safe default (drop), and mention where a rescue would help.

# Genome build: are the positions on the same map?

**Why:** the human reference genome has been updated over the years. The same variant has different positions in **hg19 (GRCh37)** and **hg38 (GRCh38)**. Matching by position across builds gives wrong matches or no matches.

**How to check:** read both files' documentation, then confirm with the data. If most variants match by position *and* alleles, the builds agree.


``` r
matched <- !is.na(pos_match)
alleles_ok <- ss$situation %in% c("exact match", "swapped", "strand flip", "strand flip and swapped", "ambiguous")
round(c(positions_found = mean(matched), positions_and_alleles_agree = mean(alleles_ok)) * 100, 1)
```

```
##             positions_found positions_and_alleles_agree 
##                        99.4                        99.4
```

Almost every GWAS position is found in the genotype file with compatible alleles, which confirms what the README says: both use hg19. If the builds differed, you would convert one file with a "liftOver" tool:


``` r
# Converting hg38 positions to hg19 with the UCSC chain file (Bioconductor package rtracklayer).
library(rtracklayer)
chain <- import.chain("hg38ToHg19.over.chain")             # from hgdownload.soe.ucsc.edu
gr    <- GRanges(seqnames = "chr22", ranges = IRanges(start = ss$POS, width = 1))
hg19  <- liftOver(gr, chain)
```

# Variants missing from the target

Some GWAS variants are not in the genotype data. There are three choices:

| Option | When to use |
|---|---|
| Drop the variant | Simplest; fine when few are missing |
| Use a proxy variant in high LD ($$r^2 > 0.8$$) | When an important variant is missing |
| Fill in the expected dosage $$2 \times$$ allele frequency | When only a few people lack it (Chapter 5 used this for the asthma data) |

# The final harmonised set, in one step

`bigsnpr::snp_match()` does everything above in one call: it matches by position, handles swaps and strand flips, and (by default) removes ambiguous variants. Using the QC'd GWAS from Chapter 7:


``` r
qc <- fread("../data/height_gwas_chr22_qc.txt.gz")
sumstats <- data.frame(chr = qc$CHR, pos = qc$POS, rsid = qc$SNP, a0 = qc$Other_Allele, a1 = qc$Tested_Allele,
                       beta = qc$BETA, beta_se = qc$SE, p = qc$P, n_eff = qc$N)
info <- setNames(map[, c("chromosome", "physical.pos", "allele1", "allele2")], c("chr", "pos", "a1", "a0"))
harmonised <- snp_match(sumstats, info, strand_flip = TRUE)
nrow(harmonised)
```

```
## [1] 25541
```

``` r
head(harmonised[, c("rsid", "pos", "a0", "a1", "beta", "p", "_NUM_ID_")], 3)
```

```
##        rsid      pos a0 a1    beta    p _NUM_ID_
## 1 rs5746647 17057138  G  T  0.0004 0.92        1
## 2 rs5746679 17080378  A  G  0.0031 0.15        2
## 3 rs9604952 17093947  C  A -0.0003 0.86        3
```

`_NUM_ID_` is the column number of each variant in the genotype matrix, and `beta` now always refers to the allele the genotype file counts. Every method in Part III starts from this table.

# Summary

| Situation | Count on chr22 | Handling |
|---|---|---|
| Exact match | 13810 | Use |
| Swapped | 11745 | Flip sign |
| Strand flip | 0 | Complement |
| Ambiguous | 4190 | Drop, or rescue by frequency (3538 rescuable) |
| Missing / mismatch | 179 | Drop or proxy |

# References

1. Choi SW, Mak TSH, O'Reilly PF. Tutorial: a guide to performing polygenic risk score analyses. *Nat Protoc.* 2020;15(9):2759-2772.
2. Hartwig FP, Davies NM, Hemani G, Davey Smith G. Two-sample Mendelian randomization: avoiding the downsides of a powerful, widely applicable but potentially fallible technique. *Int J Epidemiol.* 2016;45(6):1717-1726.
3. Privé F, Arbel J, Vilhjálmsson BJ. LDpred2: better, faster, stronger. *Bioinformatics.* 2020;36(22-23):5424-5431.
4. Hinrichs AS, Karolchik D, Baertsch R, et al. The UCSC Genome Browser Database: update 2006. *Nucleic Acids Res.* 2006;34:D590-D598.
