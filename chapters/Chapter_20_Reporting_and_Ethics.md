---
title: "Chapter 20: Reporting, Reproducibility and Ethics"
nav_order: 21
---

# Chapter 20: Reporting, Reproducibility and Ethics

# Why this chapter matters

A PRS study is only useful if others can understand it, check it and repeat it. And because a PRS says something about a person's inherited risk, how it is reported and communicated affects real people. This final chapter covers what to report, how to make the work reproducible, and the ethical questions every PRS user should think about.

# Part A: what to report, the PRS Reporting Standards (PRS-RS)

The **PRS-RS** checklist (Wand et al. 2021) lists what a PRS study should report. Here it is, filled in for the two analyses in this book.

| Item | What to report | Height example (1000 Genomes) | Asthma example |
|---|---|---|---|
| **Study population** | Who, where, ancestry, recruitment | 2,504 people, 26 populations, 5 super-populations | 1,578 European adults, 10 countries, case-control |
| **Outcome** | Definition, how measured, prevalence | Not measured in target | Asthma (yes/no); 21.5% cases in sample |
| **Base GWAS** | Source, sample size, ancestry, build | GIANT + UK Biobank, about 700,000, European, hg19 | Base half of the study (789 people) |
| **Variant QC** | Filters and how many variants left | MAF, N, ambiguous, SE checks: Chapter 7 | 51 SNPs, missing filled with base means |
| **Harmonisation** | How alleles were matched | `snp_match`, ambiguous removed: Chapter 9 | Same study: not needed |
| **Method and settings** | Software, version, tuning grid, how chosen | Published score; C+T; LDpred2; lassosum2; PRS-CS | All methods; final chosen by validation AUC |
| **Data split** | Which data tuned, which tested | No outcome: no tuning possible | 50% base / 25% validation / 25% test, fixed seed |
| **Association** | Effect per SD with CI, covariates | Not applicable | OR per SD (Chapter 16) |
| **Discrimination** | AUC or $$R^2$$, with CI, gain over baseline | Not applicable | AUC, ΔAUC, Nagelkerke and liability $$R^2$$ (Chapter 17) |
| **Calibration** | Plot, slope, intercept | Not applicable | Chapter 18 |
| **Portability** | Performance or behaviour in other ancestries | Allele frequency, LD, score distributions by ancestry (Chapter 15) | Single ancestry: a limitation |
| **Score availability** | Where the weights can be found | Yengo et al. (2018) files | Weights from this book's code |

## Sharing the score: the PGS Catalog

If you develop a new score, submit it to the PGS Catalog with its weights file, genome build, ancestry and evaluation results. Then others can apply exactly the same score and compare results fairly (Chapter 10).

# Part B: reproducibility

A result that cannot be repeated cannot be trusted. Everything in this book can be repeated from the files in the `data/` folder and the code in each chapter.

| Practice | How this book does it |
|---|---|
| Fix random seeds | `set.seed(2026)` before every random step (data split, LDpred2-auto, PRS-CS) |
| Record versions | The table below, from `sessionInfo()` |
| Keep raw data untouched | Original files are read, never edited; processed files are written separately |
| Document every data step | `scripts/prepare_asthma.R`, Chapter 8 (VCF to PLINK), Chapter 7 (GWAS QC) |
| Separate tuning from testing | The test set is used once, at the end (Chapters 11–17) |
| Share code and outputs | This book's GitHub repository |


``` r
pk <- c("bigsnpr", "bigstatsr", "data.table", "pROC", "SNPassoc", "GIGrvg", "Matrix")
data.frame(package = pk, version = sapply(pk, function(p) as.character(packageVersion(p))), row.names = NULL)
```

```
##      package  version
## 1    bigsnpr  1.12.21
## 2  bigstatsr    1.6.2
## 3 data.table 1.18.6.1
## 4       pROC   1.19.1
## 5   SNPassoc    2.3.1
## 6     GIGrvg      0.8
## 7     Matrix    1.7.5
```

``` r
R.version.string
```

```
## [1] "R version 4.5.3 (2026-03-11)"
```

## Data sources used

| Data | Source |
|---|---|
| Height GWAS summary statistics | GIANT consortium website: Yengo et al. (2018), "Meta-analysis Wood et al + UKBiobank 2018" and its top 3,290 COJO variants |
| Genotypes | 1000 Genomes Project phase 3, chromosome 22 VCF and sample panel (release 20130502) |
| Asthma study | R package `SNPassoc`, dataset `asthma` |

# Part C: ethics and communication

## 1. Ancestry and fairness

Most GWAS are European (Chapter 15). Scores therefore work best for people of European ancestry and worse for everyone else. Using them in clinics without care could **widen existing health gaps**. Report performance by ancestry, use ancestry-appropriate references, and support more diverse GWAS.

## 2. Communicating risk

| Do | Avoid |
|---|---|
| Give absolute risk: "about 8 in 100 people like you" | Only relative risk: "twice the risk" |
| Explain that the score is one factor among many | Language like "you have the gene for…" |
| Mention what the person can do (lifestyle, screening) | Presenting genetic risk as fate |
| Say how well the score works in the person's ancestry | Using a European reference for everyone |

## 3. Privacy

Genetic data identify a person and also say something about their relatives. Keep individual genotypes secure, share only summary statistics or weights, and follow consent and data-protection rules.

## 4. Direct-to-consumer tests and embryo selection

Some companies sell PRS results directly to the public, and some offer to rank embryos by PRS during IVF. Researchers have warned that embryo selection by PRS gives only small expected gains, that its accuracy is much lower within families and for non-European parents, and that it raises serious ethical concerns (Turley et al. 2021).

## 5. Determinism and stigma

A high score does not mean disease is certain, and a low score does not mean safety (Chapter 5). Scores for behavioural or social traits are especially easy to misuse.

# The whole book in one table

| Part | Chapter | Key idea | Real-data result |
|---|---|---|---|
| I | 1. What is a PRS | Weighted sum of many small effects | 3,290 height variants, median effect about 0.016 SD |
| I | 2. Genetics | Dosage, frequency, HWE, LD | rs4303813/rs5754189: $$r^2$$ 0.84 (EUR) vs 0.17 (AFR) |
| I | 3. Reading a GWAS | Beta, SE, p; marginal vs joint | rs10003497: hidden marginally, clear jointly |
| I | 4. Formula by hand | Match, multiply, add, standardise | 3 people × 5 variants, checked against software |
| I | 5. Limits | Relative vs absolute; overlap | Asthma: case and control scores overlap |
| II | 6. Planning | Roles, overlap, sample size | Expected $$R^2$$: height high, asthma near zero |
| II | 7. Base QC | MAF, N, ambiguous, SE checks | 25,651 of 29,924 chr22 variants kept |
| II | 8. Target QC | Missingness, HWE, relatedness, PCA | Wahlund effect; ancestry separated by PCA |
| II | 9. Harmonisation | Swaps, flips, ambiguous | 11,745 swapped; ambiguous rescued by frequency |
| III | 10. Published score | Apply published weights | BETA vs BETA_COJO; 26 populations |
| III | 11. C+T | Clump, then threshold | chr22: 25,541 to 2,174 index variants |
| III | 12. LDpred2 | Bayesian shrinkage with LD | inf, grid, auto |
| III | 13. lassosum2 | Penalised regression | Soft-thresholding |
| III | 14. PRS-CS | Continuous shrinkage | Gibbs sampler, step by step |
| III | 15. Portability and comparison | Ancestry matters; compare methods | South Asian scores after PC adjustment |
| IV | 16. Association | OR per SD, adjusted | Asthma test set |
| IV | 17. Prediction | AUC, $$R^2$$, liability $$R^2$$ | AUC by hand on 6 people |
| IV | 18. Calibration | Predicted vs observed; absolute risk | Case-control correction |
| IV | 19. Clinical utility | NRI, decision curves, sensitivity | Small gains, robust conclusion |
| IV | 20. Reporting | PRS-RS, reproducibility, ethics | This chapter |

# References

1. Wand H, Lambert SA, Tamburro C, et al. Improving reporting standards for polygenic scores in risk prediction studies. *Nature.* 2021;591(7849):211-219.
2. Lambert SA, Gil L, Jupp S, et al. The Polygenic Score Catalog as an open database for reproducibility and systematic evaluation. *Nat Genet.* 2021;53(4):420-425.
3. Martin AR, Kanai M, Kamatani Y, et al. Clinical use of current polygenic risk scores may exacerbate health disparities. *Nat Genet.* 2019;51(4):584-591.
4. Turley P, Meyer MN, Wang N, et al. Problems with using polygenic scores to select embryos. *N Engl J Med.* 2021;385(1):78-86.
5. Lewis CM, Vassos E. Polygenic risk scores: from research tools to clinical instruments. *Genome Med.* 2020;12(1):44.
6. Polygenic Risk Score Task Force of the International Common Disease Alliance. Responsible use of polygenic risk scores in the clinic: potential benefits, risks and gaps. *Nat Med.* 2021;27(11):1876-1884.
