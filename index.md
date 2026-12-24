---
title: "Home"
nav_order: 1
---

# Polygenic Risk Scores: from Fundamentals to Every Major Method

**Dr. Sandeep Kumar Singh**, MPH, PhD in Public Health (USA), Postdoc (USA and Denmark)

A polygenic risk score (PRS) adds up thousands of small DNA differences into one number that describes a person's inherited tendency for a trait or disease. This book explains PRS from the very beginning, for readers with no background in genetics: **why** each step is needed first, then **how** it is done, with the maths worked out by hand on a few real observations before R does it at scale.

Every number, table and figure in this book comes from **real, published data**, and every chapter was run before publishing.

## The real data used in this book

| Dataset | What it is | Used for |
|---|---|---|
| **Height GWAS** (Yengo et al. 2018) | Effects of 2.3 million variants on height, from about 700,000 people (GIANT + UK Biobank) | The weights of every height score |
| **Top 3,290 height variants** | The paper's independent variants with joint (COJO) effects | A real published score |
| **1000 Genomes Project**, chromosome 22 | Real DNA of 2,504 people from 26 populations on five continents, including 489 South Asians | Calculating scores; comparing populations |
| **Asthma case-control study** (R package `SNPassoc`) | 1,578 European adults from 10 countries, 51 SNPs, asthma status | The full pipeline with real outcomes: tuning, testing, accuracy, calibration |

To keep files small, the height examples use chromosome 22 only. A real analysis repeats every step for all 22 chromosomes; each chapter says how.

## Chapters

### Part I: Why PRS

| # | Chapter | What you learn |
|---|---|---|
| 1 | [What Is a Polygenic Risk Score?](chapters/Chapter_01_What_Is_a_PRS.html) | The problem PRS solves; many tiny effects that add up |
| 2 | [The Genetics You Need](chapters/Chapter_02_Genetics_You_Need.html) | Dosage, allele frequency, Hardy-Weinberg, linkage disequilibrium |
| 3 | [From GWAS to PRS: Reading the Weights](chapters/Chapter_03_Reading_a_GWAS.html) | Beta, SE, p-values; marginal vs joint (COJO) effects |
| 4 | [How a PRS Is Calculated, Step by Step](chapters/Chapter_04_PRS_Formula_by_Hand.html) | The formula by hand for 3 real people, then for 2,504 |
| 5 | [What a PRS Can and Cannot Tell You](chapters/Chapter_05_What_PRS_Can_and_Cannot_Tell.html) | Relative vs absolute risk; overlap; limits |

### Part II: Getting the data ready

| # | Chapter | What you learn |
|---|---|---|
| 6 | [Planning a PRS Study](chapters/Chapter_06_Planning_a_PRS_Study.html) | Base, target, validation, test; overlap; sample size |
| 7 | [Quality Control of the Base GWAS](chapters/Chapter_07_QC_of_GWAS_Summary_Statistics.html) | Heritability, MAF, N, ambiguous variants, SE checks |
| 8 | [Quality Control of the Target Genotypes](chapters/Chapter_08_QC_of_Target_Genotypes.html) | VCF to PLINK, HWE, relatedness, ancestry PCA |
| 9 | [Harmonising the GWAS and the Genotypes](chapters/Chapter_09_Harmonisation.html) | Swaps, strand flips, ambiguous variants, genome builds |

### Part III: Methods to calculate a PRS

| # | Chapter | What you learn |
|---|---|---|
| 10 | [Method 1: Applying a Published Score](chapters/Chapter_10_Method1_Published_Score.html) | PGS Catalog, PLINK scoring, BETA vs BETA_COJO |
| 11 | [Method 2: Clumping and Thresholding](chapters/Chapter_11_Method2_Clumping_and_Thresholding.html) | Clumping by hand; threshold grids; validation |
| 12 | [Method 3: LDpred2](chapters/Chapter_12_Method3_LDpred2.html) | Bayesian shrinkage; inf, grid and auto |
| 13 | [Method 4: lassosum2](chapters/Chapter_13_Method4_lassosum2.html) | Penalised regression; soft-thresholding by hand |
| 14 | [Method 5: PRS-CS](chapters/Chapter_14_Method5_PRS_CS.html) | Continuous shrinkage; the Gibbs sampler step by step |
| 15 | [Portability, Multi-Ancestry Methods, and Comparing All Methods](chapters/Chapter_15_Multi_Ancestry_and_Method_Comparison.html) | Why scores do not transfer; South Asian populations; PRS-CSx, PROSPER, CT-SLEB |

### Part IV: Is the score any good?

| # | Chapter | What you learn |
|---|---|---|
| 16 | [Is the Score Associated with the Outcome?](chapters/Chapter_16_Association_Analysis.html) | Odds ratio per SD, likelihood ratio test, risk groups |
| 17 | [How Well Does the Score Predict?](chapters/Chapter_17_Prediction_Accuracy.html) | AUC by hand, ROC, Nagelkerke and liability R² |
| 18 | [Calibration and Absolute Risk](chapters/Chapter_18_Calibration_and_Absolute_Risk.html) | Calibration plots; case-control to population risk |
| 19 | [Clinical Utility and Sensitivity Analysis](chapters/Chapter_19_Clinical_Utility_and_Sensitivity.html) | Reclassification (NRI), decision curves, robustness |
| 20 | [Reporting, Reproducibility and Ethics](chapters/Chapter_20_Reporting_and_Ethics.html) | PRS-RS checklist, PGS Catalog, communicating risk |

## How to run the code yourself

1. Download or clone this repository, and keep its folders together.
2. In R, install the packages once:
   `install.packages(c("bigsnpr", "data.table", "pROC", "SNPassoc", "GIGrvg", "Matrix", "knitr"))`
3. Open any `.Rmd` file in the `Rmd/` folder in RStudio and run it, or press **Knit**. The data are read from `data/`.
4. Chapters 8 and 10 also use PLINK 2 for a few steps (https://www.cog-genomics.org/plink/2.0/); without it, those steps are skipped.
5. Chapters 15–19 use the asthma scores saved by Chapters 11–14, so run Chapters 11–14 first.

## Data sources and credits

- Yengo L, et al. Meta-analysis of genome-wide association studies for height and body mass index in ~700,000 individuals of European ancestry. *Hum Mol Genet.* 2018;27(20):3641-3649. Data from the GIANT consortium website.
- The 1000 Genomes Project Consortium. A global reference for human genetic variation. *Nature.* 2015;526(7571):68-74.
- González JR, et al. SNPassoc: an R package to perform whole genome association studies. *Bioinformatics.* 2007;23(5):644-645.
