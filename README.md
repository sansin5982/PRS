# Polygenic Risk Scores: from Fundamentals to Every Major Method

**Read the book:** https://sansin5982.github.io/PRS/

Dr. Sandeep Kumar Singh, MPH, PhD in Public Health (USA), Postdoc (USA and Denmark)

A beginner-friendly book on polygenic risk scores in R, in 20 chapters. Every step is explained (why first, then how), every formula is worked out by hand on real observations, and every result comes from real, published data:

- Height GWAS summary statistics (Yengo et al. 2018, GIANT + UK Biobank)
- 1000 Genomes Project genotypes, chromosome 22 (2,504 people, 26 populations)
- A real asthma case-control study (R package `SNPassoc`, 1,578 people)

## Repository layout

| Folder / file | Contents |
|---|---|
| `index.md`, `_config.yml`, `_includes/` | The GitHub Pages site |
| `chapters/` | The 20 chapters as web pages, with figures in `chapters/figures/` |
| `Rmd/` | The R Markdown source of every chapter: open and run in RStudio |
| `data/` | The real data files the chapters read |
| `scripts/` | Data preparation, knitting and page-finishing helpers |

## Running the code

Install once in R: `install.packages(c("bigsnpr", "data.table", "pROC", "SNPassoc", "GIGrvg", "Matrix", "knitr"))`.
Then open a chapter in `Rmd/` and run it. Chapters 15–19 use the asthma scores saved by Chapters 11–14.
