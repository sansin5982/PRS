---
title: "Chapter 16: Is the Score Associated with the Outcome?"
nav_order: 17
---

# Chapter 16: Is the Score Associated with the Outcome?

# Why this chapter matters

We have a score (chosen in Chapter 15 by validation performance). The first question is the simplest: **do people with higher scores have higher odds of the outcome, after accounting for things we already know?** This is called association. It is not yet prediction (Chapter 17), but without association there is nothing to predict.

Think of testing a new thermometer. Before asking how precise it is, you check that it reads higher in hot rooms than in cold ones.

All results here use the **test set** (394 people), which no method has seen before.


``` r
source("../scripts/asthma_setup.R")
sc <- read.csv("../data/asthma_scores.csv")
test$prs <- sc$final[match(test$id, sc$id)]
test$prs_z <- as.vector(scale(test$prs))                 # 1 unit = 1 SD of the score
c(people = nrow(test), cases = sum(test$asthma))
```

```
## people  cases 
##    394     85
```

# Step 1: choose the covariates

Covariates are factors we adjust for so the score's effect is not confused with them.

| Covariate | Why include it |
|---|---|
| Age and sex | Affect many outcomes; standard in every model |
| Recruitment centre (country here) | Different centres recruited differently (Chapter 5) |
| Genetic principal components | Ancestry can affect both the score and the outcome (Chapter 8). Our asthma data has no genome-wide genotypes for PCs, so we cannot include them; with genome-wide data you always should |

# Step 2: the logistic regression model

For a yes/no outcome:

$$
\log\left(\frac{P(\text{asthma})}{1 - P(\text{asthma})}\right) = \alpha + \beta_{\text{PRS}} \times \text{PRS}_z + \beta_1 \text{age} + \beta_2 \text{sex} + \text{country terms}
$$

The **odds ratio per SD** of the score is $$e^{\beta_{\text{PRS}}}$$: how much the odds of asthma multiply for each 1 SD higher score, at the same age, sex and country.


``` r
null_model <- glm(asthma ~ age + gender + factor(country), family = binomial, data = test)
full_model <- glm(asthma ~ prs_z + age + gender + factor(country), family = binomial, data = test)
summary(full_model)$coefficients["prs_z", ]
```

```
##   Estimate Std. Error    z value   Pr(>|z|) 
##  0.1490536  0.1403699  1.0618627  0.2882980
```

## Worked by hand: the odds ratio and its 95% CI


``` r
b  <- coef(full_model)["prs_z"]
se <- summary(full_model)$coefficients["prs_z", "Std. Error"]
round(c(beta = b, se = se, OR = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se),
        z = b / se, p = 2 * pnorm(-abs(b / se))), 4)
```

```
##  beta.prs_z          se    OR.prs_z lower.prs_z upper.prs_z     z.prs_z 
##      0.1491      0.1404      1.1607      0.8816      1.5283      1.0619 
##     p.prs_z 
##      0.2883
```

$$
\text{OR} = e^{0.1491} = 1.161
\qquad
\text{95\% CI} = e^{0.1491 \pm 1.96 \times 0.1404} = 0.882 \text{ to } 1.528
$$

## The likelihood ratio test, by hand

A second way to ask "does the score add anything?" compares how well the two models fit. Each model has a **log-likelihood** ($$\ell$$): higher means a better fit.

$$
\text{LR} = 2 \times (\ell_{\text{full}} - \ell_{\text{null}}) \sim \chi^2_1
$$


``` r
ll_null <- as.numeric(logLik(null_model)); ll_full <- as.numeric(logLik(full_model))
LR <- 2 * (ll_full - ll_null)
round(c(logLik_null = ll_null, logLik_full = ll_full, LR = LR, p = pchisq(LR, 1, lower.tail = FALSE)), 4)
```

```
## logLik_null logLik_full          LR           p 
##   -171.6878   -171.1211      1.1335      0.2870
```

$$\text{LR} = 2 \times (-171.12 - (-171.69)) = 1.13$$, with $$p = 0.29$$.

# Step 3: what if we forget a covariate?


``` r
unadjusted <- glm(asthma ~ prs_z, family = binomial, data = test)
round(rbind(adjusted = exp(c(coef(full_model)["prs_z"], confint.default(full_model)["prs_z", ])),
            unadjusted = exp(c(coef(unadjusted)["prs_z"], confint.default(unadjusted)["prs_z", ]))), 3)
```

```
##            prs_z 2.5 % 97.5 %
## adjusted   1.161 0.882  1.528
## unadjusted 1.088 0.855  1.385
```

Here the two answers are similar, because the score is not linked to country. If a score were linked to recruitment centre or ancestry, leaving them out could make it look stronger or weaker than it is. Always report the adjusted estimate, and say what was adjusted for.

# Step 4: risk across score groups

Odds ratios per SD assume a straight-line effect. Comparing groups shows the pattern without that assumption. With only 394 people, we use quintiles (five groups) instead of the deciles common in large biobanks.


``` r
# Groups by rank: works even when many people share the same score (e.g. a score from few SNPs)
test$q <- cut(rank(test$prs_z, ties.method = "first"), 5, labels = paste0("Q", 1:5))
test$q <- relevel(test$q, ref = "Q3")                   # compare with the middle fifth
g <- glm(asthma ~ q + age + gender + factor(country), family = binomial, data = test)
est <- exp(cbind(OR = coef(g), confint.default(g)))[paste0("q", c("Q1", "Q2", "Q4", "Q5")), ]
round(est, 2)
```

```
##       OR 2.5 % 97.5 %
## qQ1 0.89  0.38   2.05
## qQ2 0.92  0.39   2.19
## qQ4 0.66  0.27   1.60
## qQ5 1.30  0.58   2.91
```


``` r
or <- rbind(est[1:2, ], Q3 = c(1, 1, 1), est[3:4, ])
par(mar = c(5, 5, 3, 1), las = 1)
plot(1:5, or[, 1], log = "y", pch = 15, cex = 1.6, col = "#0E7C7B", xaxt = "n", ylim = range(or),
     xlab = "Score fifth (Q1 lowest, Q5 highest)", ylab = "Odds ratio vs middle fifth (log scale)",
     main = "Asthma odds by score group, test set (adjusted)")
segments(1:5, or[, 2], 1:5, or[, 3], lwd = 3, col = "#0E7C7B"); axis(1, at = 1:5, labels = paste0("Q", 1:5))
abline(h = 1, lty = 2)
```

![plot of chunk fig-groups](figures/ch16-fig-groups-1.png)

The confidence intervals are wide and all cross 1: with this small test set and weak score, no group differs clearly from the middle. In a large study with a strong score you would see a steady rise from Q1 to Q5, often steepest at the very top.

# Step 5: "top 10% versus the rest"

A popular summary: compare people in the top tail of the score with everyone else.


``` r
test$top10 <- rank(test$prs_z, ties.method = "first") > 0.9 * nrow(test)
t10 <- glm(asthma ~ top10 + age + gender + factor(country), family = binomial, data = test)
round(exp(c(OR = coef(t10)["top10TRUE"], confint.default(t10)["top10TRUE", ])), 2)
```

```
## OR.top10TRUE        2.5 %       97.5 % 
##         1.50         0.64         3.48
```

``` r
table(top10 = test$top10, asthma = test$asthma)
```

```
##        asthma
## top10     0   1
##   FALSE 279  75
##   TRUE   30  10
```

This summary is easy to communicate, but it depends on the cut-off chosen and throws away information. Report it alongside the per-SD estimate, not instead of it.

# Summary

| Measure | Test-set result |
|---|---|
| OR per SD (adjusted) | 1.16 (0.88 to 1.53) |
| Likelihood ratio test | LR = 1.13, p = 0.29 |
| Pattern across fifths | No clear trend (small sample, weak score) |

**For the genome-scale height example**, this chapter cannot be applied because 1000 Genomes has no height measurements. With measured height you would use linear regression instead: height (in SD) ~ PRS + age + sex + PCs, and report the beta per SD of score.

# References

1. Choi SW, Mak TSH, O'Reilly PF. Tutorial: a guide to performing polygenic risk score analyses. *Nat Protoc.* 2020;15(9):2759-2772.
2. Hosmer DW, Lemeshow S, Sturdivant RX. *Applied Logistic Regression.* 3rd ed. Wiley; 2013.
3. Wand H, Lambert SA, Tamburro C, et al. Improving reporting standards for polygenic scores in risk prediction studies. *Nature.* 2021;591(7849):211-219.
