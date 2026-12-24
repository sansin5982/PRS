---
title: "Chapter 17: How Well Does the Score Predict?"
nav_order: 18
---

# Chapter 17: How Well Does the Score Predict?

# Why this chapter matters

Association (Chapter 16) asks whether higher scores go with higher risk on average. **Prediction** asks something harder: given one person's score, can we tell who will have the outcome? A score can be clearly associated and still predict poorly. This chapter explains the standard accuracy measures, works each out by hand, and applies them to the asthma test set.


``` r
source("../scripts/asthma_setup.R")
library(pROC)
sc <- read.csv("../data/asthma_scores.csv")
test$prs_z <- as.vector(scale(sc$final[match(test$id, sc$id)]))
```

# Measure 1: AUC (area under the ROC curve)

## The idea

Pick one person with asthma and one without, at random. The **AUC** is the probability that the person with asthma has the higher score.

- AUC = 0.5: no better than tossing a coin.
- AUC = 1: the score always ranks cases above controls.

Think of a sniffer dog choosing between two bags, one of which holds something. AUC is how often the dog picks the right bag.

## Worked by hand on 6 real people


``` r
set.seed(1)
six <- rbind(test[test$asthma == 1, ][sample(sum(test$asthma == 1), 3), ],
             test[test$asthma == 0, ][sample(sum(test$asthma == 0), 3), ])
six[, c("id", "asthma", "prs_z")]
```

```
##        id asthma      prs_z
## 938   938      1  1.6165354
## 521   521      1  0.4027649
## 5       5      1 -1.0290330
## 1538 1538      0 -1.9858296
## 1380 1380      0 -0.6865462
## 1013 1013      0 -2.0894917
```

``` r
cases <- six$prs_z[six$asthma == 1]; controls <- six$prs_z[six$asthma == 0]
pairs <- expand.grid(case = cases, control = controls)
# 1 point if the case scores higher, half a point for a tie, 0 if the control scores higher
pairs$points <- ifelse(pairs$case > pairs$control, 1, ifelse(pairs$case == pairs$control, 0.5, 0))
pairs
```

```
##         case    control points
## 1  1.6165354 -1.9858296      1
## 2  0.4027649 -1.9858296      1
## 3 -1.0290330 -1.9858296      1
## 4  1.6165354 -0.6865462      1
## 5  0.4027649 -0.6865462      1
## 6 -1.0290330 -0.6865462      0
## 7  1.6165354 -2.0894917      1
## 8  0.4027649 -2.0894917      1
## 9 -1.0290330 -2.0894917      1
```

``` r
mean(pairs$points)
```

```
## [1] 0.8888889
```

With 3 cases and 3 controls there are $$3 \times 3 = 9$$ pairs. The case scores higher in 8 pairs (1 point each), the two scores are equal in 0 pairs (half a point each, because a tie is a coin toss) and the control scores higher in 1. So the AUC for these six people is

$$
\text{AUC} = \frac{8 \times 1 + 0 \times 0.5}{9} = 0.889
$$

Doing the same over all 26265 case–control pairs in the test set gives the full AUC:


``` r
roc_prs <- roc(test$asthma, test$prs_z, direction = "<", quiet = TRUE)
round(c(AUC = auc(roc_prs), ci.auc(roc_prs)[c(1, 3)]), 3)
```

```
##   AUC             
## 0.524 0.454 0.594
```

## A trap: the direction of the AUC

Software can quietly flip a score. By default, the `pROC` package looks at the data and chooses whichever direction gives an AUC **above** 0.5. A score that is lower in cases than in controls (the wrong way round) then still shows an AUC above 0.5, and looks useful.

Watch what happens if we turn our score upside down (multiply it by −1), so that it now points the wrong way:


``` r
flipped <- -test$prs_z
c(original_score = as.numeric(auc(test$asthma, test$prs_z, direction = "<", quiet = TRUE)),
  flipped_pROC_chooses = as.numeric(auc(test$asthma, flipped, quiet = TRUE)),
  flipped_direction_fixed = as.numeric(auc(test$asthma, flipped, direction = "<", quiet = TRUE)))
```

```
##          original_score    flipped_pROC_chooses flipped_direction_fixed 
##               0.5239292               0.5239292               0.4760708
```

Left to choose, the software reports the same AUC (0.524) for the flipped score, as if nothing had changed. With the direction fixed in advance ("a higher score should mean more cases"), the flipped score correctly gets 0.476, below 0.5.

This is not just a curiosity. On this very data, a C+T threshold from Chapter 11 that kept a single SNP was **lower** in validation cases than in controls, yet with automatic direction it looked like the best of all methods. A weak score can flip sign by chance in a small sample, and automatic direction hides it.

That is why every AUC in this book is computed with `direction = "<"`. **Always fix the direction before looking at the data.** A score is supposed to be higher in cases; if it is not, that is a finding, not something to hide.

## The ROC curve

The ROC curve plots, for every possible cut-off of the score, the share of cases above the cut-off (sensitivity) against the share of controls above it (1 − specificity). The AUC is the area under that curve.


``` r
cov_model  <- glm(asthma ~ age + gender + factor(country), family = binomial, data = test)
both_model <- glm(asthma ~ prs_z + age + gender + factor(country), family = binomial, data = test)
roc_cov  <- roc(test$asthma, fitted(cov_model), direction = "<", quiet = TRUE)
roc_both <- roc(test$asthma, fitted(both_model), direction = "<", quiet = TRUE)
par(mar = c(5, 5, 3, 1), las = 1, pty = "s")
plot(1 - roc_prs$specificities, roc_prs$sensitivities, type = "l", lwd = 3, col = "#0E7C7B",
     xlab = "False positive rate (1 - specificity)", ylab = "True positive rate (sensitivity)",
     main = "ROC curves, asthma test set")
lines(1 - roc_cov$specificities, roc_cov$sensitivities, lwd = 3, col = "#2563EB")
lines(1 - roc_both$specificities, roc_both$sensitivities, lwd = 3, col = "#B91C1C", lty = 2)
abline(0, 1, lty = 3)
legend("bottomright", c(sprintf("PRS alone (AUC %.2f)", auc(roc_prs)), sprintf("Covariates (AUC %.2f)", auc(roc_cov)),
                        sprintf("Covariates + PRS (AUC %.2f)", auc(roc_both))),
       col = c("#0E7C7B", "#2563EB", "#B91C1C"), lwd = 3, lty = c(1, 1, 2), bty = "n")
```

![plot of chunk fig-roc](figures/ch17-fig-roc-1.png)

## The question that matters: does the PRS add to what we already know?


``` r
test_delong <- roc.test(roc_both, roc_cov, method = "delong")
round(c(AUC_covariates = auc(roc_cov), AUC_covariates_plus_PRS = auc(roc_both),
        gain = auc(roc_both) - auc(roc_cov), p = test_delong$p.value), 3)
```

```
##          AUC_covariates AUC_covariates_plus_PRS                    gain 
##                   0.762                   0.767                   0.005 
##                       p 
##                   0.372
```

In this data, age, sex and especially country already give an AUC of 0.76 (mostly because of how centres recruited people). Adding the PRS changes it by 0.005. **Always report the gain over a sensible baseline model**, not just the PRS's own AUC.

## Why AUC has a ceiling

Even a perfect PRS cannot reach AUC = 1, because genes explain only part of a disease (heritability $$h^2 < 1$$) and the rest is environment and chance. Wray et al. (2010) derived the highest AUC a PRS can reach from heritability and prevalence. For moderately heritable common diseases it is often around 0.75–0.85; real scores today are well below that ceiling.

# Measure 2: variance explained ($$R^2$$)

## For a measured trait

For a trait like height, the usual measure is the **incremental $$R^2$$**: the share of trait variance explained by the full model (covariates + PRS) minus the share explained by covariates alone.

$$
\Delta R^2 = R^2_{\text{full}} - R^2_{\text{null}}
$$

## For a yes/no outcome: Nagelkerke's pseudo-$$R^2$$

Ordinary $$R^2$$ does not apply to logistic regression, so we use a **pseudo-$$R^2$$** based on log-likelihoods. Nagelkerke's version is:

$$
R^2_{\text{Cox-Snell}} = 1 - \exp\!\left(\frac{2(\ell_0 - \ell_1)}{n}\right)
\qquad
R^2_{\text{Nagelkerke}} = \frac{R^2_{\text{Cox-Snell}}}{1 - \exp(2\ell_0 / n)}
$$

where $$\ell_0$$ is the log-likelihood of the model without the PRS and $$\ell_1$$ with it.


``` r
n <- nrow(test)
nk <- function(m0, m1) {
  l0 <- as.numeric(logLik(m0)); l1 <- as.numeric(logLik(m1))
  cs <- 1 - exp(2 * (l0 - l1) / n)
  c(logLik_0 = l0, logLik_1 = l1, CoxSnell = cs, Nagelkerke = cs / (1 - exp(2 * l0 / n)))
}
intercept_only <- glm(asthma ~ 1, family = binomial, data = test)
prs_only <- glm(asthma ~ prs_z, family = binomial, data = test)
round(nk(intercept_only, prs_only), 5)                  # PRS alone
```

```
##   logLik_0   logLik_1   CoxSnell Nagelkerke 
## -205.45445 -205.21805    0.00120    0.00185
```

``` r
round(nk(cov_model, both_model), 5)                     # PRS on top of covariates
```

```
##   logLik_0   logLik_1   CoxSnell Nagelkerke 
## -171.68782 -171.12107    0.00287    0.00494
```

**By hand (PRS alone):** with $$\ell_0 = -205.454$$, $$\ell_1 = -205.218$$ and $$n = 394$$:

$$
R^2_{\text{CS}} = 1 - \exp\!\left(\frac{2 \times (-205.454 - (-205.218))}{394}\right) = 0.0012
$$

## The liability-scale $$R^2$$ (Lee et al. 2012)

Nagelkerke's $$R^2$$ depends on how many cases were sampled, so it cannot be compared between a case-control study and the general population. The **liability-scale $$R^2$$** fixes this. Imagine everyone has a hidden "liability" to the disease on a continuous scale, and people above a threshold get it. The PRS's $$R^2$$ on that hidden scale is comparable across studies.

It needs two numbers: $$P$$, the share of cases **in the sample**, and $$K$$, the share **in the population** (prevalence). For asthma in adults we use $$K = 0.07$$ here as an illustration; use the prevalence for your own population.

$$
R^2_{\text{liability}} = \frac{R^2_{O}\, C}{1 + R^2_{O}\, \theta\, C}
\quad\text{with}\quad
C = \frac{K(1-K)}{z^2}\cdot\frac{K(1-K)}{P(1-P)},
\quad
\theta = m\frac{P-K}{1-K}\left(m\frac{P-K}{1-K} - t\right)
$$

where $$t$$ is the liability threshold ($$t = \Phi^{-1}(1-K)$$), $$z$$ the normal density at $$t$$, $$m = z/K$$, and $$R^2_O$$ the $$R^2$$ on the observed 0/1 scale (from a linear regression of outcome on PRS).


``` r
r2_liability <- function(r2_obs, K, P) {
  t <- qnorm(1 - K); z <- dnorm(t); m <- z / K
  C <- K * (1 - K) / z^2 * K * (1 - K) / (P * (1 - P))
  theta <- m * (P - K) / (1 - K) * (m * (P - K) / (1 - K) - t)
  r2_obs * C / (1 + r2_obs * theta * C)
}
r2_obs <- summary(lm(asthma ~ prs_z, data = test))$r.squared
P <- mean(test$asthma); K <- 0.07
round(c(observed_R2 = r2_obs, P = P, K = K, liability_R2 = r2_liability(r2_obs, K, P)), 5)
```

```
##  observed_R2            P            K liability_R2 
##      0.00120      0.21574      0.07000      0.00167
```

# Measure 3: odds ratio per SD, as a bridge

The odds ratio per SD (Chapter 16) is not an accuracy measure on its own, but large studies often report it, and it relates to AUC: for a normally distributed score, an odds ratio per SD of about 1.5 corresponds to an AUC of roughly 0.6, and about 2 to roughly 0.68.

# Summary of the asthma test set


``` r
data.frame(measure = c("AUC, PRS alone", "AUC, covariates", "AUC, covariates + PRS", "Nagelkerke R2, PRS alone",
                       "Liability R2 (K = 0.07)"),
           value = round(c(auc(roc_prs), auc(roc_cov), auc(roc_both), nk(intercept_only, prs_only)["Nagelkerke"],
                           r2_liability(r2_obs, K, P)), 4))
```

```
##                    measure  value
## 1           AUC, PRS alone 0.5239
## 2          AUC, covariates 0.7621
## 3    AUC, covariates + PRS 0.7675
## 4 Nagelkerke R2, PRS alone 0.0019
## 5  Liability R2 (K = 0.07) 0.0017
```

All measures agree: the asthma PRS from 51 SNPs and 789 base people predicts very little, just as the Daetwyler formula predicted in Chapter 6.

# References

1. Hanley JA, McNeil BJ. The meaning and use of the area under a receiver operating characteristic (ROC) curve. *Radiology.* 1982;143(1):29-36.
2. DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or more correlated receiver operating characteristic curves. *Biometrics.* 1988;44(3):837-845.
3. Nagelkerke NJD. A note on a general definition of the coefficient of determination. *Biometrika.* 1991;78(3):691-692.
4. Lee SH, Goddard ME, Wray NR, Visscher PM. A better coefficient of determination for genetic profile analysis. *Genet Epidemiol.* 2012;36(3):214-224.
5. Wray NR, Yang J, Goddard ME, Visscher PM. The genetic interpretation of area under the ROC curve in genomic profiling. *PLoS Genet.* 2010;6(2):e1000864.
