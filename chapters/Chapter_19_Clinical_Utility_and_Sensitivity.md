---
title: "Chapter 19: Clinical Utility and Sensitivity Analysis"
nav_order: 20
---

# Chapter 19: Clinical Utility and Sensitivity Analysis

# Why this chapter matters

A score can be associated (Chapter 16), predictive (Chapter 17) and well calibrated (Chapter 18), and still be useless in practice. The real question for doctors is: **if we use this score to make decisions, will more people be helped than harmed?** This chapter answers that with two tools, reclassification and decision curves. It then checks whether our conclusions survive reasonable changes to the analysis (sensitivity analysis).


``` r
source("../scripts/asthma_setup.R")
sc <- read.csv("../data/asthma_scores.csv")
val$prs  <- sc$final[match(val$id,  sc$id)]; test$prs <- sc$final[match(test$id, sc$id)]
m <- mean(val$prs); s <- sd(val$prs); val$prs_z <- (val$prs - m) / s; test$prs_z <- (test$prs - m) / s

# Model A: what we already know. Model B: the same plus the PRS. Both fitted on validation, applied to test.
modA <- glm(asthma ~ age + gender + factor(country), family = binomial, data = val)
modB <- glm(asthma ~ prs_z + age + gender + factor(country), family = binomial, data = val)
test$pA <- predict(modA, newdata = test, type = "response")
test$pB <- predict(modB, newdata = test, type = "response")
```

# Tool 1: reclassification (NRI)

## The idea

Suppose decisions depend on risk categories, for example "low", "medium" and "high". Adding the PRS moves some people between categories. That is good if **cases move up** and **controls move down**, and bad otherwise. The **net reclassification improvement (NRI)** adds this up:

$$
\text{NRI} = \underbrace{\big[P(\text{up} \mid \text{case}) - P(\text{down} \mid \text{case})\big]}_{\text{NRI for cases}} + \underbrace{\big[P(\text{down} \mid \text{control}) - P(\text{up} \mid \text{control})\big]}_{\text{NRI for controls}}
$$

Think of a school moving students between beginner, intermediate and advanced classes based on a new test. The move is worth it only if students who really need help move down, and strong students move up, more often than the reverse.

## Worked through on the test set


``` r
cats <- function(p) cut(p, c(0, 0.10, 0.30, 1), labels = c("low (<10%)", "medium", "high (>30%)"), include.lowest = TRUE)
cA <- cats(test$pA); cB <- cats(test$pB)
table(`model A` = cA[test$asthma == 1], `model B` = cB[test$asthma == 1])   # cases
```

```
##              model B
## model A       low (<10%) medium high (>30%)
##   low (<10%)           8      1           0
##   medium               0     24           0
##   high (>30%)          0      0          52
```

``` r
table(`model A` = cA[test$asthma == 0], `model B` = cB[test$asthma == 0])   # controls
```

```
##              model B
## model A       low (<10%) medium high (>30%)
##   low (<10%)         104      3           0
##   medium               2    125           1
##   high (>30%)          0      2          72
```

``` r
up <- as.integer(cB) > as.integer(cA); down <- as.integer(cB) < as.integer(cA)
case <- test$asthma == 1
nri_cases    <- mean(up[case]) - mean(down[case])
nri_controls <- mean(down[!case]) - mean(up[!case])
round(c(cases_up = sum(up[case]), cases_down = sum(down[case]), controls_up = sum(up[!case]),
        controls_down = sum(down[!case]), NRI_cases = nri_cases, NRI_controls = nri_controls,
        NRI = nri_cases + nri_controls), 3)
```

```
##      cases_up    cases_down   controls_up controls_down     NRI_cases 
##         1.000         0.000         4.000         4.000         0.012 
##  NRI_controls           NRI 
##         0.000         0.012
```

**By hand:** NRI for cases $$= 1/85 - 0/85 = 0.012$$; for controls $$= 4/309 - 4/309 = 0$$; total 0.012.

NRI depends heavily on the chosen categories, and is easily misread as "the share of people correctly reclassified". Report the case and control parts separately, as above.

# Tool 2: decision curve analysis

## The idea

Suppose we would offer some action (for example, closer monitoring) to everyone whose predicted risk is above a **threshold** $$p_t$$. The threshold expresses how we weigh benefits against harms: $$p_t = 20\%$$ means we accept 4 unnecessary actions for every true case found (because $$0.20 / 0.80 = 1/4$$).

The **net benefit** of a model at that threshold is:

$$
\text{NB}(p_t) = \frac{\text{TP}}{n} - \frac{\text{FP}}{n} \times \frac{p_t}{1 - p_t}
$$

where TP and FP are the true and false positives among the $$n$$ people. It is the share of people correctly acted on, minus a penalty for those acted on unnecessarily. A model is useful only if its net benefit beats both simple strategies: **act on everyone** and **act on no one** (net benefit 0).

## Worked by hand at a 20% threshold


``` r
nb <- function(p, y, pt) { act <- p >= pt; tp <- sum(act & y == 1); fp <- sum(act & y == 0); n <- length(y)
  c(TP = tp, FP = fp, net_benefit = tp / n - fp / n * pt / (1 - pt)) }
pt <- 0.20
round(rbind(model_A = nb(test$pA, test$asthma, pt), model_B = nb(test$pB, test$asthma, pt),
            act_on_everyone = nb(rep(1, nrow(test)), test$asthma, pt)), 4)
```

```
##                 TP  FP net_benefit
## model_A         62 118      0.0825
## model_B         62 116      0.0838
## act_on_everyone 85 309      0.0197
```

For model B: $$\text{NB} = 62/394 - 116/394 \times 0.25 = 0.0838$$.

## The full decision curve


``` r
pts <- seq(0.05, 0.50, by = 0.01)
curve_A <- sapply(pts, function(t) nb(test$pA, test$asthma, t)[3])
curve_B <- sapply(pts, function(t) nb(test$pB, test$asthma, t)[3])
curve_all <- sapply(pts, function(t) nb(rep(1, nrow(test)), test$asthma, t)[3])
par(mar = c(5, 5, 3, 1), las = 1)
plot(pts * 100, curve_B, type = "l", lwd = 3, col = "#B91C1C", ylim = c(-0.05, 0.25),
     xlab = "Risk threshold for action (%)", ylab = "Net benefit", main = "Decision curves, asthma test set")
lines(pts * 100, curve_A, lwd = 3, col = "#2563EB", lty = 2)
lines(pts * 100, curve_all, lwd = 2, col = "grey50"); abline(h = 0, lwd = 2, col = "black")
legend("topright", c("Covariates + PRS", "Covariates only", "Act on everyone", "Act on no one"),
       col = c("#B91C1C", "#2563EB", "grey50", "black"), lwd = c(3, 3, 2, 2), lty = c(1, 2, 1, 1), bty = "n")
```

![plot of chunk fig-dca](figures/ch19-fig-dca-1.png)

Where the red line sits above the blue dashed line, adding the PRS improves decisions at that threshold. Here the two lines almost overlap: adding this weak score barely changes decisions, which is the honest conclusion.

# Sensitivity analysis: do conclusions hold under reasonable changes?

**Why:** every analysis involves choices (which centres, which covariates, which method). If the conclusion changes when a reasonable choice changes, readers should know.

## Check 1: remove centres that recruited only cases

Belgium and Estonia contributed only people with asthma (Chapter 5).


``` r
keep <- !(test$country %in% c("Belgium", "Estonia"))
round(rbind(all_test_people = evaluate(test$prs, test), without_BE_EE = evaluate(test$prs[keep], test[keep, ])), 3)
```

```
##                   AUC OR_per_SD     p
## all_test_people 0.524     1.161 0.288
## without_BE_EE   0.539     1.160 0.288
```

## Check 2: men and women separately


``` r
round(t(sapply(split(seq_len(nrow(test)), test$gender), function(r)
  c(n = length(r), AUC = as.numeric(pROC::auc(test$asthma[r], test$prs[r], direction = "<", quiet = TRUE))))), 3)
```

```
##           n   AUC
## Females 206 0.528
## Males   188 0.523
```

## Check 3: a different method


``` r
methods <- setdiff(names(sc), c("id", "role", "final"))
round(sapply(methods, function(mm) as.numeric(pROC::auc(test$asthma, sc[[mm]][match(test$id, sc$id)], direction = "<", quiet = TRUE))), 3)
```

```
##           CT  LDpred2_inf LDpred2_grid LDpred2_auto    lassosum2   PRScs_auto 
##        0.551        0.526        0.516        0.546        0.524        0.564 
##    PRScs_phi 
##        0.535
```

## Check 4: other populations

For the height example, Chapter 15 already showed that the same score behaves differently across ancestries. **Portability is the most important sensitivity analysis for any PRS meant for a diverse population.**

All checks lead to the same conclusion: with 51 SNPs and a small base sample, the asthma PRS adds little.

# Summary

| Tool | Question | Asthma result |
|---|---|---|
| NRI | Do cases move up and controls down? | NRI = 0.012 |
| Decision curve | Better decisions than without the PRS? | Curves almost overlap |
| Sensitivity | Robust to reasonable changes? | Conclusion unchanged |

# References

1. Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. *Med Decis Making.* 2006;26(6):565-574.
2. Pencina MJ, D'Agostino RB Sr, D'Agostino RB Jr, Vasan RS. Evaluating the added predictive ability of a new marker. *Stat Med.* 2008;27(2):157-172.
3. Kerr KF, Wang Z, Janes H, et al. Net reclassification indices for evaluating risk prediction instruments: a critical review. *Epidemiology.* 2014;25(1):114-121.
4. Vickers AJ, Van Calster B, Steyerberg EW. Net benefit approaches to the evaluation of prediction models, molecular markers, and diagnostic tests. *BMJ.* 2016;352:i6.
