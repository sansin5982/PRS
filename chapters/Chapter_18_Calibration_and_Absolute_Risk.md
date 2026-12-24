---
title: "Chapter 18: Calibration and Absolute Risk"
nav_order: 19
---

# Chapter 18: Calibration and Absolute Risk

# Why this chapter matters

Chapter 17 asked whether the score **ranks** people correctly. A model used in practice must also give **correct numbers**: if it says "20% risk" to 100 people, about 20 of them should have the outcome. That property is **calibration**. A model can rank perfectly and still be badly calibrated, telling everyone their risk is twice what it really is.

Think of a bathroom scale that is always 5 kg too heavy. It still tells you correctly who is heavier than whom (good ranking), but every number it shows is wrong (poor calibration).

This chapter also shows how to turn results from a case-control study into **absolute risks** for the general population, which is what patients actually need.


``` r
source("../scripts/asthma_setup.R")
sc <- read.csv("../data/asthma_scores.csv")
val$prs  <- sc$final[match(val$id,  sc$id)]
test$prs <- sc$final[match(test$id, sc$id)]
# Standardise both sets with the validation mean and SD (the test set must not influence anything)
m <- mean(val$prs); s <- sd(val$prs)
val$prs_z <- (val$prs - m) / s; test$prs_z <- (test$prs - m) / s
```

# Step 1: build a risk model on the validation set, apply it to the test set


``` r
risk_model <- glm(asthma ~ prs_z + age + gender + factor(country), family = binomial, data = val)
test$pred <- predict(risk_model, newdata = test, type = "response")   # predicted probability for each test person
summary(test$pred)
```

```
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.0124  0.0872  0.1716  0.2214  0.3445  1.0000
```

# Step 2: calibration by groups

Sort test people by predicted risk, split them into groups, and compare the **average predicted risk** with the **share who actually have asthma** in each group.


``` r
test$group <- cut(rank(test$pred, ties.method = "first"), 5, labels = 1:5)   # five equal groups by predicted risk
cal <- aggregate(cbind(predicted = pred, observed = asthma) ~ group, data = test, FUN = mean)
cal$n <- as.vector(table(test$group))
cal[, 2:3] <- round(cal[, 2:3] * 100, 1)
cal
```

```
##   group predicted observed  n
## 1     1       2.3      6.3 79
## 2     2       9.9     10.1 79
## 3     3      17.7     14.1 78
## 4     4      31.1     35.4 79
## 5     5      49.6     41.8 79
```


``` r
par(mar = c(5, 5, 3, 1), las = 1, pty = "s")
plot(cal$predicted, cal$observed, pch = 19, cex = 1.8, col = "#0E7C7B", xlim = c(0, 100), ylim = c(0, 100),
     xlab = "Average predicted risk (%)", ylab = "Observed share with asthma (%)",
     main = "Calibration plot, asthma test set")
abline(0, 1, lty = 2)
```

![plot of chunk fig-calib](figures/ch18-fig-calib-1.png)

Points on the dashed diagonal mean perfect calibration. Points above it mean the model **under-predicts**; below it, **over-predicts**.

# Step 3: calibration intercept and slope

Two numbers summarise calibration. Regress the observed outcome on the model's predicted log-odds:

$$
\text{logit}\,P(y_i = 1) = a + b \times \text{logit}(\hat p_i)
$$

| Measure | Perfect value | Meaning if different |
|---|---|---|
| **Calibration slope** $$b$$ | 1 | $$b < 1$$: predictions too extreme (typical of over-fitting); $$b > 1$$: too modest |
| **Calibration intercept** (with slope fixed at 1) | 0 | $$> 0$$: risks too low on average; $$< 0$$: too high |


``` r
lp <- qlogis(pmin(pmax(test$pred, 1e-6), 1 - 1e-6))            # predicted log-odds (kept away from 0 and 1)
slope <- coef(glm(asthma ~ lp, family = binomial, data = test))["lp"]
intercept <- coef(glm(asthma ~ offset(lp), family = binomial, data = test))[1]
round(c(calibration_slope = slope, calibration_intercept = intercept), 3)
```

```
##              calibration_slope.lp calibration_intercept.(Intercept) 
##                             0.699                            -0.041
```

The slope is 0.7. Because it is below 1, the predictions are too spread out: high predicted risks are a bit too high and low ones a bit too low. This is the usual sign of over-fitting. The risk model was fitted on only 395 validation people, with a separate term for each country, and a model that learns from few people fits their chance quirks too. The intercept, -0.04, is close to 0, so **on average** the predicted risks are about right for this sample.

## The Hosmer–Lemeshow test, by hand

A classic test of calibration across $$g$$ groups:

$$
H = \sum_{k=1}^{g} \frac{(O_k - E_k)^2}{E_k (1 - E_k / n_k)}, \qquad H \sim \chi^2_{g-2}
$$

where $$O_k$$ is the observed number of cases in group $$k$$, $$E_k$$ the expected number (sum of predicted risks) and $$n_k$$ the group size.


``` r
O <- tapply(test$asthma, test$group, sum); E <- tapply(test$pred, test$group, sum); nk <- table(test$group)
hl <- data.frame(group = 1:5, n = as.vector(nk), observed = as.vector(O), expected = round(as.vector(E), 1))
hl$contribution <- round((hl$observed - E)^2 / (E * (1 - E / hl$n)), 3)
hl
```

```
##   group  n observed expected contribution
## 1     1 79        5      1.8        5.872
## 2     2 79        8      7.9        0.003
## 3     3 78       11     13.8        0.688
## 4     4 79       28     24.6        0.698
## 5     5 79       33     39.2        1.951
```

``` r
H <- sum((O - E)^2 / (E * (1 - E / nk)))
round(c(H = H, df = 5 - 2, p = pchisq(H, 3, lower.tail = FALSE)), 3)
```

```
##     H    df     p 
## 9.212 3.000 0.027
```

With $$p = 0.027$$, the test suggests the predictions do not fit well everywhere. The contribution column shows where: group 1 gives 5.9 of the total 9.2, with 5 people with asthma against 1.8 expected. The Hosmer–Lemeshow test depends on how many groups you choose and has little power in small samples, so read it together with the plot and the slope, never alone.

# Step 4: from case-control odds to population absolute risk

Our study recruited about 22% cases, far more than the share of adults with asthma in the general population. A model fitted to it gives risks that are **too high for the general public**. Luckily, in a case-control study only the **intercept** is distorted; the odds ratios are fine. So we correct the intercept:

$$
\text{logit}(p_{\text{population}}) = \text{logit}(p_{\text{sample}}) + \log\frac{K}{1-K} - \log\frac{P}{1-P}
$$

where $$P$$ is the share of cases in the sample and $$K$$ the population prevalence. We use $$K = 0.07$$ as an illustration; use the prevalence for your own population.

## Worked by hand for one test person


``` r
P <- mean(val$asthma); K <- 0.07
person <- test[which.max(test$prs_z), ]                     # the test person with the highest score
p_sample <- predict(risk_model, newdata = person, type = "response")
correction <- log(K / (1 - K)) - log(P / (1 - P))
p_pop <- plogis(qlogis(p_sample) + correction)
round(c(prs_z = person$prs_z, p_sample = p_sample, logit_sample = qlogis(p_sample),
        correction = correction, p_population = p_pop), 4)
```

```
##            prs_z     p_sample.952 logit_sample.952       correction 
##           2.3977           0.2067          -1.3448          -1.2928 
## p_population.952 
##           0.0668
```

$$
\text{logit}(p_{\text{pop}}) = -1.345 + \log\frac{0.07}{0.93} - \log\frac{0.215}{0.785} = -1.345 + (-1.293) = -2.638
$$

$$
p_{\text{pop}} = \frac{1}{1 + e^{-(-2.638)}} = 0.067
$$

# Step 5: absolute risk across the score distribution

For communication, show the absolute risk for people at different score percentiles, keeping everything else fixed. We use a model with the PRS alone (country here reflects how each centre recruited, not something that applies to a member of the public), corrected to population prevalence.


``` r
prs_model <- glm(asthma ~ prs_z, family = binomial, data = val)
pct <- c(1, 5, 10, 25, 50, 75, 90, 95, 99)
z_at <- qnorm(pct / 100)                                      # score z-value at each percentile
lp_s <- coef(prs_model)[1] + coef(prs_model)[2] * z_at
abs_risk <- plogis(lp_s + correction)
data.frame(percentile = pct, prs_z = round(z_at, 2), absolute_risk_percent = round(abs_risk * 100, 1),
           relative_to_median = round(abs_risk / abs_risk[pct == 50], 2))
```

```
##   percentile prs_z absolute_risk_percent relative_to_median
## 1          1 -2.33                   5.5               0.78
## 2          5 -1.64                   5.9               0.84
## 3         10 -1.28                   6.1               0.87
## 4         25 -0.67                   6.5               0.93
## 5         50  0.00                   7.0               1.00
## 6         75  0.67                   7.5               1.07
## 7         90  1.28                   8.0               1.14
## 8         95  1.64                   8.3               1.19
## 9         99  2.33                   8.9               1.27
```


``` r
zz <- seq(-2.5, 2.5, length.out = 200)
par(mar = c(5, 5, 3, 1), las = 1)
plot(pnorm(zz) * 100, plogis(coef(prs_model)[1] + coef(prs_model)[2] * zz + correction) * 100, type = "l", lwd = 3,
     col = "#0E7C7B", ylim = c(0, 15), xlab = "PRS percentile", ylab = "Absolute risk of asthma (%)",
     main = "Absolute risk by score percentile (population prevalence 7%)")
abline(h = K * 100, lty = 2, col = "grey50")
```

![plot of chunk fig-abs](figures/ch18-fig-abs-1.png)

Even at the 99th percentile, the absolute risk stays close to the population average, because this score is weak. With a strong score the curve would rise much more steeply at the top, but it would still be an **absolute** number that patients can understand: "out of 100 people like you, about X will have asthma".

# Summary

| Concept | Meaning | Asthma test set |
|---|---|---|
| Calibration | Predicted risks match observed rates | See plot and table |
| Calibration slope | Ideal 1 | 0.7 |
| Calibration intercept | Ideal 0 | -0.04 |
| Absolute risk | Correct the intercept for population prevalence | 99th percentile: 8.9% (vs 7% average) |

# References

1. Steyerberg EW. *Clinical Prediction Models.* 2nd ed. Springer; 2019.
2. Van Calster B, McLernon DJ, van Smeden M, et al. Calibration: the Achilles heel of predictive analytics. *BMC Med.* 2019;17(1):230.
3. Hosmer DW, Lemeshow S. Goodness of fit tests for the multiple logistic regression model. *Commun Stat Theory Methods.* 1980;9(10):1043-1069.
4. Prentice RL, Pyke R. Logistic disease incidence models and case-control studies. *Biometrika.* 1979;66(3):403-411.
