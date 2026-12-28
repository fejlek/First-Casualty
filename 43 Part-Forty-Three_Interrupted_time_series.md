# The First Casualty of Statistics: Part Forty Three
<big>**Interrupted Time Series**</big>

<br/>
Jiří Fejlek

2026-12-27
<br/>

</big> The core principle of any causal inference method is the potential
outcomes: what would have happened to a given unit under a treatment
against what would have happened to the same unit without it. Let’s
assume a unit that receives a treatment. To estimate its counterfactual
potential outcome, we would typically use a control group of comparable
units that did not receive the treatment. However, what if no suitable
control group is available and all the data we have is the treated
unit’s history? If this is the case, we can still attempt to recover the
treatment effect by constructing a counterfactual scenario based on the
unit’s pre-treatment history. This method is known as the *interrupted
time series* (ITS) method.</big>

## Table of Contents

- [Seatbelts Dataset](#seatbelts-dataset)
- [ARIMA ITS](#arima-its)
- [GAM ITS](#gam-its)
- [References](#references)

``` r
library(tidyr)
library(dplyr)
library(tibble)
library(ggplot2)
library(patchwork)
library(dagitty)
library(ggdag)
library(modelsummary)
library(GGally)
library(estimatr)
library(WeightIt)
library(MatchIt)
library(cobalt)
```

## Seatbelts Dataset

In this project, we will use the *Seatbelts* dataset, which consists of
monthly UK road-casualty time series from 1969 to 1984. The treatment
intervention in this dataset is the introduction of compulsory
front-seat seatbelt legislation in the UK on January 31, 1983.

``` r
seatbelts <- read.csv('C:/Users/elini/Desktop/first casualty/seatbelts.csv')
head(seatbelts)
```

    ##   DriversKilled drivers front rear   kms PetrolPrice VanKilled law year month     time
    ## 1           107    1687   867  269  9059   0.1029718        12   0 1969     1 1969.000
    ## 2            97    1508   825  265  7685   0.1023630         6   0 1969     2 1969.083
    ## 3           102    1507   806  319  9963   0.1020625        12   0 1969     3 1969.167
    ## 4            87    1385   814  407 10955   0.1008733         8   0 1969     4 1969.250
    ## 5           119    1632   991  454 11823   0.1010197        10   0 1969     5 1969.333
    ## 6           106    1511   945  427 12391   0.1005812        13   0 1969     6 1969.417

``` r
ggplot(seatbelts, aes(x = time, y = DriversKilled)) +
  geom_line(linewidth = 0.8) +
  geom_vline(xintercept = 1983.083, linetype = "dashed", color = 'red', linewidth = 0.6) + xlab('Year') + ylab('Drivers Killed') + theme_minimal()
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-3-1.png)<!-- -->

## ARIMA ITS

Let’s assume a time series $`Y_t`$ for
$`t = 1, \ldots, T_0-1, T_0, T_0+1, \ldots T`$, where $`T_0`$ denotes
the time of treatment intervention, i.e.,
``` math
Y_t = Y_t(0)
```
for $`t = 1, \ldots, T_0 -1`$ and
``` math
Y_t = Y_t(1)
```
for $`t = T_0, \ldots, T`$. To estimate the treatment effect
$`Y_t(1) - Y_t(0)`$ for $`t \geq T_0`$, we need to predict the
counterfactual $`Y_t(0)`$ for $`t \geq T_0`$ from its pre-treatment past
$`Y_t`$ for $`t < T_0`$ using a suitable model for time-series data.

In particular, we will discuss the *ARIMA* (Autoregressive Integrated
Moving Average) model
``` math
\phi_p(L)(1-L)^dY_t = c + \theta_q(L)\varepsilon_t,
```
where $`L`$ is the lag operator ($`LY_t = Y_{t-1}`$),
$`\phi_p(L) = 1 - \phi_1L - \phi_2L^2 - \cdots - \phi_pL^p`$ is the
autoregressive polynomial,
$`\theta_q(L) = 1 + \theta_1L + \theta_2L^2 + \cdots + \theta_qL^q`$ is
the moving average polynomial, $`c`$ is a constant, and
$`\varepsilon_t \sim N(0, \sigma^2)`$ is the error term. We should note
that ARIMA combines an ARMA model for a stationary series
``` math
Y_t = c + \phi_1Y_{t-1} + \phi_2Y_{t-2} + \cdots + \phi_pY_{t-p} + \varepsilon_t + \theta_1 \varepsilon_{t-1} + \theta_2 \varepsilon_{t-2} + \cdots + \theta_q \varepsilon_{t-q}
```
with differencing of order $`d`$, which is used to remove trends from
the time series.

Formally, the assumptions for valid causal inference using interrupted
time series are (Menchetti et al. 2023)

- *Single persistent intervention* (i.e., treatment is absorbing, there
  are no anticipation and spillover effects)
- *Covariates-treatment independence* (additional predictive covariates
  $`X_t`$ in the model are not affected by the treatment)
- *Conditional stationarity* (conditional distribution of potential
  outcomes $`Y_t(0) \mid X_t, \bar Y_{t-1}`$ in the post-intervention
  period is the same as the conditional distribution
  $`Y_t \mid X_t, \bar Y_{t-1}`$ in the pre-intervention period)

Crucial are assumptions two and three since they allow us to model a
counterfactual using only the history of the treated unit and observed
post-treatment covariates.

The ARIMA ITS is implemented in the package *CausalArima*
(<https://github.com/FMenchetti/CausalArima>). Let’s demonstrate it on
the Seatbelts dataset. We need to specify only the outcome variable and
the intervention date. The plot of the time series clearly indicates a
significant seasonal trend; thus, we will technically use SARIMA
(seasonal ARIMA) instead.

``` r
library(CausalArima)

dates <- seq.Date(from = as.Date("1969-01-01"), by = "months", length.out = 192)
int.date <- dates[170]

carima <- CausalArima(y = ts(seatbelts$DriversKilled, start = c(1969, 1), frequency = 12), dates = dates, int.date = int.date)

carima_plot <- plot(carima, type="forecast")
grid.arrange(carima_plot$forecast)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-4-1.png)<!-- -->

We can also add *PetrolPrice* as the additional predictor that is not
influenced by the treatment.

``` r
carima <- CausalArima(y = ts(seatbelts$DriversKilled, start = c(1969, 1), frequency = 12), dates = dates, int.date = int.date, xreg = seatbelts$PetrolPrice)

carima_plot <- plot(carima, type="forecast")
grid.arrange(carima_plot$forecast)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-5-1.png)<!-- -->

We see that its inclusion did not substantially change the predictions.
Now, the plot provided by *CausalArima* shows the fit only for the last
few pre-treatment periods, so let us plot the entire time series to
assess the overall fit.

``` r
pre_fitted <- as.numeric(fitted(carima$model))
post_forecast <- as.numeric(carima$forecast)

plot_data <- data.frame(
  date = carima$dates,
  observed = as.numeric(carima$y),
  predicted = c(pre_fitted, post_forecast),
  lower = c(rep(NA, length(pre_fitted)), as.numeric(carima$forecast_lower)),
  upper = c(rep(NA, length(pre_fitted)), as.numeric(carima$forecast_upper))
)

ggplot(plot_data, aes(x = date)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "steelblue", alpha = 0.25, na.rm = TRUE) +
  geom_line(aes(y = observed, color = "Observed"), linewidth = 0.75, alpha = 0.6) +
  geom_line(aes(y = predicted, color = "Model Fit / Counterfactual"), linewidth = 1) +
  geom_vline(xintercept = as.numeric(carima$int.date), linetype = "dotted", color = "red", linewidth = 0.8) +
  scale_color_manual(values = c("Observed" = "black", "Model Fit / Counterfactual" = "steelblue")) +
  theme_minimal() +
  labs(
    x = "Year",
    y = "Drivers Killed",
    color = NULL
  ) +
  theme(legend.position = "bottom")
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-6-1.png)<!-- -->

The parameters of ARIMA can be obtained as follows (*CausalArima*
determines them automatically).

``` r
summary_carima <-impact(carima)
summary_carima$arima
```

    ## $arima_order
    ##             p d q P D Q Frequency
    ## arima_order 0 0 1 0 1 1        12
    ## 
    ## $param
    ##                coef           se   t value
    ## ma1      0.29941567   0.07075078  4.231977
    ## sma1    -0.87057303   0.10746265 -8.101168
    ## drift   -0.06944809   0.03915721 -1.773571
    ## xreg  -483.80045150 135.87006064 -3.560758
    ## 
    ## $accuracy
    ##                    ME     RMSE      MAE        MPE     MAPE    MASE      ACF1
    ## Training set 1.348491 15.37508 11.44544 -0.0628041 9.262896 0.69246 0.0161064
    ## 
    ## $log_stats
    ##            loglik      aic      bic     aicc
    ## metrics -666.0307 1342.061 1357.343 1342.459

Notice that we have two sets of parameters: $`p, d, q`$ and $`P, D, Q`$.
The second set of parameters corresponds to the ARIMA model used to
model the seasonal cycles.

The estimated treatment effect can be obtained as follows.

``` r
summary(carima)
```

    ##                                        
    ## Point causal effect            9.837   
    ## Standard error                 17.327  
    ## Left-sided p-value             0.715   
    ## Bidirectional p-value          0.57    
    ## Right-sided p-value            0.285   
    ##                                        
    ## Cumulative causal effect       -275.008
    ## Standard error                 125.103 
    ## Left-sided p-value             0.014   
    ## Bidirectional p-value          0.028   
    ## Right-sided p-value            0.986   
    ##                                        
    ## Temporal average causal effect -11.957 
    ## Standard error                 5.439   
    ## Left-sided p-value             0.014   
    ## Bidirectional p-value          0.028   
    ## Right-sided p-value            0.986

``` r
impact_p <- plot(carima, type="impact")
grid.arrange(impact_p$impact$point_effect) 
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-9-1.png)<!-- -->

``` r
grid.arrange(impact_p$impact$cumulative_effect)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-9-2.png)<!-- -->

We see that the treatment effect is not significant point-wise, but the
cumulative treatment effect and the average temporal treatment effect
are clearly negative and statistically significant. This indicates that
the introduction of compulsory front-seat seatbelts decreased the number
of driver deaths.

We should also check the fit by looking at residuals.

``` r
residuals <- plot(carima, type="residuals")
grid.arrange(residuals$residuals$ACF)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-10-1.png)<!-- -->

``` r
grid.arrange(residuals$residuals$PACF) 
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-10-2.png)<!-- -->

``` r
grid.arrange(residuals$residuals$QQ_plot)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-10-3.png)<!-- -->

We see that the fit seems adequate.

## GAM ITS

When modeling an interrupted time series, we are not limited to ARIMA.
For example, we can use generalized additive models (GAM) instead.
Unlike ARIMA, which models stationary time series using autoregressive
and moving average elements and handles trends by differencing, GAM
models trends directly using smooths (see Nine Circles of Statistical
Modeling, The Eighth Circle: Generalized Additive Models for more
details).

We can fit a GAM model for our data as follows.

``` r
library(mgcv)
seatbelts$c.month <- seq(1,dim(seatbelts)[1])

seatbelts_gam <- gam(DriversKilled  ~ s(c.month, k = 50,bs = 'tp') + s(month, k = 10,bs = 'cc'), knots=list(month=seq(1,13,length=10)),method = 'REML',data = seatbelts[1:169,])
summary(seatbelts_gam)
```

    ## 
    ## Family: gaussian 
    ## Link function: identity 
    ## 
    ## Formula:
    ## DriversKilled ~ s(c.month, k = 50, bs = "tp") + s(month, k = 10, 
    ##     bs = "cc")
    ## 
    ## Parametric coefficients:
    ##             Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)  125.870      1.139   110.5   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##              edf Ref.df      F p-value    
    ## s(c.month) 6.753  8.434  9.431  <2e-16 ***
    ## s(month)   6.251  8.000 24.623  <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.627   Deviance explained = 65.6%
    ## -REML = 710.33  Scale est. = 219.35    n = 169

``` r
library(gratia)
draw(seatbelts_gam, residuals = TRUE)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-12-1.png)<!-- -->

Notice that we decomposed the time series into two trends: the overall
trend and cyclic seasonal trend. However, we see that the overall trend
is quite complex, making any prediction for the post-intervention period
unreliable. Consequently, let us add *PetrolPrice* to the model again.

``` r
seatbelts_gam <- gam(DriversKilled  ~ s(PetrolPrice, k = 50,bs = 'tp')  + s(c.month, k = 50,bs = 'tp') + s(month, k = 10,bs = 'cc'), knots=list(month=seq(1,13,length=10)),method = 'REML',data = seatbelts[1:169,])
summary(seatbelts_gam)
```

    ## 
    ## Family: gaussian 
    ## Link function: identity 
    ## 
    ## Formula:
    ## DriversKilled ~ s(PetrolPrice, k = 50, bs = "tp") + s(c.month, 
    ##     k = 50, bs = "tp") + s(month, k = 10, bs = "cc")
    ## 
    ## Parametric coefficients:
    ##             Estimate Std. Error t value Pr(>|t|)    
    ## (Intercept)  125.870      1.137   110.7   <2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## Approximate significance of smooth terms:
    ##                  edf Ref.df      F  p-value    
    ## s(PetrolPrice) 1.269  1.476  5.361   0.0082 ** 
    ## s(c.month)     4.857  6.057  6.451 4.47e-06 ***
    ## s(month)       6.281  8.000 24.327  < 2e-16 ***
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## R-sq.(adj) =  0.629   Deviance explained = 65.6%
    ## -REML = 705.67  Scale est. = 218.52    n = 169

``` r
draw(seatbelts_gam, residuals = TRUE)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-14-1.png)<!-- -->

We see that adding *PetrolPrice* to the model significantly simplified
it. This will make the extrapolation much more reliable. Let us check
the fit.

``` r
appraise(seatbelts_gam)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-15-1.png)<!-- -->

``` r
plot(seatbelts$c.month[1:169] ,residuals(seatbelts_gam), xlab = 'Time',ylab = 'Residuals')
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-16-1.png)<!-- -->

``` r
acf(residuals(seatbelts_gam), main = '')
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-17-1.png)<!-- -->

``` r
pacf(residuals(seatbelts_gam), main = '')
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-17-2.png)<!-- -->

We see that the GAM model fits the data quite well. We also notice the
residuals are still slightly autocorrelated, so we can check whether
adding an AR correlation structure to the models improves the fit.

``` r
options(width=2000)

seatbelts_gamm <- gamm(DriversKilled  ~ s(PetrolPrice, k = 50,bs = 'tp')  + s(c.month, k = 50,bs = 'tp') + s(month, k = 10,bs = 'cc'), knots=list(month=seq(1,13,length=10)),method = 'REML',data = seatbelts[1:169,])
seatbelts_gamm_AR1 <- gamm(DriversKilled  ~ s(PetrolPrice, k = 50,bs = 'tp')  + s(c.month, k = 50,bs = 'tp') + s(month, k = 10,bs = 'cc'), knots=list(month=seq(1,13,length=10)),method = 'REML',data = seatbelts[1:169,], correlation = corARMA(form = ~ c.month, p = 1))
seatbelts_gamm_AR2 <- gamm(DriversKilled  ~ s(PetrolPrice, k = 50,bs = 'tp')  + s(c.month, k = 50,bs = 'tp') + s(month, k = 10,bs = 'cc'), knots=list(month=seq(1,13,length=10)),method = 'REML',data = seatbelts[1:169,], correlation = corARMA(form = ~ c.month, p = 2))
seatbelts_gamm_AR3 <- gamm(DriversKilled  ~ s(PetrolPrice, k = 50,bs = 'tp')  + s(c.month, k = 50,bs = 'tp') + s(month, k = 10,bs = 'cc'), knots=list(month=seq(1,13,length=10)),method = 'REML',data = seatbelts[1:169,], correlation = corARMA(form = ~ c.month, p = 3))
seatbelts_gamm_AR4 <- gamm(DriversKilled  ~ s(PetrolPrice, k = 50,bs = 'tp')  + s(c.month, k = 50,bs = 'tp') + s(month, k = 10,bs = 'cc'), knots=list(month=seq(1,13,length=10)),method = 'REML',data = seatbelts[1:169,], correlation = corARMA(form = ~ c.month, p = 4))

anova(seatbelts_gamm$lme,seatbelts_gamm_AR1$lme, seatbelts_gamm_AR2$lme, seatbelts_gamm_AR3$lme, seatbelts_gamm_AR4$lme)
```

    ##                        Model df      AIC      BIC    logLik   Test  L.Ratio p-value
    ## seatbelts_gamm$lme         1  7 1425.333 1447.117 -705.6666                        
    ## seatbelts_gamm_AR1$lme     2  8 1421.741 1446.637 -702.8707 1 vs 2 5.591868  0.0180
    ## seatbelts_gamm_AR2$lme     3  9 1422.941 1450.949 -702.4707 2 vs 3 0.800008  0.3711
    ## seatbelts_gamm_AR3$lme     4 10 1424.264 1455.384 -702.1319 3 vs 4 0.677675  0.4104
    ## seatbelts_gamm_AR4$lme     5 11 1425.405 1459.636 -701.7023 4 vs 5 0.859199  0.3540

We see that it indeed does, slightly. Let’s check the updated model.

``` r
draw(seatbelts_gamm_AR1$gam, residuals = TRUE)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-19-1.png)<!-- -->

``` r
appraise(seatbelts_gamm_AR1$gam)
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-20-1.png)<!-- -->

``` r
plot(seatbelts$c.month[1:169] ,residuals(seatbelts_gamm_AR1$lme,type = 'normalized'), xlab = 'Time',ylab = 'Residuals')
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-21-1.png)<!-- -->

``` r
acf(residuals(seatbelts_gamm_AR1$lme,type = 'normalized'), main = '')
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-22-1.png)<!-- -->

``` r
pacf(residuals(seatbelts_gamm_AR1$lme,type = 'normalized'), main = '')
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-22-2.png)<!-- -->

The fit improved only a bit. Overall, the model seems well specified.
Finally, we can estimate the counterfactual using our GAM model.

``` r
preds <- predict(seatbelts_gamm_AR1$gam, newdata = seatbelts, type = "response", se.fit = TRUE)

plot_data <- seatbelts
plot_data$fit <- preds$fit
plot_data$lower <- preds$fit - 1.96 * preds$se.fit
plot_data$upper <- preds$fit + 1.96 * preds$se.fit

ggplot(plot_data, aes(x = time)) +
  geom_vline(xintercept = 1983.083, color = "red", linetype = "dashed", linewidth = 0.8) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "steelblue", alpha = 0.25) +
  geom_line(aes(y = DriversKilled, color = "Observed"), alpha = 0.6, size = 0.75) +
  geom_line(aes(y = fit, color = "Model Fit / Counterfactual"), linewidth = 1) +
  scale_color_manual(values = c("Observed" = "black", "Model Fit / Counterfactual" = "steelblue")) +
  theme_minimal() +
  labs(
    x = "Year",
    y = "Drivers Killed",
    color = NULL
  ) +
  theme(legend.position = "bottom")
```

![](Part-Forty-Three_files/figure-GFM/unnamed-chunk-23-1.png)<!-- -->

``` r
# average temporal treatment effect
mean((seatbelts$DriversKilled - preds$fit)[170:192])
```

    ## [1] -23.03616

``` r
# cumulative treatment effect
sum((seatbelts$DriversKilled - preds$fit)[170:192])
```

    ## [1] -529.8317

We see that the estimated treatment effect is about double that of the
one provided by ARIMA. However, we have to keep in mind that the
estimated treatment effect was probably overestimated due to the
linearly extrapolated overall trend, which points slightly upward at the
end of the pre-treatment interval.

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-menchetti2023combining" class="csl-entry">

Menchetti, Fiammetta, Fabrizio Cipollini, and Fabrizia Mealli. 2023.
“Combining Counterfactual Outcomes and ARIMA Models for Policy
Evaluation.” *The Econometrics Journal* 26 (1): 1–24.

</div>

</div>
