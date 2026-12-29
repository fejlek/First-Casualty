# The First Casualty of Statistics: Part Forty Four
<big>**CausalImpact**</big>

<br/>
Jiří Fejlek

2026-12-28
<br/>

</big> In this presentation, we will conclude our discussion of causal
inference for longitudinal data with the *CausalImpact* package, which
is based on Bayesian structural time-series models introduced by Google
(Brodersen et al. 2015). The method is somewhat similar to the synthetic
control and interrupted time series methods; it uses control time series
that are unaffected by the treatment to generate counterfactuals for a
treated unit. </big>


## Table of Contents

- [Brexit Dataset](#brexit-dataset)
- [CausalImpact](#causalimpact)
- [Synthetic Control Method](#synthetic-control-method)
- [Difference-in-Differences](#difference-in-differences)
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

## Brexit Dataset

The dataset we will use in this presentation consists of quarterly
national accounts for 36 OECD economies to determine the impact of
Brexit on the GDP of the United Kingdom
(<https://carlos-mendez.org/tutorials/r_sc_dsc_sdid/>). The intervention
is defined as the date when the results of the referendum were known.

``` r
brexit_analysis <- read.csv('C:/Users/elini/Desktop/first casualty/brexit_analysis.csv')
head(brexit_analysis)
```

    ##     country year quarter quarter_label date_dec t unit_id    log_rgdp cons_share inv_share exp_share imp_share labprod_growth   emp_pop is_treated_unit treated
    ## 1 Australia 1995       1        1995Q1  1995.00 1       1 -0.01485945  0.5486164 0.1981267 0.1467349 0.1151270     -0.7897273 0.6145277               0       0
    ## 2 Australia 1995       2        1995Q2  1995.25 2       1 -0.01058485  0.5531920 0.1964975 0.1449857 0.1135106     -0.9360186 0.6212004               0       0
    ## 3 Australia 1995       3        1995Q3  1995.50 3       1  0.01203703  0.5422989 0.1911056 0.1489345 0.1113051      1.8448818 0.6220371               0       0
    ## 4 Australia 1995       4        1995Q4  1995.75 4       1  0.01308289  0.5477637 0.1936801 0.1489965 0.1131953     -0.4362896 0.6236501               0       0
    ## 5 Australia 1996       1        1996Q1  1996.00 5       1  0.02923605  0.5437224 0.1947094 0.1546877 0.1148134      1.4483432 0.6228712               0       0
    ## 6 Australia 1996       2        1996Q2  1996.25 6       1  0.03562453  0.5437420 0.1978025 0.1573319 0.1175587      0.5074494 0.6218774               0       0


The countries in the dataset are as follows.

``` r
unique(brexit_analysis$country)
```

    ##  [1] "Australia"       "Austria"         "Belgium"         "Canada"         
    ##  [5] "Finland"         "France"          "Germany"         "Hungary"        
    ##  [9] "Iceland"         "Ireland"         "Italy"           "Japan"          
    ## [13] "Korea"           "Luxembourg"      "Netherlands"     "New Zealand"    
    ## [17] "Norway"          "Portugal"        "Slovak Republic" "Spain"          
    ## [21] "Sweden"          "Switzerland"     "United Kingdom"  "United States"

``` r
ggplot(brexit_analysis, aes(x = date_dec, y = log_rgdp, group = country)) +
  geom_vline(xintercept = 2016.50, linetype = "dashed", color = 'black') +
  geom_line(
    data = ~ filter(.x, country != 'United Kingdom'),
    color = "gray80",
    linewidth = 0.7
  ) +
  geom_line(
    data = ~ filter(.x, country == 'United Kingdom'),
    color = "red",
    linewidth = 1.2
  ) +
  theme_minimal() +
  labs(title = 'log real GDP 1995-2020', subtitle = 'United Kingdom (red) and other 23 OECD countries', x = 'Year', y = 'GDP per capita')
```

![](Part-Forty-Four_files/figure-GFM/unnamed-chunk-4-1.png)<!-- -->

The dataset also includes other covariates: consumption GDP share,
investment GDP share, exports GDP share, imports GDP share, labor
productivity, and employment. However, we will use only other countries’
GDP as the control time series.

## CausalImpact

Let’s estimate the effect of Brexit on the UK economy by creating a
counterfactual using the *CausalImpact* package
(<https://cran.r-project.org/web/packages/CausalImpact/vignettes/CausalImpact.html>).
*CausalImpact* assumes a Bayesian structural time-series model
``` math
Y_t =  \mu_t + \gamma_t + X_t\beta + \varepsilon_t,
```
where $\mu_t$ is a local trend (by default
$`\mu_t = \mu_{t-1} + \eta_{\mu, t}`$, where
$`\eta_{\mu, t} \sim N(0, \sigma_\mu^2)`$, i.e., it uses a random walk
as an individual trend). The term $`\gamma_t`$ denotes a seasonal trend
``` math
\gamma_t =  -\sum_{s = 1}^{S-1} \gamma_{t-s} + \eta_{\gamma, t},
```
where $`S`$ is the number of seasons and
$`\eta_{\gamma, t}\sim N(0, \sigma_\gamma^2)`$. And $`X_t`$ denotes
covariates, which are assumed to be unaffected by the treatment
(Brodersen et al. 2015).

To fit the model, we transform the data into a wide format, with the
first column containing the outcome variable $`Y_t`$. We also specify
the seasonal pattern (the data are quarterly).

``` r
library(CausalImpact)

brexit_analysis_wide <- data.frame(Country = brexit_analysis$country, Y = brexit_analysis$log_rgdp, T = brexit_analysis$date_dec) %>% pivot_wider(names_from = Country, values_from = Y)

brexit_analysis_wide <- data.frame(UK = brexit_analysis_wide$`United Kingdom`, brexit_analysis_wide[,-c(1,24)])

pre.period <- c(1, 86)
post.period <- c(87, 104)

impact <- CausalImpact(brexit_analysis_wide, pre.period, post.period, model.args = list(nseasons = 4, season.duration = 1))
```

The estimated coefficients $`\beta`$ can be obtained as follows.

``` r
summary(impact$model$bsts.model)
```

    ## $residual.sd
    ## [1] 0.2871641
    ## 
    ## $prediction.sd
    ## [1] 0.3174188
    ## 
    ## $rsquare
    ## [1] 0.9175368
    ## 
    ## $relative.gof
    ## [1] NA
    ## 
    ## $size
    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##    1.00    1.00    1.00    1.46    2.00    4.00 
    ## 
    ## $coefficients
    ##                          mean          sd    mean.inc     sd.inc    inc.prob
    ## United.States    0.6713159333 0.455998728  0.95488904 0.15724279 0.703030303
    ## Hungary          0.0528779404 0.146911376  0.39066538 0.16594797 0.135353535
    ## Canada           0.0907140867 0.266018327  0.70161676 0.34508955 0.129292929
    ## Sweden           0.0559958186 0.226450842  0.70171975 0.43735279 0.079797980
    ## France           0.0559529880 0.214996773  0.76935359 0.29544492 0.072727273
    ## Luxembourg       0.0211860936 0.131471418  0.49938649 0.41510255 0.042424242
    ## Ireland          0.0141377361 0.081519147  0.36832523 0.20891852 0.038383838
    ## Norway           0.0079727703 0.082897272  0.27217388 0.41018356 0.029292929
    ## Austria          0.0038669021 0.060539688  0.14723973 0.35076337 0.026262626
    ## Iceland          0.0064101860 0.047421259  0.27591670 0.15281127 0.023232323
    ## Belgium          0.0018682494 0.042257301  0.08807462 0.28342482 0.021212121
    ## Korea           -0.0012042689 0.042194899 -0.06274875 0.30618168 0.019191919
    ## New.Zealand      0.0069975686 0.069049395  0.38486627 0.35127100 0.018181818
    ## Australia       -0.0015152674 0.046882177 -0.08333971 0.34734414 0.018181818
    ## Germany          0.0007474908 0.038468414  0.04353035 0.29915307 0.017171717
    ## Spain            0.0021950952 0.023371000  0.14487629 0.12820981 0.015151515
    ## Netherlands      0.0016859769 0.024281020  0.11922265 0.17251537 0.014141414
    ## Japan            0.0019135314 0.019484808  0.13531401 0.09717872 0.014141414
    ## Slovak.Republic  0.0006164011 0.023546456  0.05085309 0.21693747 0.012121212
    ## Switzerland     -0.0004004160 0.014131715 -0.04955148 0.15947439 0.008080808
    ## Finland          0.0015065414 0.023542123  0.18643449 0.19723787 0.008080808
    ## Portugal         0.0003594661 0.009236953  0.05083877 0.10521298 0.007070707
    ## Italy            0.0006979884 0.009318157  0.09871551 0.05498788 0.007070707
    ## (Intercept)      0.0000000000 0.000000000  0.00000000 0.00000000 0.000000000

Notice that most of the coefficients are very close to zero (the only
major donor is USA). This is because *CausalImpact* uses spike-and-slab
priors (Brodersen et al. 2015) to perform variable selection (see Nine
Circles of Bayesian Statistics, The Fourth Circle: Bayesian Regression
Models, Part One for more details). The variance components are as
follows.

``` r
# local trend
mean(impact$model$bsts.model$sigma.level)
```

    ## [1] 0.01025487

``` r
# seasonal trend
mean(impact$model$bsts.model$sigma.seasonal.4)
```

    ## [1] 0.00976457

``` r
# error term
mean(impact$model$bsts.model$sigma.obs)
```

    ## [1] 0.2870993

We can plot the predicted counterfactual as follows.

``` r
plot(impact)
```

![](Part-Forty-Four_files/figure-GFM/unnamed-chunk-8-1.png)<!-- -->

We see that the estimated effect of Brexit is negative, although the
result is not deemed significant given the posterior credible intervals.

``` r
summary(impact)
```

    ## Posterior inference {CausalImpact}
    ## 
    ##                          Average           Cumulative     
    ## Actual                   0.48              8.64           
    ## Prediction (s.d.)        0.49 (0.016)      8.88 (0.281)   
    ## 95% CI                   [0.47, 0.52]      [8.38, 9.43]   
    ##                                                           
    ## Absolute effect (s.d.)   -0.014 (0.016)    -0.245 (0.281) 
    ## 95% CI                   [-0.044, 0.014]   [-0.789, 0.253]
    ##                                                           
    ## Relative effect (s.d.)   -2.6% (3.1%)      -2.6% (3.1%)   
    ## 95% CI                   [-8.4%, 3%]       [-8.4%, 3%]    
    ## 
    ## Posterior tail-area probability p:   0.19778
    ## Posterior probability of an effect:  80%
    ## 
    ## For more details, type: summary(impact, "report")

``` r
impact$series[87:104,]$point.effect
```

    ##            87            88            89            90            91 
    ##  0.0028110329  0.0050402668  0.0034004706  0.0002724298 -0.0024927248 
    ##            92            93            94            95            96 
    ## -0.0045132034 -0.0097485100 -0.0121952111 -0.0127851098 -0.0149420231 
    ##            97            98            99           100           101 
    ## -0.0191486737 -0.0197629217 -0.0218466441 -0.0242046286 -0.0273199141 
    ##           102           103           104 
    ## -0.0273543517 -0.0293317779 -0.0311656099

We predict that, at the end of 2020, the effect of Brexit on the natural
logarithm scale is estimated to be about -0.03, i.e., the estimated
percentage shortfall is about 3%.

## Synthetic Control Method

Let’s compare our results with the synthetic control method. Let us
start with the standard version.

``` r
library(augsynth)
syn  <- augsynth(log_rgdp ~ treated, country, date_dec, brexit_analysis, progfunc = "None", scm = TRUE)
summary(syn)
```

    ## 
    ## Call:
    ## single_augsynth(form = form, unit = !!enquo(unit), time = !!enquo(time), 
    ##     t_int = t_int, data = data, progfunc = "None", scm = TRUE)
    ## 
    ## Fit to 24 units and 86+18 = 104 time points; 1 treated at date_dec 2016.5.
    ## 
    ## 9 donor units used with weights of 0.007 to 0.223
    ## Average ATT Estimate (p Value for Joint Null):  -0.0288   ( 0.006 )
    ## L2 Imbalance: 0.052
    ## Percent improvement from uniform weights: 84.8%
    ## 
    ## Avg Estimated Bias: NA
    ## 
    ## Inference type: Conformal inference
    ## 
    ##     Time Estimate 95% CI Lower Bound 95% CI Upper Bound p Value
    ##  2016.50   -0.001             -0.015              0.011   0.887
    ##  2016.75   -0.005             -0.020              0.010   0.490
    ##  2017.00   -0.005             -0.020              0.007   0.433
    ##  2017.25   -0.012             -0.027              0.002   0.104
    ##  2017.50   -0.018             -0.032             -0.003   0.038
    ##  2017.75   -0.021             -0.035             -0.006   0.014
    ##  2018.00   -0.024             -0.039             -0.009   0.008
    ##  2018.25   -0.029             -0.044             -0.014   0.006
    ##  2018.50   -0.028             -0.042             -0.013   0.009
    ##  2018.75   -0.030             -0.045             -0.016   0.011
    ##  2019.00   -0.034             -0.049             -0.019   0.014
    ##  2019.25   -0.037             -0.052             -0.022   0.014
    ##  2019.50   -0.040             -0.055             -0.023   0.009
    ##  2019.75   -0.042             -0.056             -0.027   0.014
    ##  2020.00   -0.044             -0.062             -0.030   0.013
    ##  2020.25   -0.047             -0.062             -0.030   0.013
    ##  2020.50   -0.049             -0.064             -0.032   0.007
    ##  2020.75   -0.052             -0.069             -0.037   0.011

``` r
plot(syn) 
```

![](Part-Forty-Four_files/figure-GFM/unnamed-chunk-12-1.png)<!-- -->

We see that the synthetic control method predicts a decrease of about 5%
by the end of 2020. Let’s also compute the augmented estimate.

``` r
asyn <- augsynth(log_rgdp ~ treated, country, date_dec, brexit_analysis, progfunc = 'Ridge', scm = TRUE)
summary(asyn)
```

    ## 
    ## Call:
    ## single_augsynth(form = form, unit = !!enquo(unit), time = !!enquo(time), 
    ##     t_int = t_int, data = data, progfunc = "Ridge", scm = TRUE)
    ## 
    ## Fit to 24 units and 86+18 = 104 time points; 1 treated at date_dec 2016.5.
    ## 
    ## 23 donor units used with weights of 0.002 to 0.226
    ## Average ATT Estimate (p Value for Joint Null):  -0.0289   ( 0.012 )
    ## L2 Imbalance: 0.050
    ## Percent improvement from uniform weights: 85.3%
    ## 
    ## Avg Estimated Bias: 0.000
    ## 
    ## Inference type: Conformal inference
    ## 
    ##     Time Estimate 95% CI Lower Bound 95% CI Upper Bound p Value
    ##  2016.50   -0.001             -0.016              0.014   0.838
    ##  2016.75   -0.005             -0.020              0.009   0.474
    ##  2017.00   -0.006             -0.020              0.009   0.409
    ##  2017.25   -0.013             -0.027              0.002   0.086
    ##  2017.50   -0.018             -0.035             -0.003   0.044
    ##  2017.75   -0.021             -0.036             -0.006   0.007
    ##  2018.00   -0.024             -0.042             -0.007   0.008
    ##  2018.25   -0.029             -0.044             -0.014   0.012
    ##  2018.50   -0.028             -0.042             -0.013   0.006
    ##  2018.75   -0.030             -0.045             -0.016   0.009
    ##  2019.00   -0.034             -0.049             -0.019   0.012
    ##  2019.25   -0.037             -0.055             -0.020   0.015
    ##  2019.50   -0.040             -0.058             -0.023   0.015
    ##  2019.75   -0.042             -0.059             -0.024   0.007
    ##  2020.00   -0.044             -0.062             -0.027   0.012
    ##  2020.25   -0.047             -0.065             -0.030   0.009
    ##  2020.50   -0.050             -0.067             -0.032   0.008
    ##  2020.75   -0.052             -0.069             -0.035   0.009

``` r
plot(asyn) 
```

![](Part-Forty-Four_files/figure-GFM/unnamed-chunk-14-1.png)<!-- -->

We got almost the same result.

## Difference-in-Differences

Let us also use a DID estimate.

``` r
library(synthdid)
brexit_analysis_panel <-  panel.matrices(data.frame(Country = brexit_analysis$country, T = brexit_analysis$date_dec, Y = brexit_analysis$log_rgdp, treated = brexit_analysis$treated))
did_est <- did_estimate(brexit_analysis_panel$Y,brexit_analysis_panel$N0, brexit_analysis_panel$T0)
did_est[1][1]
```

    ## [1] -0.04938044

``` r
synthdid_plot(did_est)
```

![](Part-Forty-Four_files/figure-GFM/unnamed-chunk-15-1.png)<!-- -->

We immediately notice that the counterfactual is clearly not parallel
with the pre-treatment trend and thus the estimator produced by TWFE is
biased. Hence, let us use synthetic difference-in-differences instead.

``` r
sdid_est <- synthdid_estimate(brexit_analysis_panel$Y,brexit_analysis_panel$N0, brexit_analysis_panel$T0)
sdid_est[1][1]
```

    ## [1] -0.02413582

``` r
synthdid_plot(sdid_est)
```

![](Part-Forty-Four_files/figure-GFM/unnamed-chunk-16-1.png)<!-- -->

``` r
synthdid_effect_curve(sdid_est)
```

    ##  [1]  0.001538356 -0.003834737 -0.002371415 -0.008788935 -0.014870372
    ##  [6] -0.018220338 -0.021413481 -0.025650483 -0.022551384 -0.024904091
    ## [11] -0.028085921 -0.031175352 -0.033918443 -0.035748314 -0.037878540
    ## [16] -0.040087211 -0.042172606 -0.044311494

The estimated effect of Brexit by the end of 2020 is about -4%. Overall,
we see that all three methods provided similar results.

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-brodersen2015inferring" class="csl-entry">

Brodersen, Kay H, Fabian Gallusser, Jim Koehler, Nicolas Remy, and
Steven L Scott. 2015. *Inferring Causal Impact Using Bayesian Structural
Time-Series Models*.

</div>

</div>
