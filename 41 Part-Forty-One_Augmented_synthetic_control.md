# The First Casualty of Statistics: Part Forty One
<big>**Augmented Synthetic Control**</big>

<br/>
Jiří Fejlek

2026-12-20
<br/>

<br/> In the previous presentation, we presented the synthetic control method,
which constructs a counterfactual for a given treated unit as a convex
combination (i.e., weighted average) of control-group units. We learned
that, provided we exactly match the observed evolutions of the outcome
and the relevant pre-treatment covariates for the treated unit with its
synthetic counterfactual counterpart over a sufficiently long
pre-treatment period, the synthetic counterfactual unbiasedly estimates
the true counterfactual (assuming a linear factor model of outcomes).

Since the synthetic control is a weighted average of control-group
units, it allows a simple interpretation of the estimate and avoids
extrapolation from the data. However, a disadvantage of this
construction is that if the pre-treatment evolution of the treated unit
*does not lie within the convex hull* of the control units, the
synthetic control method will be unable to match the pre-treatment
evolutions, leading to bias in the estimate.

The *augmented synthetic control method* extends the construction of
synthetic controls beyond a simple weighted average of the treated
units. This mitigates the bias of synthetic controls when the
pre-treatment evolution of the treated unit is not an exact convex
combination of the control units, at the cost of introducing some
extrapolation into the estimate. <br/>

## Table of Contents

- [Kansas Dataset](#kansas-dataset)
- [Synthetic Control Method](#synthetic-control-method)
- [Augmented Synthetic Control
  Method](#augmented-synthetic-control-method)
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

``` r
library('augsynth')
```

## Kansas Dataset

To demonstrate the augmented synthetic control method, we will use the
Kansas dataset from the *augsynth* package
(<https://github.com/ebenmichael/augsynth>). This dataset contains data
on U.S. states from 1990 to 2016 to investigate the effect of the 2012
Kansas tax cuts on Kansas GDP.

``` r
options(width=2000)
kansas <- read.csv('C:/Users/elini/Desktop/first casualty/kansas.csv')
head(kansas)
```

    ##   fips year qtr   state      gdp revenuepop rev_state_total rev_local_total popestimate qtrly_estabs_count month1_emplvl month2_emplvl month3_emplvl total_qtrly_wages taxable_qtrly_wages avg_wkly_wage year_qtr treated gdpcapita    lngdp lngdpcapita revstatecapita revlocalcapita emplvl1capita emplvl2capita emplvl3capita emplvlcapita totalwagescapita taxwagescapita avgwklywagecapita estabscapita abb
    ## 1    1 1990   1 Alabama 71610.00         NA              NA              NA     4050055              86586       1571410       1572535       1581994        7832159837                   0           382  1990.00       0  17681.24 11.17899    9.780260             NA             NA     0.3879972     0.3882750     0.3906105    0.3889609         1933.840              0               382   0.02137897  AL
    ## 2    1 1990   2 Alabama 72718.25         NA              NA              NA     4062330              86188       1599077       1610310       1618397        8107228382                   0           388  1990.25       0  17900.62 11.19435    9.792591             NA             NA     0.3936354     0.3964006     0.3983913    0.3961424         1995.709              0               388   0.02121639  AL
    ## 3    1 1990   3 Alabama 73826.50         NA              NA              NA     4074606              86799       1599355       1604376       1611040        8102930357                   0           388  1990.50       0  18118.69 11.20947    9.804699             NA             NA     0.3925178     0.3937500     0.3953855    0.3938844         1988.642              0               388   0.02130243  AL
    ## 4    1 1990   4 Alabama 74934.75         NA              NA              NA     4086881              87915       1612133       1614907       1615504        8725347965                   0           416  1990.75       0  18335.44 11.22437    9.816591             NA             NA     0.3944654     0.3951441     0.3952902    0.3949666         2134.965              0               416   0.02151152  AL
    ## 5    1 1991   1 Alabama 76043.00         NA              NA              NA     4099156              91626       1581388       1580574       1590768        8165870493                   0           396  1991.00       0  18550.89 11.23905    9.828273             NA             NA     0.3857838     0.3855852     0.3880721    0.3864804         1992.086              0               396   0.02235241  AL
    ## 6    1 1991   2 Alabama 77347.25         NA              NA              NA     4112871              91880       1598886       1607915       1611020        8424720751                   0           404  1991.25       0  18806.15 11.25606    9.841939             NA             NA     0.3887518     0.3909471     0.3917021    0.3904670         2048.380              0               404   0.02233963  AL

- **fips**: state FIPS code
- **year**
- **qtr**: calendar quarter
- **state**
- **gdp**: gross domestic product
- **revenuepop**: total revenue per capita
- **rev_state_total**: state revenue
- **rev_local_total**: local revenue
- **popestimate**: state population estimate
- **qtrly_estabs_count**: quarterly count of business establishments
- **month1_emplvl**: employment level in month 1 of the quarter
- **month2_emplvl**: employment level in month 2 of the quarter
- **month3_emplvl**: employment level in month 3 of the quarter
- **total_qtrly_wages**: total quarterly wages
- **taxable_qtrly_wages**: taxable quarterly wages
- **avg_wkly_wage**: average weekly wage

The evolution of GDP for each U.S. state is as follows (the dashed line
denotes the adaptation of Kansas tax cuts).

``` r
ggplot(kansas, aes(x = year_qtr, y = lngdpcapita, group = state)) +
  geom_vline(xintercept = 2012.25, linetype = "dashed", color = 'black') +
  geom_line(
    data = ~ filter(.x, state != 'Kansas'),
    color = "gray80",
    linewidth = 0.7
  ) +
  geom_line(
    data = ~ filter(.x, state == 'Kansas'),
    color = "red",
    linewidth = 1.2
  ) +
  theme_minimal() +
  labs(title = 'Log GDP per capita across USA states 1990-2016', subtitle = 'Kansas (red) and other states', x = 'Year', y = 'GDP per capita')
```

![](Part-Forty-One_files/figure-GFM/unnamed-chunk-4-1.png)<!-- -->

Let us estimate the effect of the tax-cut policy on GDP. We will mostly
follow the demonstrations in this presentation:
<https://carlos-mendez.org/tutorials/r_augsynth/> and
<https://github.com/ebenmichael/augsynth/blob/master/vignettes/singlesynth-vignette.md>.

## Synthetic Control Method

Let us first use the standard synthetic control method from the previous
part. We will use the package augsynth
(<https://github.com/ebenmichael/augsynth>), which also allows us to
estimate the augmented synthetic control method we will introduce in a
bit. In addition, we will match on pre-treatment outcomes, i.e., using
no covariates.

``` r
library(augsynth)
syn <- augsynth(lngdpcapita ~ treated, state, year_qtr, kansas, progfunc = "None", scm = TRUE)
summary(syn)
```

    ## 
    ## Call:
    ## single_augsynth(form = form, unit = !!enquo(unit), time = !!enquo(time), 
    ##     t_int = t_int, data = data, progfunc = "None", scm = TRUE)
    ## 
    ## Fit to 50 units and 89+16 = 105 time points; 1 treated at year_qtr 2012.25.
    ## 
    ## 7 donor units used with weights of 0.053 to 0.301
    ## Average ATT Estimate (p Value for Joint Null):  -0.0294   ( 0.32 )
    ## L2 Imbalance: 0.083
    ## Percent improvement from uniform weights: 79.5%
    ## 
    ## Avg Estimated Bias: NA
    ## 
    ## Inference type: Conformal inference
    ## 
    ##     Time Estimate 95% CI Lower Bound 95% CI Upper Bound p Value
    ##  2012.25   -0.018             -0.042              0.011   0.098
    ##  2012.50   -0.041             -0.070             -0.015   0.021
    ##  2012.75   -0.033             -0.062             -0.007   0.046
    ##  2013.00   -0.019             -0.043              0.005   0.109
    ##  2013.25   -0.029             -0.053              0.000   0.042
    ##  2013.50   -0.046             -0.073             -0.020   0.017
    ##  2013.75   -0.032             -0.056             -0.010   0.021
    ##  2014.00   -0.045             -0.074             -0.018   0.022
    ##  2014.25   -0.043             -0.079             -0.014   0.017
    ##  2014.50   -0.029             -0.066              0.000   0.048
    ##  2014.75   -0.018             -0.058              0.011   0.153
    ##  2015.00   -0.029             -0.066              0.005   0.075
    ##  2015.25   -0.019             -0.056              0.010   0.127
    ##  2015.50   -0.022             -0.063              0.010   0.119
    ##  2015.75   -0.019             -0.055              0.013   0.177
    ##  2016.00   -0.028             -0.067              0.006   0.107

``` r
plot(syn) 
```

![](Part-Forty-One_files/figure-GFM/unnamed-chunk-6-1.png)<!-- -->

The donor weights are as follows.

``` r
weights <- syn$weights[, 1]
round(sort(weights[weights > 0.001], decreasing = TRUE), 3) 
```

    ## South Carolina     Washington          Texas   North Dakota  West Virginia         Alaska       Kentucky 
    ##          0.301          0.220          0.146          0.129          0.085          0.065          0.053

The confidence intervals and p-values are based on the conformal
inference from (Chernozhukov et al. 2021). The average treatment effect
across all time periods is as follows.

``` r
summary(syn, inf_type = "conformal")$average_att
```

    ##                           Value    Estimate Std.Error p_val lower_bound upper_bound
    ## 1 Average Post-Treatment Effect -0.02943474        NA 0.342          NA          NA

We see that the effect is negative but not significant. The package
*augsynth* also offers two jackknife methods: *jackknife* performs
leave-one-out over donors, and *jackknife+* performs leave-one-out over
pre-treatment time periods.

``` r
summary(syn, inf_type = "jackknife")$average_att
```

    ##                           Value    Estimate Std.Error
    ## 1 Average Post-Treatment Effect -0.02943474 0.0319337

``` r
summary(syn, inf_type = "jackknife+")$average_att
```

    ##                           Value    Estimate Std.Error lower_bound  upper_bound
    ## 1 Average Post-Treatment Effect -0.02943474        NA -0.04995698 -0.008214036

We can also perform the placebo test.

``` r
plot(syn, plot_type = "placebo")
```

![](Part-Forty-One_files/figure-GFM/unnamed-chunk-11-1.png)<!-- -->

We see that the treated trajectory does not stand out much. Overall, we
conclude that the effect of tax cuts appears negative, but the
significance of the result is quite weak. However, we notice a notable
pre-treatment negative gap that is as large as the post-treatment gap.
Since the match of pre-treatment outcomes is far from perfect, the
estimated post-treatment synthetic counterfactuals could be
significantly biased.

## Augmented Synthetic Control Method

To improve the accuracy of pre-treatment matching, we will employ the
augmented synthetic control method from (Ben-Michael et al. 2021). The
augmented synthetic controls are given as
``` math
\hat Y_{1,t}^\text{aug} = \sum_{j \neq 1} w_j^* Y_{j,t} + \left( \hat Y_{1,T} - \sum_{j \neq 1} w_j^* \hat Y_{j,t}\right) =  \hat Y_{1,T} + \sum_{j \neq 1} w_j^* \left(Y_{j,t}-\hat Y_{j,t} \right),
```
where $`w_^*`$ denotes the standard synthetic control weights and
$`\hat Y`$ denotes modeled outcomes. Consequently, the augmented
synthetic control method is the synthetic control method adjusted with
outcome regression, analogous to the doubly robust methods we know from
earlier parts.

(Ben-Michael et al. 2021) suggest using a ridge regression model (linear
regression with ridge penalty)
``` math
\hat{Y}_{j,t} = \hat m(X_j) = \hat\eta_0^\text{ridge} + X_j \hat\eta^\text{ridge},
```
where $`X_j`$ are covariates and where $`\eta_0^\text{ridge}`$,
$`\eta^\text{ridge}`$ regression coefficients of ridge regression of
$`Y_{j,t}`$ on $`X_j`$. Hence,
``` math
\hat Y_{1,t}^\text{aug} = \sum_{j \neq 1} w_j^* Y_{j,t} + \left( X_1 - \sum_{j \neq 1} w_j^* X_j\right)\hat \eta^\text{ridge}
```

It can be shown that (Ben-Michael et al. 2021)
``` math
\hat Y_{1,t}^\text{aug} =  \sum_{j \neq 1} w_j^\text{aug} Y_{j,t}
```
where
``` math
w_j^\text{aug} = w_j^* + (X_1 - X_{-1}^T w^*)^T(X_{-1}^TX_{-1} + \lambda^\text{ridge}I)^{-1}X_j 
```
is a solution to the optimization problem
``` math
 \min_{w, \sum w=1} \frac{1}{2\lambda^\text{ridge}} \Vert X_1- X_{-1}w \Vert^2_2 + \frac{1}{2} \Vert w - w^* \Vert^2_2.
```
  
Here, $`X_1`$ denotes the vector of covariates for the treated unit, and
$`X_{-1}`$ is the matrix of covariates for the control units.

We can make several important observations from these results. Firstly,
the augmented weights are the synthetic control method weights with a
penalization term proportional to the ridge penalty hyperparameter
$`1/2\lambda^\text{ridge}`$. If $`1/2\lambda^\text{ridge}`$ is very
small, we recover the original weights. If the factor is large, the
penalty $`\Vert X_1- X_{-1}w \Vert^2_2`$ will dominate and the augmented
weights will shift far away from the convex weights $`w^*`$.

This brings us to the second observation. Some weights can be negative;
hence, the synthetic control can lie outside the convex hull of donors.
How much the solution can deviate from the convex hull depends on the
size of the ridge penalty
$`\frac{1}{2\lambda^\text{ridge}} \Vert X_1 - X_{-1} w \Vert^2_2`$. This
also means that if the exact balance is possible, the penalty will be
zero and the augmented weights will coincide with $`w^*`$.

We can fit the augmented synthetic control by setting *progfunc =
‘Ridge’*.

``` r
asyn <- augsynth(lngdpcapita ~ treated, state, year_qtr, kansas, progfunc = 'Ridge', scm = TRUE)
summary(asyn)
```

    ## 
    ## Call:
    ## single_augsynth(form = form, unit = !!enquo(unit), time = !!enquo(time), 
    ##     t_int = t_int, data = data, progfunc = "Ridge", scm = TRUE)
    ## 
    ## Fit to 50 units and 89+16 = 105 time points; 1 treated at year_qtr 2012.25.
    ## 
    ## 49 donor units used with weights of 0.001 to 0.316
    ## Average ATT Estimate (p Value for Joint Null):  -0.0401   ( 0.092 )
    ## L2 Imbalance: 0.062
    ## Percent improvement from uniform weights: 84.7%
    ## 
    ## Avg Estimated Bias: 0.011
    ## 
    ## Inference type: Conformal inference
    ## 
    ##     Time Estimate 95% CI Lower Bound 95% CI Upper Bound p Value
    ##  2012.25   -0.022             -0.044              0.003   0.066
    ##  2012.50   -0.047             -0.076             -0.022   0.018
    ##  2012.75   -0.043             -0.071             -0.010   0.029
    ##  2013.00   -0.030             -0.058             -0.004   0.031
    ##  2013.25   -0.041             -0.067             -0.012   0.026
    ##  2013.50   -0.059             -0.088             -0.030   0.021
    ##  2013.75   -0.045             -0.073             -0.019   0.014
    ##  2014.00   -0.058             -0.087             -0.026   0.017
    ##  2014.25   -0.055             -0.087             -0.020   0.022
    ##  2014.50   -0.041             -0.080             -0.006   0.032
    ##  2014.75   -0.029             -0.068              0.006   0.064
    ##  2015.00   -0.040             -0.082              0.000   0.065
    ##  2015.25   -0.030             -0.066              0.002   0.057
    ##  2015.50   -0.033             -0.072              0.000   0.057
    ##  2015.75   -0.029             -0.071              0.010   0.059
    ##  2016.00   -0.038             -0.087              0.001   0.047

The ridge hyperparameter $`\lambda^\text{ridge}`$ is determined using
leave-one-out cross-validation (using the 1se rule from the minimum of
the mean squared prediction error).

``` r
plot(asyn, plot_type = "cv")
```

![](Part-Forty-One_files/figure-GFM/unnamed-chunk-13-1.png)<!-- -->

We can check that some weights are now negative.

``` r
weights <- asyn$weights[, 1]
round(sort(weights[abs(weights) > 0.001], decreasing = TRUE), 3) 
```

    ## South Carolina     Washington          Texas   North Dakota  West Virginia         Alaska       Kentucky       Oklahoma           Utah     New Jersey       Illinois        Montana    Connecticut North Carolina        Indiana       New York         Hawaii   Pennsylvania     California       Missouri    Mississippi           Ohio           Iowa        Wyoming       Nebraska         Oregon        Alabama      Tennessee        Vermont        Florida      Wisconsin       Colorado  Massachusetts       Virginia     New Mexico       Michigan      Minnesota          Idaho          Maine       Arkansas  New Hampshire       Delaware       Maryland   Rhode Island        Georgia         Nevada      Louisiana 
    ##          0.316          0.237          0.178          0.123          0.085          0.071          0.067          0.030          0.018          0.016          0.015          0.010          0.010          0.009          0.009          0.008          0.008          0.007          0.006          0.006          0.005          0.004          0.003          0.003          0.002          0.001         -0.002         -0.002         -0.003         -0.003         -0.004         -0.004         -0.004         -0.007         -0.008         -0.008         -0.008         -0.009         -0.010         -0.011         -0.011         -0.013         -0.013         -0.016         -0.021         -0.026         -0.063

The average treatment effect is as follows.

``` r
summary(asyn, inf_type = "conformal")$average_att
```

    ##                           Value    Estimate Std.Error p_val lower_bound upper_bound
    ## 1 Average Post-Treatment Effect -0.04006292        NA 0.084          NA          NA

``` r
summary(syn, inf_type = "jackknife")$average_att
```

    ##                           Value    Estimate Std.Error
    ## 1 Average Post-Treatment Effect -0.02943474 0.0319337

``` r
summary(syn, inf_type = "jackknife+")$average_att
```

    ##                           Value    Estimate Std.Error lower_bound  upper_bound
    ## 1 Average Post-Treatment Effect -0.02943474        NA -0.04995698 -0.008214036

We see that the estimated effect appears to be slightly stronger. Let us
check the match on pre-treatment trends.

``` r
plot(asyn) 
```

![](Part-Forty-One_files/figure-GFM/unnamed-chunk-18-1.png)<!-- -->

We see that the pre-trend gap has improved a bit compared to the
post-treatment gap. Let us add pre-treatment covariates into the model.

``` r
covsyn <- augsynth(lngdpcapita ~ treated |log(revstatecapita) +
                     log(revlocalcapita) + log(avgwklywagecapita) +
                     estabscapita + emplvlcapita,
                   state, year_qtr, kansas, progfunc = "ridge", scm = TRUE)
summary(covsyn)
```

    ## 
    ## Call:
    ## single_augsynth(form = form, unit = !!enquo(unit), time = !!enquo(time), 
    ##     t_int = t_int, data = data, progfunc = "ridge", scm = TRUE)
    ## 
    ## Fit to 50 units and 89+16 = 105 time points; 1 treated at year_qtr 2012.25.
    ## 
    ## 49 donor units used with weights of 0.004 to 0.356
    ## Average ATT Estimate (p Value for Joint Null):  -0.061   ( 0.13 )
    ## L2 Imbalance: 0.054
    ## Percent improvement from uniform weights: 86.6%
    ## 
    ## Covariate L2 Imbalance: 0.005
    ## Percent improvement from uniform weights: 97.6%
    ## 
    ## Avg Estimated Bias: 0.027
    ## 
    ## Inference type: Conformal inference
    ## 
    ##     Time Estimate 95% CI Lower Bound 95% CI Upper Bound p Value
    ##  2012.25   -0.021             -0.039              0.007   0.068
    ##  2012.50   -0.047             -0.076             -0.014   0.025
    ##  2012.75   -0.050             -0.089             -0.007   0.030
    ##  2013.00   -0.045             -0.074             -0.017   0.035
    ##  2013.25   -0.055             -0.088             -0.027   0.020
    ##  2013.50   -0.071             -0.105             -0.038   0.020
    ##  2013.75   -0.058             -0.086             -0.020   0.023
    ##  2014.00   -0.081             -0.119             -0.027   0.024
    ##  2014.25   -0.078             -0.122             -0.024   0.028
    ##  2014.50   -0.065             -0.114             -0.021   0.032
    ##  2014.75   -0.057             -0.110             -0.008   0.038
    ##  2015.00   -0.075             -0.124             -0.022   0.039
    ##  2015.25   -0.063             -0.106             -0.014   0.021
    ##  2015.50   -0.067             -0.106             -0.019   0.023
    ##  2015.75   -0.063             -0.112             -0.009   0.017
    ##  2016.00   -0.078             -0.127             -0.019   0.028

``` r
summary(covsyn, inf_type = "conformal")$average_att
```

    ##                           Value    Estimate Std.Error p_val lower_bound upper_bound
    ## 1 Average Post-Treatment Effect -0.06098184        NA 0.108          NA          NA

``` r
summary(covsyn, inf_type = "jackknife")$average_att
```

    ##                           Value    Estimate  Std.Error
    ## 1 Average Post-Treatment Effect -0.06098184 0.01214789

``` r
summary(covsyn, inf_type = "jackknife+")$average_att
```

    ##                           Value    Estimate Std.Error lower_bound upper_bound
    ## 1 Average Post-Treatment Effect -0.06098184        NA -0.07931393 -0.03937061

``` r
plot(covsyn) 
```

![](Part-Forty-One_files/figure-GFM/unnamed-chunk-23-1.png)<!-- -->

``` r
plot(covsyn, plot_type = "placebo") 
```

![](Part-Forty-One_files/figure-GFM/unnamed-chunk-24-1.png)<!-- -->

The treatment effect now appears even more strongly negative. In
addition, the pre-trend gaps are noticeably smaller than the
post-treatment gaps. However, we should note that the average treatment
effect remains not significant in two of the three tests. Overall, we
conclude that Kansas underperformed its counterfactual and, hence, that
the tax cut does not seem to stimulate economic growth.

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-ben2021augmented" class="csl-entry">

Ben-Michael, Eli, Avi Feller, and Jesse Rothstein. 2021. “The Augmented
Synthetic Control Method.” *Journal of the American Statistical
Association* 116 (536): 1789–803.

</div>

<div id="ref-chernozhukov2021exact" class="csl-entry">

Chernozhukov, Victor, Kaspar Wüthrich, and Yinchu Zhu. 2021. “An Exact
and Robust Conformal Inference Method for Counterfactual and Synthetic
Controls.” *Journal of the American Statistical Association* 116 (536):
1849–64.

</div>

</div>
