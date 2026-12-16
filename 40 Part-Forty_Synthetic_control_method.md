---
author: Jiří Fejlek
bibliography: first_casualty.bib
code_folding: hide
date: 2025-15-02
output:
  md_document:
    toc: true
    variant: GFM
title: "The First Casualty of Statistics: Part Forty"
---

- [Synthetic Control Method](#synthetic-control-method)
- [Basque Dataset](#basque-dataset)
  - [Synthetic Control for Basque
    Region](#synthetic-control-for-basque-region)
  - [Placebo Test](#placebo-test)
- [References](#references)

Synthetic Control Method

We discussed two main causal methods for analyzing longitudinal data in
the past chapters: differences-in-differences based on the parallel
trend assumption and the g-methods that rely on conditional
exchangeability. The synthetic control method introduced in (Abadie and
Gardeazabal 2003) offers an alternative approach to causal inference
when the assumptions of the aforementioned methods are in doubt.

The crux of synthetic control methods is similar to that of many other
causal inference methods: they rely on the imputation of
counterfactuals. Namely, a counterfactual for a given treated unit is
constructed as a non-negative weighted average of control-group unit
outcomes. This direct construction of counterfactuals from the observed
outcomes for the control units has several notable advantages
(Cunningham 2026). Firstly, synthetic control avoids extrapolation since
a counterfactual is by definition a convex combination of control units.
Secondly, synthetic control does not require access to post-treatment
outcomes when constructing the counterfactual since the fitting process
uses only pretreatment data. This means that we do not need to peek at
the results while specifying the model. And lastly, synthetic control is
quite transparent about how much each control unit contributes to the
counterfactual due to the explicit computation of weights.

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

## Synthetic Control Method

Let us describe the original synthetic control method by (Abadie and
Gardeazabal 2003) and (Abadie et al. 2010). Let $`Y_{j,t}`$ denote the
outcome for the \$ j\$-th unit at time $`t = 1, \ldots, T`$. Let
$`j = 1`$ denote the unit from the treated group, and let the remaining
units be from the control group. The synthetic control estimator of the
treatment effect for the treated unit at $`t \geq T_0`$ is (Cunningham
2026)
``` math
Y_{1,t} -  \sum_{j \neq 1} w_j^* Y_{j,t},
```
where $`T_0 > 1`$ is the time of treatment intervention and where
$`W^* = (w_2^, w_3^, \ldots)`$ is a vector of nonnegative weights, such
that $`\sum_{j \neq 1} w_j = 1`$. Consequently, the synthetic control
estimator of the treatment effect compares the observed evolution of the
treated unit $`Y_{1,t}`$ with an estimated counterfactual, computed as a
weighted average of the observed evolutions of the control units.

The natural question is how to compute the weights. In the standard
approach, we assume pre-treatment covariates $`X_d`$ for the treated
unit and $`X_c`$ for the control units, and we find the weights \$ W\$
that minimize *matching discrepancy* (Cunningham 2026)
``` math
\text{Matching Discrepancy} =\Vert X_d - X_cW \Vert_V = \sqrt{(X_d - X_cW)^T V (X_d - X_cW)}
```
such that $`\sum_{j \neq 1} w_j = 1`$ and $`w_j \geq 0`$ for all $`j`$.
The matrix $`V`$ is some symmetric and positive semidefinite matrix that
measures the “importance” of the pre-treatment covariates and is
determined from the data such that it minimizes *root mean squared
prediction error (RMSPE)* for the pre-treatment outcomes
``` math
\text{RMSPE} = \sum_{t=1}^{T_0-1} \left( Y_{1,t} - \sum_{j \neq 1} w_j^*(V) Y_{j,t}\right)^2
```

The motivation for the synthetic control method is the following (Abadie
et al. 2010). Let us assume that the potential outcomes under no
treatment can be expressed as a *linear factor model*
``` math
Y_{j,t}(0) = \delta_t + \theta_t X_j + \lambda_t\mu_j + \varepsilon_{j,t},
```
where $`\delta_t`$ is a common unobserved factor, $`\theta_t`$ is a
time-varying parameter for the observed covariates, $`\lambda_t`$
represents unobserved common time-varying factors and $`\mu_j`$
represents unobserved individual *factor loadings*, and
$`\varepsilon_{j,t}`$ are the random shocks with zero mean.

Let us assume that we found the weights $`W^*`$ such that
``` math
\sum_{j \neq 1} w_j^*X_j = X_1
```
and
``` math
\sum_{j \neq 1} w_j^*Y_{j,t} = Y_{1,t},
```
for all $`t < T_0`$ and $`\sum_{j \neq 1} w^*_j = 1`$ and
$`w^*_j \geq 0`$ for all $`j\neq 1`$. Then it can be shown that (Abadie
et al. 2010)
``` math
\mathbb{E}\left(Y_{1,t}(0) - \sum_{j \neq 1} w_j^*Y_{j,t}\right)
```
goes to zero as the number of pre-intervention periods, $`T_0-1`$,
increases. In other words, by matching pre-treatment outcomes and
observed covariates over a pre-treatment period that is long enough, we
can construct a synthetic control that matches even the unobserved
individual loadings, i.e., $`\sum_{j\neq 1}w^j \mu_j \approx \mu_1`$ and
hence,
``` math
\mathbb{E} \sum_{j\neq 1}w^*_j Y_{j,t} = \mathbb{E}\left(\sum_{j\neq 1}w^*_j \delta_t + \sum_{j\neq 1}w^*_j \theta_t X_j + \sum_{j\neq 1}w^*_j \lambda_t\mu_j + \sum_{j\neq 1}w^*_j \varepsilon_{j,t}\right) \approx  \mathbb{E}\left(\delta_t + \theta_t X_1 + \lambda_t \mu_1 + \sum_{j\neq 1}w^*_j \varepsilon_{j,t}\right) = \mathbb{E} Y_{1,t}
```

In practice, there is often no set of weights such that the conditions
hold exactly. Consequently, the algorithm we described above seeks to
meet these matching conditions approximately.

## Basque Dataset

Let us apply the synthetic control method to the data originally used to
demonstrate the method for the first time in (Abadie and Gardeazabal
2003). The goal of the analysis was to determine the economic impact of
sustained terrorist activity in the Basque region of Spain, which began
in 1970.

``` r
basque <- read.csv('C:/Users/elini/Desktop/first casualty/basque.csv')
head(basque)
```

    ##   regionno     regionname year   gdpcap sec.agriculture sec.energy sec.industry
    ## 1        1 Spain (Espana) 1955 2.354542              NA         NA           NA
    ## 2        1 Spain (Espana) 1956 2.480149              NA         NA           NA
    ## 3        1 Spain (Espana) 1957 2.603613              NA         NA           NA
    ## 4        1 Spain (Espana) 1958 2.637104              NA         NA           NA
    ## 5        1 Spain (Espana) 1959 2.669880              NA         NA           NA
    ## 6        1 Spain (Espana) 1960 2.869966              NA         NA           NA
    ##   sec.construction sec.services.venta sec.services.nonventa school.illit
    ## 1               NA                 NA                    NA           NA
    ## 2               NA                 NA                    NA           NA
    ## 3               NA                 NA                    NA           NA
    ## 4               NA                 NA                    NA           NA
    ## 5               NA                 NA                    NA           NA
    ## 6               NA                 NA                    NA           NA
    ##   school.prim school.med school.high school.post.high popdens invest
    ## 1          NA         NA          NA               NA      NA     NA
    ## 2          NA         NA          NA               NA      NA     NA
    ## 3          NA         NA          NA               NA      NA     NA
    ## 4          NA         NA          NA               NA      NA     NA
    ## 5          NA         NA          NA               NA      NA     NA
    ## 6          NA         NA          NA               NA      NA     NA

The variables in the model are as follows.

- **gdpcap**: real GDP per capita
- **sec.agriculture**: agriculture, forestry, and fishing production
  share
- **sec.energy**: energy and water production share
- **sec.industry**: industrial sector production share
- **sec.construction**: construction and engineering production share
- **sec.services.venta**: marketable services production share
- **sec.services.nonventa**: nonmarketable services production share
- **school.illit**: illiterate population
- **school.prim**: population with primary education or without formal
  studies
- **school.med**: population with some high school education
- **school.high**: population with high school degree
- **school.post.high**: population with tertiary education
- **popdens**: population density
- **invest**: gross total investment as a share of GDP

Let us plot the evolution of GDP per capita for each region.

``` r
ggplot(basque %>%  filter(regionno != 1), aes(x = year, y = gdpcap, group = regionname)) +
  geom_vline(xintercept = 1970, linetype = "dashed", color = 'black') +
  geom_line(
    data = ~ filter(.x, regionno != '17'),
    color = "gray80",
    linewidth = 0.7
  ) +
  geom_line(
    data = ~ filter(.x, regionno == '17'),
    color = "red",
    linewidth = 1.2
  ) +
  theme_minimal() +
  labs(title = 'GDP per capita across Spanish regions 1955-1997', subtitle = 'Basque Country (red) and other regions', x = 'Year', y = 'GDP per capita')
```

![](Part-Forty_files/figure-GFM/unnamed-chunk-3-1.png)<!-- -->

We see that the GDP path for the Basque region is somewhat similar to
other regions. To determine how much the GDP was affected by the
terrorist attack that began in 1970, we will estimate a counterfactual
using data from the other Spanish regions.

### Synthetic Control for Basque Region

Let us compute the synthetic control counterfactual using the package
*Synth* (<https://cran.r-project.org/web/packages/Synth/index.html>). To
use it, we first need to transform the dataset into the appropriate
format using *dataprep*. Here, we define the pre-treatment and
post-treatment periods, the outcome variable, and the covariates used to
compute the weights. We include all the predictors and the pre-treatment
outcomes. All the predictors are averaged across the time period.

Averaging is actually quite important when adding the pre-treatment
outcomes as predictors into the standard synthetic control method. If
one uses all lagged outcome variables as separate predictors, then all
other covariates become irrelevant to the weight computation (Kaul et
al. 2015) (this is due to the outer optimization step that computes the
matrix $`V`$).

``` r
library('Synth')

data_synth <- dataprep(
  foo = basque,
  predictors = c("school.illit", "school.prim", "school.med",
                 "school.high", "school.post.high", "invest"),
  predictors.op = "mean",
  time.predictors.prior = 1964:1969,
  special.predictors = list(
    list("gdpcap", 1960:1969 ,"mean"),
    list("sec.agriculture", seq(1961, 1969, 2), "mean"),
    list("sec.energy", seq(1961, 1969, 2), "mean"),
    list("sec.industry", seq(1961, 1969, 2), "mean"),
    list("sec.construction", seq(1961, 1969, 2), "mean"),
    list("sec.services.venta", seq(1961, 1969, 2), "mean"),
    list("sec.services.nonventa", seq(1961, 1969, 2), "mean"),
    list("popdens",               1969,               "mean"),
    list("invest", 1964:1969 ,"mean")),
  dependent = "gdpcap",
  unit.variable = "regionno",
  unit.names.variable = "regionname",
  time.variable = "year",
  treatment.identifier = 17,
  controls.identifier = c(2:16, 18),
  time.optimize.ssr = 1960:1969,
  time.plot = 1955:1997)
```

We compute the weights using the function *synth*.

``` r
synth.out <- synth(data_synth)
```

Let us check the weights.

``` r
data.frame(
  region = unique(basque$regionname[basque$regionno != 1 & basque$regionno != 17]),
  weights = synth.out$solution.w
)
```

    ##                          region     w.weight
    ## 2                     Andalucia 5.703434e-09
    ## 3                        Aragon 8.473038e-09
    ## 4        Principado De Asturias 2.751078e-07
    ## 5              Baleares (Islas) 2.659182e-09
    ## 6                      Canarias 1.214316e-08
    ## 7                     Cantabria 4.081920e-07
    ## 8               Castilla Y Leon 8.411746e-09
    ## 9            Castilla-La Mancha 1.657424e-08
    ## 10                     Cataluna 8.508162e-01
    ## 11         Comunidad Valenciana 5.850010e-08
    ## 12                  Extremadura 8.027746e-09
    ## 13                      Galicia 2.228218e-08
    ## 14        Madrid (Comunidad De) 1.491830e-01
    ## 15           Murcia (Region de) 1.356218e-08
    ## 16 Navarra (Comunidad Foral De) 1.779755e-08
    ## 18                   Rioja (La) 2.537137e-08

We see that the counterfactual was constructed from only two regions:
Cataluña and Madrid. We can check that this is because Catalonia and
Madrid have the most similar economies to the Basque Country.

``` r
# Basque
apply(basque[basque$regionno == 17,4:17],2,mean, na.rm = TRUE)
```

    ##                gdpcap       sec.agriculture            sec.energy 
    ##              6.653371              6.844000              4.106000 
    ##          sec.industry      sec.construction    sec.services.venta 
    ##             45.082000              6.150000             33.754000 
    ## sec.services.nonventa          school.illit           school.prim 
    ##              4.072000             39.888465           1031.742299 
    ##            school.med           school.high      school.post.high 
    ##             90.358668             25.727525             13.479720 
    ##               popdens                invest 
    ##            246.889999             19.950259

``` r
# Cataluna
apply(basque[basque$regionno == 10,4:17],2,mean, na.rm = TRUE)
```

    ##                gdpcap       sec.agriculture            sec.energy 
    ##               6.95200               6.93600               2.88000 
    ##          sec.industry      sec.construction    sec.services.venta 
    ##              40.05600               6.70600              39.06800 
    ## sec.services.nonventa          school.illit           school.prim 
    ##               4.35600             277.93524            2883.36174 
    ##            school.med           school.high      school.post.high 
    ##             215.16548              63.60831              32.37461 
    ##               popdens                invest 
    ##             153.12000              19.21998

``` r
# Madrid
apply(basque[basque$regionno == 14,4:17],2,mean, na.rm = TRUE)
```

    ##                gdpcap       sec.agriculture            sec.energy 
    ##              7.423216              1.864000              2.074000 
    ##          sec.industry      sec.construction    sec.services.venta 
    ##             23.834000              8.358000             52.714000 
    ## sec.services.nonventa          school.illit           school.prim 
    ##             11.162000            133.158962           1856.074280 
    ##            school.med           school.high      school.post.high 
    ##            269.961647             62.458658             57.704985 
    ##               popdens                invest 
    ##            442.450012             15.030460

Let’s plot the synthetic control counterfactual for the Basque.

``` r
path.plot(dataprep.res = data_synth, synth.res = synth.out,Xlab="Year",Ylab="GDP Per Capita")
abline(v=1969,lty=2,col="blue")
title("Actual vs Synthetic GDP for Basque")
```

![](Part-Forty_files/figure-GFM/unnamed-chunk-10-1.png)<!-- -->

We see that the counterfactual suggests that the terrorist attacks
caused a decrease in GDP. Crucially, we also observe that the
pre-treatment counterfactual is very close to the observed trajectory,
which is necessary for the synthetic control method to be reliable.

### Placebo Test

One major disadvantage of the synthetic control method is that it only
provides the point estimates of the counterfactual. So it is hard to
assess whether the observed difference is large or small given the
amount of data we have available.

The standard approach to assess the variability in the data is the
placebo test, in which we treat control (donor) units as treated and
repeat the synthetic control method.

``` r
library('SCtools')
placebo <- generate.placebos(dataprep.out = data_synth, synth.out = synth.out, strategy = "multisession")
plot_placebos(placebo)
```

![](Part-Forty_files/figure-GFM/unnamed-chunk-11-1.png)<!-- -->

We see that the synthetic control for the Basque Country is not that
different from the synthetic controls for the control units. To assess
this more formally, we compute mean squared prediction error (MSPE) of
the synthetic control. Since some of the synthetic controls might be
poor due to the lack of pre-treatment fit, we will look at mean squared
prediction error ratios (post-treatment divided by pre-treatment).

``` r
mspe.test(placebo)
```

    ## $p.val
    ## [1] 0.5294118
    ## 
    ## $test
    ##     MSPE.ratios                         unit
    ## 1   431.2272383                    Andalucia
    ## 2   110.1950235                       Aragon
    ## 3  3015.8363186       Principado De Asturias
    ## 4    19.3382189             Baleares (Islas)
    ## 5    52.2814355                     Canarias
    ## 6   538.5341072                    Cantabria
    ## 7    40.6203238              Castilla Y Leon
    ## 8    39.9480100           Castilla-La Mancha
    ## 9    32.1091763                     Cataluna
    ## 10  119.3991522         Comunidad Valenciana
    ## 11    6.4615021                  Extremadura
    ## 12   85.0740561                      Galicia
    ## 13    0.1558444        Madrid (Comunidad De)
    ## 14   58.7615448           Murcia (Region de)
    ## 15  165.4340754 Navarra (Comunidad Foral De)
    ## 16   55.0373460                   Rioja (La)
    ## 17   55.6453040  Basque Country (Pais Vasco)

``` r
mspe_plot(placebo)
```

![](Part-Forty_files/figure-GFM/unnamed-chunk-13-1.png)<!-- -->

The p-value of the formal test equals the rank of the treated unit among
the MSPE ratios. We see that the value for the Basque Country does not
stand out much; i.e., the evidence is very weak. A big contributing
factor here is that we have only 16 control units.

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-abadie2010synthetic" class="csl-entry">

Abadie, Alberto, Alexis Diamond, and Jens Hainmueller. 2010. “Synthetic
Control Methods for Comparative Case Studies: Estimating the Effect of
California’s Tobacco Control Program.” *Journal of the American
Statistical Association* 105 (490): 493–505.

</div>

<div id="ref-abadie2003economic" class="csl-entry">

Abadie, Alberto, and Javier Gardeazabal. 2003. “The Economic Costs of
Conflict: A Case Study of the Basque Country.” *American Economic
Review* 93 (1): 113–32.

</div>

<div id="ref-cunningham2026causal" class="csl-entry">

Cunningham, Scott. 2026. *Causal Inference: The Remix*. Yale University
Press.

</div>

<div id="ref-kaul2015synthetic" class="csl-entry">

Kaul, Ashok, Stefan Klößner, Gregor Pfeifer, and Manuel Schieler. 2015.
*Synthetic Control Methods: Never Use All Pre-Intervention Outcomes
Together with Covariates*.

</div>

</div>
