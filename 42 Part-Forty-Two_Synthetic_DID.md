# The First Casualty of Statistics: Part Forty Two
<big>**Synthetic Difference-in-Differences**</big>

<br/>
Jiří Fejlek

2026-12-23
<br/>

</big> Synthetic difference-in-differences combines two popular methods of
causal inference for panel data: difference-in-differences (DID) and the
synthetic control method (SCM). The idea is to make the parallel trend
assumption more plausible by matching pre-treatment trends, similar to
how the synthetic control method works (Arkhangelsky et al. 2021).</big>

## Table of Contents

- [California’s Proposition 99
  Dataset](#californias-proposition-99-dataset)
- [Synthetic
  Difference-in-Differences](#synthetic-difference-in-differences)
- [Comparing Three Estimators](#comparing-three-estimators)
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
library(synthdid)
```

## California’s Proposition 99 Dataset

We will consider the dataset from (Arkhangelsky et al. 2021) used to
demonstrate synthetic difference-in-differences. The goal is to estimate
the treatment effect of California’s Proposition 99, enacted in 1989,
which raised the cigarette tax by 25 cents per pack and funded an
anti-smoking campaign, on cigarette pack sales.

``` r
california_prop99 <- read.csv('C:/Users/elini/Desktop/first casualty/california_prop99.csv')
head(california_prop99)
```

    ##         State Year PacksPerCapita treated
    ## 1     Alabama 1970           89.8       0
    ## 2    Arkansas 1970          100.3       0
    ## 3    Colorado 1970          124.8       0
    ## 4 Connecticut 1970          120.0       0
    ## 5    Delaware 1970          155.0       0
    ## 6     Georgia 1970          109.9       0

``` r
ggplot(california_prop99, aes(x = Year, y = PacksPerCapita, group = State)) +
  geom_vline(xintercept = 1989, linetype = "dashed", color = 'black') +
  geom_line(
    data = ~ filter(.x, State != 'California'),
    color = "gray80",
    linewidth = 0.7
  ) +
  geom_line(
    data = ~ filter(.x, State == 'California'),
    color = "red",
    linewidth = 1.2
  ) +
  theme_minimal() +
  labs(title = 'Annual cigarette pack sales per capita across USA states 1970-2000', subtitle = 'California (red) and other states', x = 'Year', y = 'Annual cigarette pack sales per capita')
```

![](Part-Forty-Two_files/figure-GFM/unnamed-chunk-4-1.png)<!-- -->

## Synthetic Difference-in-Differences

We learned in Part Twenty Four that the DID estimator for the classical
design (binary absorbing treatment $`D_{g, t}`$ with no variation in
treatment timing) corresponds to a two-way fixed effects (TWFE)
regression model
``` math
Y_{g,t} = \mu + \alpha_g + \gamma_t + \beta D_{g,t} + \varepsilon_{g,t},
```
i.e., the classical DID estimator of the treatment effect $`\beta`$ is
given as the minimum
``` math
\text{arg}\min_{\mu, \alpha_g, \gamma_t, \beta} \sum_{g,t} \left(Y_{g,t} - \mu - \alpha_g - \gamma_t - \beta D_{g,t} \right)^2
```

The synthetic DID estimator uses a weighted TWFE regression
(Arkhangelsky et al. 2021)
``` math
\text{arg}\min_{\mu, \alpha_g, \gamma_t, \beta} \sum_{g,t} \left(Y_{g,t} - \mu - \alpha_g - \gamma_t - \beta D_{g,t} \right)^2 \hat\omega_g^\text{sdid}\hat\lambda_t^\text{sdid},
```
where $`\hat\omega_g^\text{sdid}`$ and $`\hat\lambda_t^\text{sdid}`$ are
the synthetic difference-in-differences weights.

The *unit weights* $`\hat\omega^\text{sdid}`$ corresponds to the
synthetic control method; they are computed as (Arkhangelsky et al.
2021)
``` math
\hat\omega^\text{sdid} =  \text{arg}\min_{\omega \in \Omega} \sum_{t = 1}^{T_\text{pre}} \left(\omega_0 + \sum_{g \in G_\text{control}}  \omega_g Y_{g,t} - \frac{1}{|G_\text{treated}|} \sum_{g \in G_\text{treated} }Y_{g,t}\right)^2 + T_\text{pre}\zeta^2 \Vert\omega \Vert^2
```
where
``` math
\Omega = \left\{\omega \mid \omega\geq 0 \wedge \sum_{g \in G_\text{control}} \omega_g = 1 \wedge \omega_g = |G_\text{treated}|^{-1} \text{ for all } g \in G_\text{treated}\right\}.
```
Consequently, the unit weights $`\hat\omega^\text{sdid}`$ are designed
so that the average outcome for the treated units is approximately
parallel to the weighted average for control units.

Synthetic difference-in-differences also introduces the *time weights*
$`\hat\lambda^\text{sdid}`$ (Arkhangelsky et al. 2021)
``` math
\hat\lambda^\text{sdid} =  \text{arg}\min_{\lambda \in \Lambda} \sum_{g \in G_\text{control}} \left(\lambda_0 + \sum_{t = 1}^{T_\text{pre}} \lambda_t Y_{g,t} - \frac{1}{T_\text{post}} \sum_{t = 1}^{T_\text{post}} Y_{g,t}\right)^2,
```

``` math
\Lambda =  \left\{\lambda \mid \lambda\geq 0 \wedge \sum_{t=1}^{T_\text{pre}} \lambda_t = 1 \wedge \lambda_t = T_\text{post}^{-1} \text{ for all } t > T_\text{pre}\right\}
```
These weights are designed so that the average post-treatment outcome
for each of the control units differs by a constant from the weighted
average of the pre-treatment outcomes for the same control units. This
helps reduce the estimator’s bias by eliminating the influence of
pre-treatment periods that differ markedly from the post-treatment
periods.

Overall, synthetic difference-in-differences alleviates the main problem
with the classical DID: raw data rarely exhibit parallel time trends for
treated and control units. Using DID together with unit and time
weighting makes the parallel trends more plausible (Arkhangelsky et al.
2021).

## Comparing Three Estimators

Let us estimate the effect of California’s Proposition 99 using the DID,
SMC, and synthetic difference-in-differences estimators. Synthetic
difference-in-differences is implemented in R in the package *synthdid*.

We start with a classical DID design, which is implemented in *synthdid*
as follows.

``` r
california_prop99_panel <-  panel.matrices(california_prop99)
did_est <- did_estimate(california_prop99_panel$Y,california_prop99_panel$N0, california_prop99_panel$T0)
did_est[1][1]
```

    ## [1] -27.34911

``` r
synthdid_plot(did_est)
```

![](Part-Forty-Two_files/figure-GFM/unnamed-chunk-6-1.png)<!-- -->

We see that the treatment effect is clearly negative; the DID estimate
of ATT is -27.35. However, we see from the plot that California’s
trajectory is quite divergent from its counterfactual under TWFE, even
before the adoption of the treatment. We should note that the shape of
this counterfactual (up to a constant) is given by the time fixed
effects.

``` r
library(fixest)
twfe <- feols(PacksPerCapita ~ treated |  Year + State, cluster ~  State, data = california_prop99)

plot_data <- data.frame(Year = unique(california_prop99$Year), California = california_prop99$PacksPerCapita[california_prop99$State =='California'], time_fixeff = fixef(twfe)$Year)


ggplot(plot_data, aes(x = Year)) +
  geom_line(aes(y = California, color = "California")) +
  geom_line(aes(y = time_fixeff, color = "Time Fixed Effects")) +
  scale_color_manual(
    name = "",
    values = c(
      "California" = "red",
      "Time Fixed Effects" = "blue"
    )
  ) + ylab('Annual cigarette pack sales per capita') + theme_minimal()
```

![](Part-Forty-Two_files/figure-GFM/unnamed-chunk-7-1.png)<!-- -->

We see that the pre-treatment trajectory of California is clearly not
parallel with the estimated time fixed effects, i.e., the parallel trend
assumption is clearly violated. Consequently, the DID estimator probably
overestimates the treatment effect.

Next, let us estimate ATT using the synthetic control method.

``` r
sc_est <- sc_estimate(california_prop99_panel$Y,california_prop99_panel$N0, california_prop99_panel$T0)
sc_est[1][1]
```

    ## [1] -19.61966

``` r
synthdid_plot(sc_est)
```

![](Part-Forty-Two_files/figure-GFM/unnamed-chunk-9-1.png)<!-- -->

We observe that the counterfactual from the synthetic control method
closely follows the pre-treatment trend. Hence, we obtained a more
reasonable estimate of the treatment effect of -19.62.

Let’s use the synthetic difference-in-differences method, which combines
the synthetic control method and DID.

``` r
sdid_est <- synthdid_estimate(california_prop99_panel$Y,california_prop99_panel$N0, california_prop99_panel$T0)
sdid_est[1][1]
```

    ## [1] -15.60383

``` r
synthdid_plot(sdid_est)
```

![](Part-Forty-Two_files/figure-GFM/unnamed-chunk-11-1.png)<!-- -->

We clearly see that after reweighting, the parallel trend assumption
appears to hold. We also note that the treatment effect of -15.6 is the
most conservative among the three methods. We can obtain the confidence
interval for our estimate using the placebo method (Arkhangelsky et al.
2021) as follows.

``` r
se <- sqrt(vcov(sdid_est, method='placebo'))
c(sdid_est[1][1] - 1.96*se, sdid_est[1][1] + 1.96*se)
```

    ## [1] -34.787651   3.579995

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-arkhangelsky2021synthetic" class="csl-entry">

Arkhangelsky, Dmitry, Susan Athey, David A Hirshberg, Guido W Imbens,
and Stefan Wager. 2021. “Synthetic Difference-in-Differences.” *American
Economic Review* 111 (12): 4088–118.

</div>

</div>
