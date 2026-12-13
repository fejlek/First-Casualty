# The First Casualty of Statistics: Part Thirty Nine
<big>**Causal Survival Analysis VI: Time-Varying Treatments**</big>

<br/>
Jiří Fejlek

2026-12-13
<br/>

<br/> We will finish our discussion of causal survival analysis by covering
survival analysis with time-varying treatment interventions. Similar to
causal inference for standard longitudinal data, time-varying treatments
introduce the issue of *treatment-confounder feedback*, in which
confounders affect treatment assignments, and treatment affects
confounders, creating a causal loop. We learned in Parts Thirty One to
Thirty Three that the standard approach of dealing with
treatment-confounder feedback for longitudinal data is to model the loop
in discrete-time using the lagged variables and estimate the treatment
using an appropriate *g-method*. We will see that the addition of
censoring/competing events into the mix does not alter this approach
much. <br/>

## Table of Contents

- [Survival Analysis without Censoring or Competing
  Events](#survival-analysis-without-censoring-or-competing-events)
- [Survival Analysis with Informative
  Censoring](#survival-analysis-with-informative-censoring)
- [Survival Analysis with Competing
  Events](#survival-analysis-with-competing-events)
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
library(mgcv)
library(marginaleffects)
```

## Survival Analysis without Censoring or Competing Events

Let us first assume survival data with time-varying treatment
interventions (with observed confounding) without censoring or competing
events. We first simulate some uncensored survival data with a
treatment-confounder feedback and turn them into a long format.

``` r
options(width=2000)

set.seed(123)
n_sample <- 10000

# T = 0
X_1_0 <- (runif(n_sample, 0,1) > 0.75) + 0
X_2_0 <- rnorm(n_sample, 0, 1.5)
X_3_0 <- abs(rnorm(n_sample, 0, 2.5))
D_0 <- (plogis(2*X_1_0 + 0.5*X_2_0 - 0.25*X_3_0 - 1) > runif(n_sample, 0,1)) + 0
Y_0 <- (plogis(-25 + 10*X_1_0 - 5*X_2_0 + 3*X_3_0 + 10*D_0) > runif(n_sample, 0,1)) + 0

# T = 1
X_1_1 <- X_1_0
X_2_1 <- X_2_0 + 2*D_0 + rnorm(n_sample, 0, 2)
X_3_1 <- pmax(X_3_0 + 0.5*D_0 + rnorm(n_sample, 0, 0.5),0)
D_1 <- (plogis(2*X_1_1 + X_2_1 - 0.5*X_3_1 + 0.25*X_1_0 + 0.1*X_2_0 - 0.2*X_3_0 + 0.25*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- (plogis(-25 + 10*X_1_1 - 5*X_2_1 + 3*X_3_1 + 10*D_1 + 5*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- ifelse(Y_0 == 1, Y_0, Y_1)

# T = 2
X_1_2 <- X_1_1
X_2_2 <- X_2_1 + 2*D_1 + rnorm(n_sample, 0, 2)
X_3_2 <- pmax(X_3_1 + 0.5*D_1 + rnorm(n_sample, 0, 0.5),0)
D_2 <- (plogis(2*X_1_2 + 0.5*X_2_2 - 0.25*X_3_2 + 0.25*X_1_1 + 0.1*X_2_1 - 0.2*X_3_1 + 0.25*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <-  (plogis(-25 + 10*X_1_2 - 5*X_2_2 + 3*X_3_2 + 10*D_2 + 5*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <- ifelse(Y_1 == 1, Y_1, Y_2)

# T = 3
X_1_3 <- X_1_2
X_2_3 <- X_2_2 + 2*D_2 + rnorm(n_sample, 0, 2)
X_3_3 <- pmax(X_3_2 + 0.5*D_2 + rnorm(n_sample, 0, 0.5),0)
D_3 <- (plogis(2.5*X_1_3 + 0.5*X_2_3 - 0.25*X_3_3 + 0.25*X_1_2 + 0.1*X_2_2 - 0.2*X_3_2 + 0.25*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <-  (plogis(-25 + 10*X_1_3 - 5*X_2_3 + 3*X_3_3 + 10*D_3 + 5*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <- ifelse(Y_2 == 1, Y_2, Y_3)

sim_data_wide <- data.frame(id = seq(1,n_sample),
                               X_1_0 = X_1_0, X_2_0 = X_2_0, X_3_0 = X_3_0, Y_0 = Y_0, D_0 = D_0,
                               X_1_1 = X_1_1, X_2_1 = X_2_1, X_3_1 = X_3_1, Y_1 = Y_1, D_1 = D_1,
                               X_1_2 = X_1_2, X_2_2 = X_2_2, X_3_2 = X_3_2, Y_2 = Y_2, D_2 = D_2,
                               X_1_3 = X_1_3, X_2_3 = X_2_3, X_3_3 = X_3_3, Y_3 = Y_3, D_3 = D_3)

head(sim_data_wide)
```

    ##   id X_1_0      X_2_0    X_3_0 Y_0 D_0 X_1_1      X_2_1    X_3_1 Y_1 D_1 X_1_2      X_2_2    X_3_2 Y_2 D_2 X_1_3     X_2_3    X_3_3 Y_3 D_3
    ## 1  1     0 -0.7412608 3.384622   0   0     0 -2.5173665 3.870703   0   0     0 -1.5875937 3.915898   0   0     0 -2.989162 3.461142   1   1
    ## 2  2     1  1.6913902 1.448443   0   1     1  4.4119190 1.836704   0   1     1  5.7030760 2.555546   0   1     1  8.430496 3.876791   0   1
    ## 3  3     0 -1.7204243 2.152610   0   0     0 -0.8762445 2.226209   0   0     0 -2.6833814 2.335461   0   0     0 -2.354341 2.611112   0   0
    ## 4  4     1  2.2215279 2.431696   0   1     1  2.7350660 2.818794   0   1     1  8.1578096 3.310663   0   1     1 10.086056 3.606430   0   1
    ## 5  5     1  1.3742868 1.547864   0   1     1  3.7347294 2.339528   0   1     1  8.7745894 2.380739   0   1     1  8.156495 2.442862   0   1
    ## 6  6     0  0.5026965 3.463614   0   0     0  2.4342099 3.948783   0   0     0  0.4822222 4.213880   0   1     0  3.416643 4.645120   0   1

``` r
sim_data_long <- sim_data_wide  %>%
  pivot_longer(
    cols = -id, 
    names_to = c(".value", "time"), 
    names_pattern = "(.*)_([0-3])$" 
  )

sim_data_long$time <- as.numeric(sim_data_long$time)

sim_data_long <- sim_data_long %>%
  group_by(id) %>%
  filter(cumsum(lag(Y == 1, default = FALSE)) == 0) %>%
  ungroup()

head(sim_data_long, 12)
```

    ## # A tibble: 12 × 7
    ##       id  time   X_1    X_2   X_3     Y     D
    ##    <int> <dbl> <dbl>  <dbl> <dbl> <dbl> <dbl>
    ##  1     1     0     0 -0.741  3.38     0     0
    ##  2     1     1     0 -2.52   3.87     0     0
    ##  3     1     2     0 -1.59   3.92     0     0
    ##  4     1     3     0 -2.99   3.46     1     1
    ##  5     2     0     1  1.69   1.45     0     1
    ##  6     2     1     1  4.41   1.84     0     1
    ##  7     2     2     1  5.70   2.56     0     1
    ##  8     2     3     1  8.43   3.88     0     1
    ##  9     3     0     0 -1.72   2.15     0     0
    ## 10     3     1     0 -0.876  2.23     0     0
    ## 11     3     2     0 -2.68   2.34     0     0
    ## 12     3     3     0 -2.35   2.61     0     0

The observed overall probability of experiencing the event at periods
$`k \leq 3`$ is

``` r
mean(Y_3)
```

    ## [1] 0.3165

We will perform g-computation with the *gfoRmula* package (Lin et al.
2019) to estimate the treatment effect. To perform g-computation, we
need to select the outcome model and the models for treatment assignment
and covariates. Then, the package fits these models and uses them to
simulate potential outcomes to estimate the treatment effect.

``` r
library('gfoRmula')
library('data.table')

sim_data_table <- data.table(sim_data_long)
sim_data_table <- setorder(sim_data_table, id, time)

id <- 'id'
time_points <- 4
time_name <- 'time'
basecovs <- c('X_1')
covnames <- c('X_2', 'X_3', 'D')
covtypes <- c('normal', 'normal', 'binary')
outcome_name <- 'Y'
histories <- c(lagged)
histvars <- list(c('X_2', 'X_3', 'D'))
covparams <- list(
  covlink = c('identity', 'identity', 'logit'),
  covmodels = c(X_2 ~ X_1 + lag1_X_2 + lag1_X_3 + lag1_D,
                X_3 ~ X_1 + lag1_X_2 + lag1_X_3 + lag1_D,
                D ~ X_1 + X_2 + X_3 + lag1_X_2 + lag1_X_3 + lag1_D)
  )
ymodel <- Y ~ D + X_1 + X_2 + X_3 + lag1_X_2 + lag1_X_3 + lag1_D


gform_est <- gformula_survival(
  obs_data = sim_data_table, id = 'id',
  time_points = time_points,
  time_name = time_name, 
  basecovs = basecovs,
  covnames = covnames,
  outcome_name = outcome_name,
  covtypes = covtypes,
  covparams = covparams, 
  ymodel = ymodel,
  histories = histories,
  histvars = histvars,
  seed = 123,
  nsamples = 10,
  intvars = list(c('D'), c('D')),
  interventions = list(
    list(c(static, rep(1, 4))),
    list(c(static, rep(0, 4)))),
  int_descr = c('Always Treat', 'Never Treat')
  )

gform_est
```

    ## PREDICTED RISK UNDER MULTIPLE INTERVENTIONS
    ## 
    ## Intervention      Description
    ## 0         Natural course
    ## 1         Always Treat
    ## 2         Never Treat
    ## 
    ## Sample size = 10000, Monte Carlo sample size = 10000
    ## Number of bootstrap samples = 10
    ## Reference intervention = natural course (0)
    ##  
    ## 
    ##      k Interv. NP Risk g-form risk     Risk SE Risk lower 95% CI Risk upper 95% CI Risk ratio       RR SE RR lower 95% CI RR upper 95% CI Risk difference       RD SE RD lower 95% CI RD upper 95% CI % Intervened On Aver % Intervened On
    ##  <num>   <num>   <num>       <num>       <num>             <num>             <num>      <num>       <num>           <num>           <num>           <num>       <num>           <num>           <num>           <num>                <num>
    ##      3       0  0.3165   0.3107271 0.004008328         0.3079242         0.3200503  1.0000000 0.000000000       1.0000000       1.0000000      0.00000000 0.000000000      0.00000000      0.00000000            0.00               0.0000
    ##      3       1      NA   0.3811216 0.005226427         0.3737302         0.3891898  1.2265478 0.005750717       1.2108276       1.2261047      0.07039454 0.002020066      0.06559632      0.07144351           89.85              60.0275
    ##      3       2      NA   0.2816501 0.004078323         0.2807550         0.2927766  0.9064227 0.005585747       0.9015319       0.9163819     -0.02907701 0.001780608     -0.03074539     -0.02600522           72.77              39.9725

Let us check the results. *NP Risk* corresponds to the observed
(non-parametric) estimate of the probability of experiencing the event.
We see that it equals the value we computed earlier. Values *g-form
risk* correspond to the estimates based on the simulations using the
estimated parametric model. We see from the results that the
always-treat strategy increases the probability of experiencing the
event by 0.1 compared to the never-treat strategy.

We can also check the model parameters.

``` r
gform_est$coeffs
```

    ## $X_2
    ## (Intercept)         X_1    lag1_X_2    lag1_X_3      lag1_D 
    ## -0.03315766  0.03887925  0.99761243  0.00766094  2.02205448 
    ## 
    ## $X_3
    ##   (Intercept)           X_1      lag1_X_2      lag1_X_3        lag1_D 
    ##  0.0543544614 -0.0038379425 -0.0008124762  0.9872857111  0.4800362894 
    ## 
    ## $D
    ## (Intercept)         X_1         X_2         X_3    lag1_X_2    lag1_X_3      lag1_D 
    ##  0.06131927  2.02907609  0.64751191 -0.30846915  0.05508712 -0.22718709  0.10725663 
    ## 
    ## $Y
    ##  (Intercept)            D          X_1          X_2          X_3     lag1_X_2     lag1_X_3       lag1_D 
    ## -25.34854089  10.06426578  10.11498865  -5.03083712   3.05452267  -0.06102803  -0.02429503   4.95474960

We see that the values correspond to the true generating processes. Let
us simulate the data again under the always-treat and never-treat
strategy and compare the values with our results.

``` r
# never-treat
set.seed(123)
n_sample <- 10000

D_0 <- rep(0,n_sample)
D_1 <- rep(0,n_sample)
D_2 <- rep(0,n_sample)
D_3 <- rep(0,n_sample)

# T = 0
X_1_0 <- (runif(n_sample, 0,1) > 0.75) + 0
X_2_0 <- rnorm(n_sample, 0, 1.5)
X_3_0 <- abs(rnorm(n_sample, 0, 2.5))
Y_0 <- (plogis(-25 + 10*X_1_0 - 5*X_2_0 + 3*X_3_0 + 10*D_0) > runif(n_sample, 0,1)) + 0

# T = 1
X_1_1 <- X_1_0
X_2_1 <- X_2_0 + 2*D_0 + rnorm(n_sample, 0, 2)
X_3_1 <- pmax(X_3_0 + 0.5*D_0 + rnorm(n_sample, 0, 0.5),0)
Y_1 <- (plogis(-25 + 10*X_1_1 - 5*X_2_1 + 3*X_3_1 + 10*D_1 + 5*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- ifelse(Y_0 == 1, Y_0, Y_1)

# T = 2
X_1_2 <- X_1_1
X_2_2 <- X_2_1 + 2*D_1 + rnorm(n_sample, 0, 2)
X_3_2 <- pmax(X_3_1 + 0.5*D_1 + rnorm(n_sample, 0, 0.5),0)
Y_2 <-  (plogis(-25 + 10*X_1_2 - 5*X_2_2 + 3*X_3_2 + 10*D_2 + 5*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <- ifelse(Y_1 == 1, Y_1, Y_2)

# T = 3
X_1_3 <- X_1_2
X_2_3 <- X_2_2 + 2*D_2 + rnorm(n_sample, 0, 2)
X_3_3 <- pmax(X_3_2 + 0.5*D_2 + rnorm(n_sample, 0, 0.5),0)
Y_3 <-  (plogis(-25 + 10*X_1_3 - 5*X_2_3 + 3*X_3_3 + 10*D_3 + 5*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <- ifelse(Y_2 == 1, Y_2, Y_3)

mean(Y_3)
```

    ## [1] 0.2864

``` r
# always-treat
set.seed(123)
n_sample <- 10000

D_0 <- rep(1,n_sample)
D_1 <- rep(1,n_sample)
D_2 <- rep(1,n_sample)
D_3 <- rep(1,n_sample)

# T = 0
X_1_0 <- (runif(n_sample, 0,1) > 0.75) + 0
X_2_0 <- rnorm(n_sample, 0, 1.5)
X_3_0 <- abs(rnorm(n_sample, 0, 2.5))
Y_0 <- (plogis(-25 + 10*X_1_0 - 5*X_2_0 + 3*X_3_0 + 10*D_0) > runif(n_sample, 0,1)) + 0

# T = 1
X_1_1 <- X_1_0
X_2_1 <- X_2_0 + 2*D_0 + rnorm(n_sample, 0, 2)
X_3_1 <- pmax(X_3_0 + 0.5*D_0 + rnorm(n_sample, 0, 0.5),0)
Y_1 <- (plogis(-25 + 10*X_1_1 - 5*X_2_1 + 3*X_3_1 + 10*D_1 + 5*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- ifelse(Y_0 == 1, Y_0, Y_1)

# T = 2
X_1_2 <- X_1_1
X_2_2 <- X_2_1 + 2*D_1 + rnorm(n_sample, 0, 2)
X_3_2 <- pmax(X_3_1 + 0.5*D_1 + rnorm(n_sample, 0, 0.5),0)
Y_2 <-  (plogis(-25 + 10*X_1_2 - 5*X_2_2 + 3*X_3_2 + 10*D_2 + 5*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <- ifelse(Y_1 == 1, Y_1, Y_2)

# T = 3
X_1_3 <- X_1_2
X_2_3 <- X_2_2 + 2*D_2 + rnorm(n_sample, 0, 2)
X_3_3 <- pmax(X_3_2 + 0.5*D_2 + rnorm(n_sample, 0, 0.5),0)
Y_3 <-  (plogis(-25 + 10*X_1_3 - 5*X_2_3 + 3*X_3_3 + 10*D_3 + 5*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <- ifelse(Y_2 == 1, Y_2, Y_3)

mean(Y_3)
```

    ## [1] 0.3782

We see that the values correspond to our estimates.

## Survival Analysis with Informative Censoring

Let’s generate the dataset again, but now with informative censoring.

``` r
options(width=2000)

set.seed(123)
n_sample <- 10000

# T = 0
X_1_0 <- (runif(n_sample, 0,1) > 0.75) + 0
X_2_0 <- rnorm(n_sample, 0, 1.5)
X_3_0 <- abs(rnorm(n_sample, 0, 2.5))
D_0 <- (plogis(2*X_1_0 + 0.5*X_2_0 - 0.25*X_3_0 - 1) > runif(n_sample, 0,1)) + 0
Y_0 <- (plogis(-25 + 10*X_1_0 - 5*X_2_0 + 3*X_3_0 + 10*D_0) > runif(n_sample, 0,1)) + 0
C_0 <- (plogis(2.5*X_1_0 - X_2_0 - 5) > runif(n_sample, 0,1)) + 0

# T = 1
X_1_1 <- X_1_0
X_2_1 <- X_2_0 + 2*D_0 + rnorm(n_sample, 0, 2)
X_3_1 <- pmax(X_3_0 + 0.5*D_0 + rnorm(n_sample, 0, 0.5),0)
D_1 <- (plogis(2*X_1_1 + X_2_1 - 0.5*X_3_1 + 0.25*X_1_0 + 0.1*X_2_0 - 0.2*X_3_0 + 0.25*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- (plogis(-25 + 10*X_1_1 - 5*X_2_1 + 3*X_3_1 + 10*D_1 + 5*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- ifelse(Y_0 == 1, Y_0, Y_1)
C_1 <- (plogis(2.5*X_1_1 - X_2_1 - 5) > runif(n_sample, 0,1)) + 0
C_1 <- ifelse(C_0 == 1, C_0, C_1)

# T = 2
X_1_2 <- X_1_1
X_2_2 <- X_2_1 + 2*D_1 + rnorm(n_sample, 0, 2)
X_3_2 <- pmax(X_3_1 + 0.5*D_1 + rnorm(n_sample, 0, 0.5),0)
D_2 <- (plogis(2*X_1_2 + 0.5*X_2_2 - 0.25*X_3_2 + 0.25*X_1_1 + 0.1*X_2_1 - 0.2*X_3_1 + 0.25*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <-  (plogis(-25 + 10*X_1_2 - 5*X_2_2 + 3*X_3_2 + 10*D_2 + 5*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <- ifelse(Y_1 == 1, Y_1, Y_2)
C_2 <- (plogis(2.5*X_1_2 - X_2_2 - 5) > runif(n_sample, 0,1)) + 0
C_2 <- ifelse(C_1 == 1, C_1, C_2)

# T = 3
X_1_3 <- X_1_2
X_2_3 <- X_2_2 + 2*D_2 + rnorm(n_sample, 0, 2)
X_3_3 <- pmax(X_3_2 + 0.5*D_2 + rnorm(n_sample, 0, 0.5),0)
D_3 <- (plogis(2.5*X_1_3 + 0.5*X_2_3 - 0.25*X_3_3 + 0.25*X_1_2 + 0.1*X_2_2 - 0.2*X_3_2 + 0.25*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <-  (plogis(-25 + 10*X_1_3 - 5*X_2_3 + 3*X_3_3 + 10*D_3 + 5*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <- ifelse(Y_2 == 1, Y_2, Y_3)
C_3 <- (plogis(2.5*X_1_3 - X_2_3 - 5) > runif(n_sample, 0,1)) + 0
C_3 <- ifelse(C_2 == 1, C_2, C_3)

sim_data_wide <- data.frame(id = seq(1,n_sample),
                               X_1_0 = X_1_0, X_2_0 = X_2_0, X_3_0 = X_3_0, Y_0 = Y_0, C_0 = C_0, D_0 = D_0,
                               X_1_1 = X_1_1, X_2_1 = X_2_1, X_3_1 = X_3_1, Y_1 = Y_1, C_1 = C_1, D_1 = D_1,
                               X_1_2 = X_1_2, X_2_2 = X_2_2, X_3_2 = X_3_2, Y_2 = Y_2, C_2 = C_2, D_2 = D_2,
                               X_1_3 = X_1_3, X_2_3 = X_2_3, X_3_3 = X_3_3, Y_3 = Y_3, C_3 = C_3, D_3 = D_3)

sim_data_long <- sim_data_wide  %>%
  pivot_longer(
    cols = -id, 
    names_to = c(".value", "time"), 
    names_pattern = "(.*)_([0-3])$" 
  )

sim_data_long$time <- as.numeric(sim_data_long$time)

sim_data_long <- sim_data_long %>%
  group_by(id) %>%
  filter(cumsum(lag(pmax(Y, C) == 1, default = FALSE)) == 0) %>%
  ungroup()

sim_data_long$Y[sim_data_long$C == 1] <- NA
head(sim_data_long, 12)
```

    ## # A tibble: 12 × 8
    ##       id  time   X_1    X_2   X_3     Y     C     D
    ##    <int> <dbl> <dbl>  <dbl> <dbl> <dbl> <dbl> <dbl>
    ##  1     1     0     0 -0.741  3.38     0     0     0
    ##  2     1     1     0  0.224  3.51     0     0     0
    ##  3     1     2     0  0.405  4.24     0     0     0
    ##  4     1     3     0 -2.89   3.57     0     0     0
    ##  5     2     0     1  1.69   1.45     0     0     1
    ##  6     2     1     1  5.13   2.41     0     0     1
    ##  7     2     2     1  8.01   3.27     0     0     1
    ##  8     2     3     1 10.5    3.25     0     0     1
    ##  9     3     0     0 -1.72   2.15     0     0     0
    ## 10     3     1     0 -2.74   1.79     0     0     0
    ## 11     3     2     0 -2.30   2.97     0     0     0
    ## 12     3     3     0 -1.80   2.53     0     0     0

Due to informative censoring, the survival probabilities for censored
and uncensored observations differ markedly.

``` r
mean(Y_3)
```

    ## [1] 0.313

``` r
mean(Y_3[C_3 == 0])
```

    ## [1] 0.1943928

``` r
mean(Y_3[C_3 == 1])
```

    ## [1] 0.8060856

We add censoring into *gformula_survival* using *censor_name* and
*censor_model*.

``` r
sim_data_table <- data.table(sim_data_long)
sim_data_table <- setorder(sim_data_table, id, time)

id <- 'id'
time_points <- 4
time_name <- 'time'
basecovs <- c('X_1')
covnames <- c('X_2', 'X_3', 'D')
covtypes <- c('normal', 'normal', 'binary')
outcome_name <- 'Y'
histories <- c(lagged)
histvars <- list(c('X_2', 'X_3', 'D'))
covparams <- list(
  covlink = c('identity', 'identity', 'logit'),
  covmodels = c(X_2 ~ X_1 + lag1_X_2 + lag1_X_3 + lag1_D,
                X_3 ~ X_1 + lag1_X_2 + lag1_X_3 + lag1_D,
                D ~ X_1 + X_2 + X_3 + lag1_X_2 + lag1_X_3 + lag1_D)
  )
ymodel <- Y ~ D + X_1 + X_2 + X_3 + lag1_X_2 + lag1_X_3 + lag1_D


gform_est <- gformula_survival(
  obs_data = sim_data_table, id = 'id',
  time_points = time_points,
  time_name = time_name, 
  basecovs = basecovs,
  covnames = covnames,
  outcome_name = outcome_name,
  covtypes = covtypes,
  covparams = covparams, 
  ymodel = ymodel,
  histories = histories,
  histvars = histvars,
  seed = 123,
  nsamples = 10,
  censor_name = 'C',
  censor_model = C ~ X_1 + X_2 + X_3 + D,
  intvars = list(c('D'), c('D')),
  interventions = list(
    list(c(static, rep(1, 4))),
    list(c(static, rep(0, 4)))),
  int_descr = c('Always Treat', 'Never Treat')
  )

gform_est
```

    ## PREDICTED RISK UNDER MULTIPLE INTERVENTIONS
    ## 
    ## Intervention      Description
    ## 0         Natural course
    ## 1         Always Treat
    ## 2         Never Treat
    ## 
    ## Sample size = 10000, Monte Carlo sample size = 10000
    ## Number of bootstrap samples = 10
    ## Reference intervention = natural course (0)
    ##  
    ## 
    ##      k Interv. IP weighted risk g-form risk     Risk SE Risk lower 95% CI Risk upper 95% CI Risk ratio       RR SE RR lower 95% CI RR upper 95% CI Risk difference       RD SE RD lower 95% CI RD upper 95% CI % Intervened On Aver % Intervened On
    ##  <num>   <num>            <num>       <num>       <num>             <num>             <num>      <num>       <num>           <num>           <num>           <num>       <num>           <num>           <num>           <num>                <num>
    ##      3       0        0.3098068   0.3039652 0.003552347         0.3027477         0.3123662  1.0000000 0.000000000       1.0000000        1.000000      0.00000000 0.000000000      0.00000000      0.00000000            0.00                 0.00
    ##      3       1               NA   0.3773937 0.003770118         0.3726933         0.3834112  1.2415686 0.007646817       1.2214065        1.244356      0.07342845 0.002060142      0.06894472      0.07431480           89.84                59.93
    ##      3       2               NA   0.2742774 0.004089416         0.2730420         0.2852279  0.9023316 0.005797052       0.8983736        0.914196     -0.02968781 0.001724070     -0.03128778     -0.02673433           73.01                40.07

We see that we again recovered the true treatment effect on survival
probabilities. The model coefficients are as follows.

``` r
gform_est$coeffs
```

    ## $X_2
    ##   (Intercept)           X_1      lag1_X_2      lag1_X_3        lag1_D 
    ##  0.0258872941 -0.0004378629  0.9838906920 -0.0125803980  2.0670020563 
    ## 
    ## $X_3
    ##  (Intercept)          X_1     lag1_X_2     lag1_X_3       lag1_D 
    ##  0.043879124  0.007097790 -0.001712446  0.989665371  0.478507100 
    ## 
    ## $D
    ## (Intercept)         X_1         X_2         X_3    lag1_X_2    lag1_X_3      lag1_D 
    ##  0.04030726  2.05381313  0.64411613 -0.28458133  0.05559967 -0.24228963  0.22241486 
    ## 
    ## $Y
    ##  (Intercept)            D          X_1          X_2          X_3     lag1_X_2     lag1_X_3       lag1_D 
    ## -25.39576753  10.30977909  10.09373102  -5.04599109   3.01746940   0.01827992  -0.02394154   4.88912019 
    ## 
    ## $<NA>
    ##  (Intercept)          X_1          X_2          X_3            D 
    ## -4.997610590  2.523488545 -0.981227401  0.014969240  0.008404625

Notice that the covariate coefficients for the censoring model are very
close to the true censoring model.

## Survival Analysis with Competing Events

Let us also add a competing event *Y_c*.

``` r
options(width=2000)

set.seed(123)
n_sample <- 10000

# T = 0
X_1_0 <- (runif(n_sample, 0,1) > 0.75) + 0
X_2_0 <- rnorm(n_sample, 0, 1.5)
X_3_0 <- abs(rnorm(n_sample, 0, 2.5))
D_0 <- (plogis(2*X_1_0 + 0.5*X_2_0 - 0.25*X_3_0 - 1) > runif(n_sample, 0,1)) + 0
Y_0 <- (plogis(-25 + 10*X_1_0 - 5*X_2_0 + 3*X_3_0 + 10*D_0) > runif(n_sample, 0,1)) + 0
Yc_0 <- (plogis(- 2.5*X_1_0 - 2.5*X_3_0 + 2.5*D_0) > runif(n_sample, 0,1)) + 0
C_0 <- (plogis(2.5*X_1_0 - X_2_0 - 5) > runif(n_sample, 0,1)) + 0

# T = 1
X_1_1 <- X_1_0
X_2_1 <- X_2_0 + 2*D_0 + rnorm(n_sample, 0, 2)
X_3_1 <- pmax(X_3_0 + 0.5*D_0 + rnorm(n_sample, 0, 0.5),0)
D_1 <- (plogis(2*X_1_1 + X_2_1 - 0.5*X_3_1 + 0.25*X_1_0 + 0.1*X_2_0 - 0.2*X_3_0 + 0.25*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- (plogis(-25 + 10*X_1_1 - 5*X_2_1 + 3*X_3_1 + 10*D_1 + 5*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- ifelse(Y_0 == 1, Y_0, Y_1)
C_1 <- (plogis(2.5*X_1_1 - X_2_1 - 5) > runif(n_sample, 0,1)) + 0
C_1 <- ifelse(C_0 == 1, C_0, C_1)
Yc_1 <- (plogis(- 2.5*X_1_1 - 2.5*X_3_1 + 2.5*D_1) > runif(n_sample, 0,1)) + 0
Yc_1 <- ifelse(Yc_0 == 1, Yc_0, Yc_1)

# T = 2
X_1_2 <- X_1_1
X_2_2 <- X_2_1 + 2*D_1 + rnorm(n_sample, 0, 2)
X_3_2 <- pmax(X_3_1 + 0.5*D_1 + rnorm(n_sample, 0, 0.5),0)
D_2 <- (plogis(2*X_1_2 + 0.5*X_2_2 - 0.25*X_3_2 + 0.25*X_1_1 + 0.1*X_2_1 - 0.2*X_3_1 + 0.25*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <-  (plogis(-25 + 10*X_1_2 - 5*X_2_2 + 3*X_3_2 + 10*D_2 + 5*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <- ifelse(Y_1 == 1, Y_1, Y_2)
C_2 <- (plogis(2.5*X_1_2 - X_2_2 - 5) > runif(n_sample, 0,1)) + 0
C_2 <- ifelse(C_1 == 1, C_1, C_2)
Yc_2 <- (plogis(- 2.5*X_1_2 - 2.5*X_3_2 + 2.5*D_2) > runif(n_sample, 0,1)) + 0
Yc_2 <- ifelse(Yc_1 == 1, Yc_1, Yc_2)

# T = 3
X_1_3 <- X_1_2
X_2_3 <- X_2_2 + 2*D_2 + rnorm(n_sample, 0, 2)
X_3_3 <- pmax(X_3_2 + 0.5*D_2 + rnorm(n_sample, 0, 0.5),0)
D_3 <- (plogis(2.5*X_1_3 + 0.5*X_2_3 - 0.25*X_3_3 + 0.25*X_1_2 + 0.1*X_2_2 - 0.2*X_3_2 + 0.25*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <-  (plogis(-25 + 10*X_1_3 - 5*X_2_3 + 3*X_3_3 + 10*D_3 + 5*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <- ifelse(Y_2 == 1, Y_2, Y_3)
C_3 <- (plogis(2.5*X_1_3 - X_2_3 - 5) > runif(n_sample, 0,1)) + 0
C_3 <- ifelse(C_2 == 1, C_2, C_3)
Yc_3 <- (plogis(- 2.5*X_1_3 - 2.5*X_3_3 + 2.5*D_3) > runif(n_sample, 0,1)) + 0
Yc_3 <- ifelse(Yc_2 == 1, Yc_2, Yc_3)


sim_data_wide <- data.frame(
  id = seq(1,n_sample),
  X_1_0 = X_1_0, X_2_0 = X_2_0, X_3_0 = X_3_0, Y_0 = Y_0, Yc_0 = Yc_0, C_0 = C_0, D_0 = D_0,
  X_1_1 = X_1_1, X_2_1 = X_2_1, X_3_1 = X_3_1, Y_1 = Y_1, Yc_1 = Yc_1, C_1 = C_1, D_1 = D_1,
  X_1_2 = X_1_2, X_2_2 = X_2_2, X_3_2 = X_3_2, Y_2 = Y_2, Yc_2 = Yc_2, C_2 = C_2, D_2 = D_2,
  X_1_3 = X_1_3, X_2_3 = X_2_3, X_3_3 = X_3_3, Y_3 = Y_3, Yc_3 = Yc_3, C_3 = C_3, D_3 = D_3)

sim_data_long <- sim_data_wide  %>%
  pivot_longer(
    cols = -id, 
    names_to = c(".value", "time"), 
    names_pattern = "(.*)_([0-3])$" 
  )

sim_data_long$time <- as.numeric(sim_data_long$time)

sim_data_long <- sim_data_long %>%
  group_by(id) %>%
  filter(cumsum(lag(pmax(Y, C, Yc) == 1, default = FALSE)) == 0) %>%
  ungroup()

sim_data_long$Yc[sim_data_long$C == 1] <- NA # censoring first, competing events second
sim_data_long$Y[sim_data_long$C == 1 | sim_data_long$Yc == 1 ] <- NA 
head(sim_data_long, 12)
```

    ## # A tibble: 12 × 9
    ##       id  time   X_1    X_2   X_3     Y    Yc     C     D
    ##    <int> <dbl> <dbl>  <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>
    ##  1     1     0     0 -0.741  3.38     0     0     0     0
    ##  2     1     1     0  1.20   3.59     0     0     0     0
    ##  3     1     2     0  4.10   3.24     0     0     0     1
    ##  4     1     3     0  4.17   4.19     0     0     0     1
    ##  5     2     0     1  1.69   1.45     0     0     0     1
    ##  6     2     1     1  3.24   2.74     0     0     0     1
    ##  7     2     2     1  6.69   3.42     0     0     0     1
    ##  8     2     3     1  8.46   3.79     0     0     0     1
    ##  9     3     0     0 -1.72   2.15     0     0     0     0
    ## 10     3     1     0 -1.43   2.15     0     0     0     0
    ## 11     3     2     0  3.31   2.23     0     0     0     0
    ## 12     3     3     0  5.03   2.70     0     0     0     1

We add a competing event using *compevent_name* and *compevent_model*.
By setting *compevent_cens* as *TRUE*, we compute the controlled direct
effect of the treatment.

``` r
sim_data_table <- data.table(sim_data_long)
sim_data_table <- setorder(sim_data_table, id, time)

id <- 'id'
time_points <- 4
time_name <- 'time'
basecovs <- c('X_1')
covnames <- c('X_2', 'X_3', 'D')
covtypes <- c('normal', 'normal', 'binary')
outcome_name <- 'Y'
histories <- c(lagged)
histvars <- list(c('X_2', 'X_3', 'D'))
covparams <- list(
  covlink = c('identity', 'identity', 'logit'),
  covmodels = c(X_2 ~ X_1 + lag1_X_2 + lag1_X_3 + lag1_D,
                X_3 ~ X_1 + lag1_X_2 + lag1_X_3 + lag1_D,
                D ~ X_1 + X_2 + X_3 + lag1_X_2 + lag1_X_3 + lag1_D)
  )
ymodel <- Y ~ D + X_1 + X_2 + X_3 + lag1_X_2 + lag1_X_3 + lag1_D


gform_est <- gformula_survival(
  obs_data = sim_data_table, id = 'id',
  time_points = time_points,
  time_name = time_name, 
  basecovs = basecovs,
  covnames = covnames,
  outcome_name = outcome_name,
  covtypes = covtypes,
  covparams = covparams, 
  ymodel = ymodel,
  compevent_name = 'Yc',
  compevent_model =  Yc ~ D + X_1 + X_2 + X_3, 
  compevent_cens = TRUE,
  histories = histories,
  histvars = histvars,
  seed = 123,
  nsamples = 10,
  censor_name = 'C',
  censor_model = C ~ X_1 + X_2 + X_3 + D,
  intvars = list(c('D'), c('D')),
  interventions = list(
    list(c(static, rep(1, 4))),
    list(c(static, rep(0, 4)))),
  int_descr = c('Always Treat', 'Never Treat')
  )

gform_est
```

    ## PREDICTED RISK UNDER MULTIPLE INTERVENTIONS
    ## 
    ## Intervention      Description
    ## 0         Natural course
    ## 1         Always Treat
    ## 2         Never Treat
    ## 
    ## Sample size = 10000, Monte Carlo sample size = 10000
    ## Number of bootstrap samples = 10
    ## Reference intervention = natural course (0)
    ##  
    ## 
    ##      k Interv. IP weighted risk g-form risk     Risk SE Risk lower 95% CI Risk upper 95% CI Risk ratio       RR SE RR lower 95% CI RR upper 95% CI Risk difference       RD SE RD lower 95% CI RD upper 95% CI % Intervened On Aver % Intervened On
    ##  <num>   <num>            <num>       <num>       <num>             <num>             <num>      <num>       <num>           <num>           <num>           <num>       <num>           <num>           <num>           <num>                <num>
    ##      3       0        0.3287071   0.3055167 0.005191009         0.2976166         0.3132607   1.000000 0.000000000       1.0000000       1.0000000      0.00000000 0.000000000      0.00000000      0.00000000            0.00                0.000
    ##      3       1               NA   0.3804773 0.006279747         0.3693671         0.3857276   1.245357 0.007880205       1.2227500       1.2444055      0.07496055 0.002425646      0.06812469      0.07570382           89.83               60.075
    ##      3       2               NA   0.2757068 0.004898668         0.2696068         0.2846974   0.902428 0.005230475       0.8983906       0.9141885     -0.02980987 0.001708957     -0.03144609     -0.02628360           72.66               39.925

The total effect is computed by setting *compevent_cens* as *FALSE*.

``` r
gform_est <- gformula_survival(
  obs_data = sim_data_table, id = 'id',
  time_points = time_points,
  time_name = time_name, 
  basecovs = basecovs,
  covnames = covnames,
  outcome_name = outcome_name,
  covtypes = covtypes,
  covparams = covparams, 
  ymodel = ymodel,
  compevent_name = 'Yc',
  compevent_model =  Yc ~ D + X_1 + X_2 + X_3, 
  compevent_cens = FALSE,
  histories = histories,
  histvars = histvars,
  seed = 123,
  nsamples = 10,
  censor_name = 'C',
  censor_model = C ~ X_1 + X_2 + X_3 + D,
  intvars = list(c('D'), c('D')),
  interventions = list(
    list(c(static, rep(1, 4))),
    list(c(static, rep(0, 4)))),
  int_descr = c('Always Treat', 'Never Treat')
  )

gform_est
```

    ## PREDICTED RISK UNDER MULTIPLE INTERVENTIONS
    ## 
    ## Intervention      Description
    ## 0         Natural course
    ## 1         Always Treat
    ## 2         Never Treat
    ## 
    ## Sample size = 10000, Monte Carlo sample size = 10000
    ## Number of bootstrap samples = 10
    ## Reference intervention = natural course (0)
    ##  
    ## 
    ##      k Interv. IP weighted risk g-form risk     Risk SE Risk lower 95% CI Risk upper 95% CI Risk ratio       RR SE RR lower 95% CI RR upper 95% CI Risk difference       RD SE RD lower 95% CI RD upper 95% CI % Intervened On Aver % Intervened On
    ##  <num>   <num>            <num>       <num>       <num>             <num>             <num>      <num>       <num>           <num>           <num>           <num>       <num>           <num>           <num>           <num>                <num>
    ##      3       0        0.2854381   0.2739587 0.005655592         0.2655524         0.2804767  1.0000000 0.000000000        1.000000       1.0000000      0.00000000 0.000000000      0.00000000      0.00000000            0.00               0.0000
    ##      3       1               NA   0.3176317 0.005793984         0.3078283         0.3229748  1.1594145 0.016402853        1.122660       1.1771008      0.04367300 0.004133561      0.03387616      0.04748060           87.78              55.0175
    ##      3       2               NA   0.2584368 0.005903646         0.2496297         0.2659285  0.9433423 0.006069979        0.934689       0.9527706     -0.01552186 0.001601740     -0.01755798     -0.01269948           73.73              41.0925

We can also check the model for the competing event.

``` r
gform_est$coeffs
```

    ## $X_2
    ##  (Intercept)          X_1     lag1_X_2     lag1_X_3       lag1_D 
    ##  0.049991823 -0.021570658  1.014435235 -0.003519395  1.903459130 
    ## 
    ## $X_3
    ##   (Intercept)           X_1      lag1_X_2      lag1_X_3        lag1_D 
    ##  0.0282720928 -0.0082515500  0.0004622521  0.9940270921  0.4896540026 
    ## 
    ## $D
    ## (Intercept)         X_1         X_2         X_3    lag1_X_2    lag1_X_3      lag1_D 
    ## -0.06349594  2.02716883  0.66048719 -0.39221639  0.05250841 -0.11735430  0.19325781 
    ## 
    ## $Y
    ##   (Intercept)             D           X_1           X_2           X_3      lag1_X_2      lag1_X_3        lag1_D 
    ## -24.808303390  10.142649482   9.629884402  -4.980919920   2.978227878   0.089955641   0.004380172   5.045259294 
    ## 
    ## $Yc
    ##   (Intercept)             D           X_1           X_2           X_3 
    ## -0.0431001682  2.4701531129 -2.3941682422 -0.0001379012 -2.4809347954 
    ## 
    ## $<NA>
    ##  (Intercept)          X_1          X_2          X_3            D 
    ## -4.921894109  2.549635271 -0.991893090 -0.044161131  0.005256802

We see that the coefficients match the true values.

Lastly, let us compare the results with the true effects. The result for
the never-treat strategy is as follows.

``` r
#never-treat 
set.seed(123)
n_sample <- 10000

D_0 <- rep(0,n_sample)
D_1 <- rep(0,n_sample)
D_2 <- rep(0,n_sample)
D_3 <- rep(0,n_sample)

# T = 0
X_1_0 <- (runif(n_sample, 0,1) > 0.75) + 0
X_2_0 <- rnorm(n_sample, 0, 1.5)
X_3_0 <- abs(rnorm(n_sample, 0, 2.5))
Y_0 <- (plogis(-25 + 10*X_1_0 - 5*X_2_0 + 3*X_3_0 + 10*D_0) > runif(n_sample, 0,1)) + 0
Yc_0 <- (plogis(- 2.5*X_1_0 - 2.5*X_3_0 + 2.5*D_0) > runif(n_sample, 0,1)) + 0
C_0 <- (plogis(2.5*X_1_0 - X_2_0 - 5) > runif(n_sample, 0,1)) + 0

# T = 1
X_1_1 <- X_1_0
X_2_1 <- X_2_0 + 2*D_0 + rnorm(n_sample, 0, 2)
X_3_1 <- pmax(X_3_0 + 0.5*D_0 + rnorm(n_sample, 0, 0.5),0)
Y_1 <- (plogis(-25 + 10*X_1_1 - 5*X_2_1 + 3*X_3_1 + 10*D_1 + 5*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- ifelse(Y_0 == 1, Y_0, Y_1)
C_1 <- (plogis(2.5*X_1_1 - X_2_1 - 5) > runif(n_sample, 0,1)) + 0
C_1 <- ifelse(C_0 == 1, C_0, C_1)
Yc_1 <- (plogis(- 2.5*X_1_1 - 2.5*X_3_1 + 2.5*D_1) > runif(n_sample, 0,1)) + 0
Yc_1 <- ifelse(Yc_0 == 1, Yc_0, Yc_1)

# T = 2
X_1_2 <- X_1_1
X_2_2 <- X_2_1 + 2*D_1 + rnorm(n_sample, 0, 2)
X_3_2 <- pmax(X_3_1 + 0.5*D_1 + rnorm(n_sample, 0, 0.5),0)
Y_2 <-  (plogis(-25 + 10*X_1_2 - 5*X_2_2 + 3*X_3_2 + 10*D_2 + 5*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <- ifelse(Y_1 == 1, Y_1, Y_2)
C_2 <- (plogis(2.5*X_1_2 - X_2_2 - 5) > runif(n_sample, 0,1)) + 0
C_2 <- ifelse(C_1 == 1, C_1, C_2)
Yc_2 <- (plogis(- 2.5*X_1_2 - 2.5*X_3_2 + 2.5*D_2) > runif(n_sample, 0,1)) + 0
Yc_2 <- ifelse(Yc_1 == 1, Yc_1, Yc_2)

# T = 3
X_1_3 <- X_1_2
X_2_3 <- X_2_2 + 2*D_2 + rnorm(n_sample, 0, 2)
X_3_3 <- pmax(X_3_2 + 0.5*D_2 + rnorm(n_sample, 0, 0.5),0)
Y_3 <-  (plogis(-25 + 10*X_1_3 - 5*X_2_3 + 3*X_3_3 + 10*D_3 + 5*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <- ifelse(Y_2 == 1, Y_2, Y_3)
C_3 <- (plogis(2.5*X_1_3 - X_2_3 - 5) > runif(n_sample, 0,1)) + 0
C_3 <- ifelse(C_2 == 1, C_2, C_3)
Yc_3 <- (plogis(- 2.5*X_1_3 - 2.5*X_3_3 + 2.5*D_3) > runif(n_sample, 0,1)) + 0
Yc_3 <- ifelse(Yc_2 == 1, Yc_2, Yc_3)

data.frame(
  direct_effect = mean(Y_3),
  total_effect = mean(Y_0 > Yc_0 |Y_1 > Yc_1 | Y_2 > Yc_2 | Y_3 > Yc_3)
)
```

    ##   direct_effect total_effect
    ## 1        0.2822       0.2601

We also compute the effect of the always-treat strategy.

``` r
set.seed(123)
n_sample <- 10000

D_0 <- rep(1,n_sample)
D_1 <- rep(1,n_sample)
D_2 <- rep(1,n_sample)
D_3 <- rep(1,n_sample)

# T = 0
X_1_0 <- (runif(n_sample, 0,1) > 0.75) + 0
X_2_0 <- rnorm(n_sample, 0, 1.5)
X_3_0 <- abs(rnorm(n_sample, 0, 2.5))
Y_0 <- (plogis(-25 + 10*X_1_0 - 5*X_2_0 + 3*X_3_0 + 10*D_0) > runif(n_sample, 0,1)) + 0
Yc_0 <- (plogis(- 2.5*X_1_0 - 2.5*X_3_0 + 2.5*D_0) > runif(n_sample, 0,1)) + 0
C_0 <- (plogis(2.5*X_1_0 - X_2_0 - 5) > runif(n_sample, 0,1)) + 0

# T = 1
X_1_1 <- X_1_0
X_2_1 <- X_2_0 + 2*D_0 + rnorm(n_sample, 0, 2)
X_3_1 <- pmax(X_3_0 + 0.5*D_0 + rnorm(n_sample, 0, 0.5),0)
D_1 <- (plogis(2*X_1_1 + X_2_1 - 0.5*X_3_1 + 0.25*X_1_0 + 0.1*X_2_0 - 0.2*X_3_0 + 0.25*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- (plogis(-25 + 10*X_1_1 - 5*X_2_1 + 3*X_3_1 + 10*D_1 + 5*D_0) > runif(n_sample, 0,1)) + 0
Y_1 <- ifelse(Y_0 == 1, Y_0, Y_1)
C_1 <- (plogis(2.5*X_1_1 - X_2_1 - 5) > runif(n_sample, 0,1)) + 0
C_1 <- ifelse(C_0 == 1, C_0, C_1)
Yc_1 <- (plogis(- 2.5*X_1_1 - 2.5*X_3_1 + 2.5*D_1) > runif(n_sample, 0,1)) + 0
Yc_1 <- ifelse(Yc_0 == 1, Yc_0, Yc_1)

# T = 2
X_1_2 <- X_1_1
X_2_2 <- X_2_1 + 2*D_1 + rnorm(n_sample, 0, 2)
X_3_2 <- pmax(X_3_1 + 0.5*D_1 + rnorm(n_sample, 0, 0.5),0)
Y_2 <-  (plogis(-25 + 10*X_1_2 - 5*X_2_2 + 3*X_3_2 + 10*D_2 + 5*D_1) > runif(n_sample, 0,1)) + 0
Y_2 <- ifelse(Y_1 == 1, Y_1, Y_2)
C_2 <- (plogis(2.5*X_1_2 - X_2_2 - 5) > runif(n_sample, 0,1)) + 0
C_2 <- ifelse(C_1 == 1, C_1, C_2)
Yc_2 <- (plogis(- 2.5*X_1_2 - 2.5*X_3_2 + 2.5*D_2) > runif(n_sample, 0,1)) + 0
Yc_2 <- ifelse(Yc_1 == 1, Yc_1, Yc_2)

# T = 3
X_1_3 <- X_1_2
X_2_3 <- X_2_2 + 2*D_2 + rnorm(n_sample, 0, 2)
X_3_3 <- pmax(X_3_2 + 0.5*D_2 + rnorm(n_sample, 0, 0.5),0)
Y_3 <-  (plogis(-25 + 10*X_1_3 - 5*X_2_3 + 3*X_3_3 + 10*D_3 + 5*D_2) > runif(n_sample, 0,1)) + 0
Y_3 <- ifelse(Y_2 == 1, Y_2, Y_3)
C_3 <- (plogis(2.5*X_1_3 - X_2_3 - 5) > runif(n_sample, 0,1)) + 0
C_3 <- ifelse(C_2 == 1, C_2, C_3)
Yc_3 <- (plogis(- 2.5*X_1_3 - 2.5*X_3_3 + 2.5*D_3) > runif(n_sample, 0,1)) + 0
Yc_3 <- ifelse(Yc_2 == 1, Yc_2, Yc_3)

data.frame(
  direct_effect = mean(Y_3),
  total_effect = mean(Y_0 > Yc_0 |Y_1 > Yc_1 | Y_2 > Yc_2 | Y_3 > Yc_3)
)
```

    ##   direct_effect total_effect
    ## 1        0.3593       0.3086

We see that the values are close to our estimates.

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-lin2019gformula" class="csl-entry">

Lin, Victoria, Sean McGrath, Zilu Zhang, et al. 2019. “gfoRmula: An r
Package for Estimating Effects of General Time-Varying Treatment
Interventions via the Parametric g-Formula.” *arXiv Preprint
arXiv:1908.07072*.

</div>

</div>
