# The First Casualty of Statistics: Part Thirty Eight
<big>**Causal Survival Analysis V: Discrete-Time Survival Analysis**</big>

<br/>
Jiří Fejlek

2026-12-02
<br/>

<br/> Up to this point, we discussed survival data in which time was treated
as a continuous variable. The principal method we used for causal
inference was the Kaplan-Meier estimator, which provides a nonparametric
estimate of the survival function for a given group of observations (we
typically used it to compare survival times between the treated and
control groups).

We also introduced the Cox proportional hazards model, which we employed
when we needed predictions of individual survival/censoring
probabilities (crucially, when we needed to construct IPCW weights).
Now, there are alternative models to the Cox model we did not discuss
(accelerated failure time models mainly come to mind; see The Nine
Circles of Statistical Modeling, Fifth Circle: Survival Analysis for
more details). However, these would not change our primary overall
strategy of using the IPCW-IPTW Kaplan-Meier estimator.

In this part, we will discuss methods in which we treat time as a
discrete variable instead. This provides several notable advantages.
Mainly, it simplifies the definition of the hazard function and allows
its estimation using standard logistic regression, as we will
demonstrate here. <br/>

## Table of Contents

- [Discrete-Time Survival Analysis](#discrete-time-survival-analysis)
- [Prostate Dataset](#prostate-dataset)
- [Controlled Direct Effect](#controlled-direct-effect)
- [Total Effect](#total-effect)
- [Separable Direct Effect](#separable-direct-effect)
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

## Discrete-Time Survival Analysis

Let’s assume that event times take discrete values
$`t_1 < t_2 < \cdots < t_k.`$ We define the hazard function as the
conditional probability that an event occurs at $`t_j`$ given that the
individual has survived up to $`t_j`$
``` math
h_j = P(T = t_j \mid T \geq t_j).
```
Hence, the definition of the hazard function is much simpler than in the
continuous-time setting, in which the hazard denotes the instantaneous
rate. The survival function is
``` math
S(t_j) = P(T>t_j) = \prod_{t_i\leq t_j} (1- h_i).
```
The simplest estimate of the hazard function is
``` math
 \hat h_j =  \frac{r_j}{n_j},
```
where $`n_j`$ is a number of subjects at risk at time $`t_j`$ and
$`r_j`$ is a number of subjects that failed at time $`t_j`$.
Substituting into the definition of the survival function, we get an
estimator
``` math
\hat S(t_j) = P(T>t_j) = \prod_{i:t_i\leq t_j} \left(1-\frac{r_i}{n_i}\right),
```
which we know already as the *Kaplan-Meier estimator*.

## Prostate Dataset

We will explore the prostate dataset based on (Byar and Green 1980).

``` r
options(width=2000)
prostate <- read.csv('C:/Users/elini/Desktop/first casualty/prostate.csv')
head(prostate)
```

    ##   patno stage              rx dtime                 status age  wt                   pf hx sbp dbp                           ekg       hg sz sg        ap bm sdate
    ## 1     1     3 0.2 mg estrogen    72                  alive  75  76      normal activity  0  15   9                  heart strain 13.79883  2  8 0.2999878  0  2778
    ## 2     2     3 0.2 mg estrogen     1        dead - other ca  54 116      normal activity  0  13   7 heart block or conduction def 14.59961 42 NA 0.6999512  0  2820
    ## 3     3     3 5.0 mg estrogen    40 dead - cerebrovascular  69 102      normal activity  1  14   8                  heart strain 13.39844  3  9 0.2999878  0  2933
    ## 4     4     3 0.2 mg estrogen    20 dead - cerebrovascular  75  94 in bed < 50% daytime  1  14   7                        benign 17.59766  4  8 0.8999023  0  2999
    ## 5     5     3         placebo    65                  alive  67  99      normal activity  0  17  10                        normal 13.39844 34  8 0.5000000  0  3002
    ## 6     6     3 0.2 mg estrogen    24    dead - prostatic ca  71  98      normal activity  0  19  10                        normal 15.09961 10 11 0.5999756  0  3086

The covariates in the dataset are as follows.

- **stage**: clinical stage of prostate cancer
- **rx**: placebo vs. three daily doses of diethylstilbestrol (synthetic
  estrogen)
- **dtime**: follow-up time
- **status**: alive, dead-cerebrovascular, heart or vascular, prostatic
  cancer, pulmonary embolus, respiratory disease, other cancer, other
  specific non-cancer, unspecified non-cancer, unknown cause
- **age**
- **wt**: weight
- **pf**: performance rating (confined to bed, in bed \> 50% daytime, in
  bed \< 50% daytime, normal activity)
- **hx**: cardiovascular disease history (1: yes, 0: no)
- **sbp**: systolic blood pressure
- **dbp**: diastolic blood pressure
- **ekg**: electrocardiogram code (benign, heart block or conduction
  defect, heart strain, normal, old myocardial infarction, recent
  myocardial infarction, rhythmic disturbances & electrolyte
  imbalances).
- **hg**: serum hemoglobin
- **sz**: estimated size of primary tumor
- **sg**: combined index of tumor stage and histologic grade
- **ap**: serum prostatic acid phosphatase
- **bm**: bone metastases

We will follow the code presented at
<https://palolili23.github.io/SER_competing_events_workshop/R/index.html#content>
and
<https://www.elenadudukina.com/post/competing-events/2022-11-24-competing-events/>,
and therefore use the covariates **age**, **pf** (normal activity
vs. others), and **hg**.

``` r
prostate$normalAct <- factor((prostate$pf == "normal activity") + 0)
datasummary_skim(prostate[,c('rx','status','age','normalAct','hg')])
```

<table>
  <thead>
    <tr>
      <th></th>
      <th>Unique</th>
      <th>Missing Pct.</th>
      <th>Mean</th>
      <th>SD</th>
      <th>Min</th>
      <th>Median</th>
      <th>Max</th>
      <th>Histogram</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <td>age</td>
      <td>42</td>
      <td>0</td>
      <td>71.5</td>
      <td>7.1</td>
      <td>48.0</td>
      <td>73.0</td>
      <td>89.0</td>
      <td><img src="Part-Thirty-Eight_files/tinytable_2_ideu6g8fm6fjmygaq8ysk3.png" alt="age histogram" height="16" /></td>
    </tr>
    <tr>
      <td>hg</td>
      <td>91</td>
      <td>0</td>
      <td>13.4</td>
      <td>2.0</td>
      <td>5.9</td>
      <td>13.7</td>
      <td>21.2</td>
      <td><img src="Part-Thirty-Eight_files/tinytable_1_idzerrdddyx315dls3mz55.png" alt="hg histogram" height="16" /></td>
    </tr>
    <tr>
      <td></td>
      <td></td>
      <td>N</td>
      <td>%</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td>rx</td>
      <td>0.2 mg estrogen</td>
      <td>124</td>
      <td>24.7</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>1.0 mg estrogen</td>
      <td>126</td>
      <td>25.1</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>5.0 mg estrogen</td>
      <td>125</td>
      <td>24.9</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>placebo</td>
      <td>127</td>
      <td>25.3</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td>status</td>
      <td>alive</td>
      <td>148</td>
      <td>29.5</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - cerebrovascular</td>
      <td>31</td>
      <td>6.2</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - heart or vascular</td>
      <td>96</td>
      <td>19.1</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - other ca</td>
      <td>25</td>
      <td>5.0</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - other specific non-ca</td>
      <td>28</td>
      <td>5.6</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - prostatic ca</td>
      <td>130</td>
      <td>25.9</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - pulmonary embolus</td>
      <td>14</td>
      <td>2.8</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - respiratory disease</td>
      <td>16</td>
      <td>3.2</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - unknown cause</td>
      <td>7</td>
      <td>1.4</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>dead - unspecified non-ca</td>
      <td>7</td>
      <td>1.4</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td>normalAct</td>
      <td>0</td>
      <td>52</td>
      <td>10.4</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
    <tr>
      <td></td>
      <td>1</td>
      <td>450</td>
      <td>89.6</td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
      <td></td>
    </tr>
  </tbody>
</table>


First, we combine causes of death other than prostatic cancer into a
single competing event.

``` r
prostate$allCause <- prostate$status != "alive"
prostate$eventType <- as.factor(prostate$status)

levels(prostate$eventType) <-
  list(alive = "alive",
       pdeath = "dead - prostatic ca",
       odeath = c(levels(prostate$eventType)[c(2:5, 7:10)]))

head(prostate$eventType)
```

    ## [1] alive  odeath odeath odeath alive  pdeath
    ## Levels: alive pdeath odeath

Next, we filter the data to include only high-dose diethylstilbestrol
and placebo. We also create indicator variables for individual status.

``` r
# only high dose and placebo
prostate$rx <- factor(prostate$rx)
prostRed <- prostate[prostate$rx %in% levels(prostate$rx)[3:4], ]
prostRed$rx <- (prostRed$rx != 'placebo') + 0

prostRed$eventType <- as.integer(prostRed$eventType) - 1 # 0 is censoring, 1 is main event, 2 is comp. event
prostRed$eventCens <- prostRed$eventType == 0
prostRed$eventProst <- prostRed$eventType == 1
```

We can print a quick summary of the outcomes.

``` r
prostRed %>%
  select(rx, eventType) %>%
  mutate(
    rx = factor(case_when(
      rx == 0 ~ "Placebo",
      TRUE ~ "High dose DES"
    )),
    eventType = factor(case_when(
      eventType == 0 ~ "Alive",
      eventType == 1 ~ "Prostate cancer death",
      TRUE ~ "Other cause of death"
    ))
  ) %>%
  count(rx, eventType) %>%
  group_by(rx) %>%
  mutate(summary = sprintf("%d (%.1f%%)", n, n / sum(n) * 100)) %>%
  ungroup() %>%
  select(eventType, rx, summary) %>%
  pivot_wider(names_from = rx, values_from = summary)
```

    ## # A tibble: 3 × 3
    ##   eventType             `High dose DES` Placebo   
    ##   <fct>                 <chr>           <chr>     
    ## 1 Alive                 32 (25.6%)      32 (25.2%)
    ## 2 Other cause of death  66 (52.8%)      58 (45.7%)
    ## 3 Prostate cancer death 27 (21.6%)      37 (29.1%)

It seems that the treatment slightly decreases the probability of death
due to cancer.

To estimate the treatment effects, let us convert the data to long
format (we will truncate it after 60).

``` r
library(survival)

prostRed$Tstart = -0.01 
cutTimes <- c(0:59)

longProstRed <-
  survSplit(
    data = prostRed,
    cut = cutTimes,
    start = "Tstart",
    end = "dtime",
    event = "allCause")

longProstRedCens <-
  survSplit(
    data = prostRed,
    cut = cutTimes,
    start = "Tstart",
    end = "dtime",
    event = "eventCens")

longProstRed$eventCens <- longProstRedCens$eventCens
longProstRed$prostateDeath <- (longProstRed$allCause == 1 &  longProstRed$eventType == 1) + 0
longProstRed$otherDeath <- (longProstRed$allCause == 1 & longProstRed$eventType == 2) + 0
longProstRed <- longProstRed[longProstRed$dtime < length(cutTimes), ]

head(longProstRed[,c('patno','dtime','eventCens', 'allCause', 'prostateDeath', 'otherDeath')])
```

    ##   patno dtime eventCens allCause prostateDeath otherDeath
    ## 1     3     0         0        0             0          0
    ## 2     3     1         0        0             0          0
    ## 3     3     2         0        0             0          0
    ## 4     3     3         0        0             0          0
    ## 5     3     4         0        0             0          0
    ## 6     3     5         0        0             0          0

Since we are dealing with discrete-time data, it is quite likely that
multiple events occur simultaneously. To determine which individuals are
still at risk at a given moment, we will make the standard assumption
that censoring occurs first, then the competing event, and finally the
event of interest. To ensure we drop the corresponding rows when fitting
the censoring/competing-event models, we will set the events in the
“future” to NA.

``` r
longProstRed$prostateDeath[longProstRed$eventCens == 1] <- NA
longProstRed$otherDeath[longProstRed$eventCens == 1] <- NA
longProstRed$prostateDeath[longProstRed$otherDeath == 1] <- NA
```

## Controlled Direct Effect

We will start estimating treatment effects with the controlled direct
effect. To do so, we need to compute inverse probability weights for
censoring and competing events. Let us start with censoring. First, we
notice that all censoring happened after 50 months.

``` r
longProstRed$dtime[longProstRed$eventCens == 1]
```

    ##  [1] 59 58 52 51 53 59 58 55 52 52 57 58 53 52 52 51 58 56 56 52 52 51

Consequently, we will fit the model for censoring probabilities only for
the subset of the data. As we mentioned earlier, since we are dealing
with discrete-time data, we can model censoring probabilities via
logistic regression.

``` r
logit_censoring_model <- glm(eventCens ~  rx + normalAct + age + hx + hg, data = longProstRed[longProstRed$dtime > 50,], family = binomial())
summary(logit_censoring_model)
```

    ## 
    ## Call:
    ## glm(formula = eventCens ~ rx + normalAct + age + hx + hg, family = binomial(), 
    ##     data = longProstRed[longProstRed$dtime > 50, ])
    ## 
    ## Coefficients:
    ##             Estimate Std. Error z value Pr(>|z|)
    ## (Intercept) -5.28029    3.49069  -1.513    0.130
    ## rx           0.41141    0.45141   0.911    0.362
    ## normalAct1   0.31397    1.08517   0.289    0.772
    ## age          0.02596    0.03646   0.712    0.476
    ## hx           0.31277    0.48364   0.647    0.518
    ## hg          -0.03387    0.13117  -0.258    0.796
    ## 
    ## (Dispersion parameter for binomial family taken to be 1)
    ## 
    ##     Null deviance: 189.89  on 616  degrees of freedom
    ## Residual deviance: 188.05  on 611  degrees of freedom
    ## AIC: 200.05
    ## 
    ## Number of Fisher Scoring iterations: 6

We then compute the weights (censoring probabilities are 0 for the rest
of the data).

``` r
predC <- rep(1, dim(longProstRed)[1])
predC[longProstRed$dtime > 50] <- 1 - predict(logit_censoring_model, type = 'response', 
                                              newdata = longProstRed[longProstRed$dtime > 50,])
predC <- unlist(aggregate(predC ~ longProstRed$patno, FUN = cumprod)$predC, use.names = F)
longProstRed$weights_cens <- 1/predC
```

Next, we compute the weights for competing events. First, we fit the model.

``` r
logit_compev_model <- glm(
  otherDeath ~ rx * (dtime + I(dtime ^ 2) + I(dtime ^ 3)) + normalAct + age + hx + hg,
  data = longProstRed,
  family = binomial())
summary(logit_compev_model)
```

    ## 
    ## Call:
    ## glm(formula = otherDeath ~ rx * (dtime + I(dtime^2) + I(dtime^3)) + 
    ##     normalAct + age + hx + hg, family = binomial(), data = longProstRed)
    ## 
    ## Coefficients:
    ##                 Estimate Std. Error z value Pr(>|z|)    
    ## (Intercept)   -7.771e+00  1.581e+00  -4.915  8.9e-07 ***
    ## rx             9.898e-01  5.240e-01   1.889 0.058864 .  
    ## dtime         -1.710e-02  7.061e-02  -0.242 0.808619    
    ## I(dtime^2)     1.315e-03  3.055e-03   0.430 0.666952    
    ## I(dtime^3)    -1.880e-05  3.657e-05  -0.514 0.607141    
    ## normalAct1    -1.498e-01  2.908e-01  -0.515 0.606485    
    ## age            4.752e-02  1.653e-02   2.875 0.004034 ** 
    ## hx             7.024e-01  1.998e-01   3.516 0.000438 ***
    ## hg            -2.381e-02  5.366e-02  -0.444 0.657308    
    ## rx:dtime      -1.336e-01  9.350e-02  -1.429 0.153040    
    ## rx:I(dtime^2)  4.667e-03  4.138e-03   1.128 0.259403    
    ## rx:I(dtime^3) -4.402e-05  5.018e-05  -0.877 0.380336    
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## (Dispersion parameter for binomial family taken to be 1)
    ## 
    ##     Null deviance: 1239.3  on 8647  degrees of freedom
    ## Residual deviance: 1198.8  on 8636  degrees of freedom
    ##   (22 observations deleted due to missingness)
    ## AIC: 1222.8
    ## 
    ## Number of Fisher Scoring iterations: 7

And we derive the weights.

``` r
predcompev  <- 1 - predict(logit_compev_model, type = 'response', newdata = longProstRed)
predcompev <- unlist(aggregate(predcompev ~ longProstRed$patno, FUN = cumprod)$predcompev, use.names = F)
longProstRed$weights_compev <- 1/predcompev
```

The final weights are as follows.

``` r
longProstRed$weights_de <- longProstRed$weights_compev*longProstRed$weights_cens
summary(longProstRed$weights_de)
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##   1.003   1.121   1.262   1.458   1.554   9.782

We get the direct effect of the treatment using the Kaplan-Meier
estimator.

``` r
km_ipcw_control <- survfit(
  Surv(Tstart, dtime, prostateDeath) ~ 1,
  data = longProstRed[longProstRed$rx == 0,],
  weights = weights_de,
  id = patno
)

km_ipcw_treat <- survfit(
  Surv(Tstart, dtime, prostateDeath) ~ 1,
  data = longProstRed[longProstRed$rx == 1,],
  weights = weights_de,
  id = patno
)

prob60_treat <- 1 - km_ipcw_treat$surv[length(km_ipcw_treat$surv)]
prob60_control <- 1 - km_ipcw_control$surv[length(km_ipcw_control$surv)]

round(data.frame(
  prob60_mainev_treat = prob60_treat,
  prob60_mainev_control = prob60_control,
  difference = prob60_treat - prob60_control,
  ratio = prob60_treat/prob60_control
),2)
```

    ##   prob60_mainev_treat prob60_mainev_control difference ratio
    ## 1                0.37                  0.38      -0.01  0.99

In
<https://palolili23.github.io/SER_competing_events_workshop/R/index.html#content>
and
<https://www.elenadudukina.com/post/competing-events/2022-11-24-competing-events/>,
the authors use a custom implementation of the Kaplan-Meier estimator.
We can quickly check that the results are the same.

``` r
nonParametricCumHaz <-
  function(weightVector,
           inputdata,
           grp,
           outcomeProstate = TRUE) {
    outputHazards <- rep(NA, length.out = length(cutTimes))
    counter <- 1
    for (i in cutTimes) {
      if (outcomeProstate) {
        indices <-
          inputdata$dtime == i &
          inputdata$rx == grp &
          inputdata$eventCens == 0 & inputdata$otherDeath == 0
        eventIndicator <- indices & inputdata$prostateDeath == 1
      } else{
        indices <-
          inputdata$dtime == i & inputdata$rx == grp & inputdata$eventCens == 0
        eventIndicator <- indices & inputdata$otherDeath == 1
      }
      outputHazards[counter] <-
        sum(weightVector[eventIndicator]) / sum(weightVector[indices])
      counter <- counter + 1
    }
    return(outputHazards)
  }

nonParametricCumInc <- function(hazard1, hazard2, competing = FALSE) {
  inc <- rep(NA, length.out = length(cutTimes))
  cumulativeSurvival <- c(1, cumprod((1 - hazard1) * (1 - hazard2)))
  counter <- 1
  for (i in 1:length(cutTimes)) {
    if (!competing) {
      inc[i] <- hazard1[i] * (1 - hazard2[i]) * cumulativeSurvival[i]
    } else{
      inc[i] <- hazard1[i] * cumulativeSurvival[i]
    }
  }
  cumInc <- cumsum(inc)
  return(cumInc)
}
```

``` r
Treated_de_hazardP <- nonParametricCumHaz(
  longProstRed$weights_de,
  inputdata = longProstRed,
  grp = 1,
  outcomeProstate = TRUE)
Treated_de_hazardO <- rep(0, length.out = (length(cutTimes)))
cumIncTreated_de <- nonParametricCumInc(Treated_de_hazardP, Treated_de_hazardO)

Placebo_de_hazardP <-
  nonParametricCumHaz(
    longProstRed$weights_de,
    inputdata = longProstRed,
    grp = 0,
    outcomeProstate = TRUE
  )

Placebo_de_hazardO <- rep(0, length.out = (length(cutTimes)))
cumIncPlacebo_de <- nonParametricCumInc(Placebo_de_hazardP, Placebo_de_hazardO)

round(data.frame(
  prob60_mainev_treat = cumIncTreated_de[length(cutTimes)] ,
  prob60_mainev_control = cumIncPlacebo_de[length(cutTimes)],
  difference = cumIncTreated_de[length(cutTimes)] - cumIncPlacebo_de[length(cutTimes)],
  ratio = cumIncTreated_de[length(cutTimes)] / cumIncPlacebo_de[length(cutTimes)]
),2)
```

    ##   prob60_mainev_treat prob60_mainev_control difference ratio
    ## 1                0.37                  0.38      -0.01  0.99

``` r
library('broom')

df_control <- tidy(km_ipcw_control) %>% mutate(group = "Control")
df_treat   <- tidy(km_ipcw_treat)   %>% mutate(group = "Treatment")

start_rows <- tibble(
  time = 0, estimate = 1, conf.low = 1, conf.high = 1,
  group = c("Control", "Treatment")
)

km_df <- bind_rows(start_rows, df_control, df_treat)
km_df$estimate <- 1-km_df$estimate
km_df$conf.low <- 1-km_df$conf.low
km_df$conf.high <- 1-km_df$conf.high

ggplot(km_df, aes(x = time, y = estimate, color = group, fill = group)) +
  geom_step(linewidth = 1) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    x = "Time",
    y = "Probability of Prostate Cancer Death (Direct Effect)",
    color = "Group",
    fill = "Group"
  ) +
  theme_minimal()
```

![](Part-Thirty-Eight_files/figure-GFM/unnamed-chunk-18-1.png)<!-- -->

We observe that the controlled direct effect (the effect of treatment
assuming no competing events) of the treatment slightly decreases the
probability of death due to prostate cancer.

Let’s also compute the direct effect on other causes of death. We fit a
logistic model to the probabilities of the main events and compute the
weights.

``` r
logit_mainev_model <- glm(
  prostateDeath ~ rx * (dtime + I(dtime ^ 2) + I(dtime ^ 3)) + normalAct + age + hx + hg,
  data = longProstRed,
  family = binomial())
summary(logit_mainev_model)
```

    ## 
    ## Call:
    ## glm(formula = prostateDeath ~ rx * (dtime + I(dtime^2) + I(dtime^3)) + 
    ##     normalAct + age + hx + hg, family = binomial(), data = longProstRed)
    ## 
    ## Coefficients:
    ##                 Estimate Std. Error z value Pr(>|z|)   
    ## (Intercept)   -1.506e+00  1.850e+00  -0.814  0.41551   
    ## rx            -5.534e-01  8.761e-01  -0.632  0.52760   
    ## dtime         -6.418e-02  9.571e-02  -0.671  0.50251   
    ## I(dtime^2)     5.144e-03  4.392e-03   1.171  0.24155   
    ## I(dtime^3)    -8.086e-05  5.652e-05  -1.431  0.15253   
    ## normalAct1    -1.040e+00  3.692e-01  -2.816  0.00486 **
    ## age            2.384e-03  1.958e-02   0.122  0.90309   
    ## hx            -5.294e-01  3.082e-01  -1.718  0.08584 . 
    ## hg            -1.845e-01  7.242e-02  -2.548  0.01083 * 
    ## rx:dtime       7.930e-02  1.423e-01   0.557  0.57743   
    ## rx:I(dtime^2) -5.401e-03  6.144e-03  -0.879  0.37930   
    ## rx:I(dtime^3)  8.654e-05  7.484e-05   1.156  0.24751   
    ## ---
    ## Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
    ## 
    ## (Dispersion parameter for binomial family taken to be 1)
    ## 
    ##     Null deviance: 724.31  on 8530  degrees of freedom
    ## Residual deviance: 699.89  on 8519  degrees of freedom
    ##   (139 observations deleted due to missingness)
    ## AIC: 723.89
    ## 
    ## Number of Fisher Scoring iterations: 8

``` r
predmainev  <- 1 - predict(logit_mainev_model, type = 'response', newdata = longProstRed)
predmainev <- unlist(aggregate(predmainev ~ longProstRed$patno, FUN = cumprod)$predmainev, use.names = F)
longProstRed$weights_mainev <- 1/predmainev
longProstRed$weights_de2 <- longProstRed$weights_mainev*longProstRed$weights_cens
```

The direct effect of treatment on other causes of death is as follows.

``` r
km_ipcw_control <- survfit(
  Surv(Tstart, dtime, otherDeath) ~ 1,
  data = longProstRed[longProstRed$rx == 0,],
  weights = weights_de2,
  id = patno
)

km_ipcw_treat <- survfit(
  Surv(Tstart, dtime, otherDeath) ~ 1,
  data = longProstRed[longProstRed$rx == 1,],
  weights = weights_de2,
  id = patno
)

round(data.frame(
  prob60_compev_treat = 1 - km_ipcw_treat$surv[length(km_ipcw_treat$surv)],
  prob60_compev_control = 1 - km_ipcw_control$surv[length(km_ipcw_control$surv)],
  difference = km_ipcw_treat$surv[length(km_ipcw_treat$surv)] - km_ipcw_control$surv[length(km_ipcw_control$surv)],
  ratio = (1 - km_ipcw_treat$surv[length(km_ipcw_treat$surv)])/(1 - km_ipcw_control$surv[length(km_ipcw_control$surv)])
),2)
```

    ##   prob60_compev_treat prob60_compev_control difference ratio
    ## 1                0.57                  0.52      -0.05   1.1

``` r
df_control <- tidy(km_ipcw_control) %>% mutate(group = "Control")
df_treat   <- tidy(km_ipcw_treat)   %>% mutate(group = "Treatment")

start_rows <- tibble(
  time = 0, estimate = 1, conf.low = 1, conf.high = 1,
  group = c("Control", "Treatment")
)

km_df <- bind_rows(start_rows, df_control, df_treat)
km_df$estimate <- 1-km_df$estimate
km_df$conf.low <- 1-km_df$conf.low
km_df$conf.high <- 1-km_df$conf.high

ggplot(km_df, aes(x = time, y = estimate, color = group, fill = group)) +
  geom_step(linewidth = 1) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    x = "Time",
    y = "Probability of Other Cause of Death (Direct Effect)",
    color = "Group",
    fill = "Group"
  ) +
  theme_minimal()
```

![](Part-Thirty-Eight_files/figure-GFM/unnamed-chunk-22-1.png)<!-- -->

We see that the treatment increased the probability of death due to
other causes (under the assumption that prostate cancer death cannot
happen). These observations we made correspond to the result derived
from the data: (Byar and Green 1980) found that the treatment improved
survival for younger patients with high-grade tumors, while harming
older patients with low-grade tumors. This is because high doses of
diethylstilbestrol significantly increase the risk of fatal
cardiovascular events, which is harmful to older patients.

## Total Effect

Next, let’s compute the total effect of the treatment. We know from the
previous Part Thirty Seven that the Aalen-Johansen estimator of the
cumulative incidence function gives the total effect.

``` r
longProstRed$events <- numeric(dim(longProstRed)[1])
longProstRed$events[longProstRed$prostateDeath == 1] <- 1
longProstRed$events[longProstRed$otherDeath == 1] <- 2
longProstRed$events <- factor(longProstRed$events)

aj_ipcw_control <- survfit(
  Surv(Tstart, dtime, events) ~ 1,
  data = longProstRed[longProstRed$rx == 0,],
  weights = weights_cens,
  id = patno
)

aj_ipcw_treat <- survfit(
  Surv(Tstart, dtime, events) ~ 1,
  data = longProstRed[longProstRed$rx == 1,],
  weights = weights_cens,
  id = patno
)

prob60_treat = aj_ipcw_treat$pstate[dim(aj_ipcw_treat$pstate)[1],2]
prob60_control = aj_ipcw_control$pstate[dim(aj_ipcw_control$pstate)[1],2]

round(data.frame(
  prob60_mainev_treat_total_effect = prob60_treat,
  prob60_mainev_control_total_effect = prob60_control,
  difference = prob60_treat - prob60_control,
  ratio = prob60_treat/prob60_control
),2)
```

    ##   prob60_mainev_treat_total_effect prob60_mainev_control_total_effect difference ratio
    ## 1                             0.22                               0.28      -0.06  0.78

``` r
df_control <- tidy(aj_ipcw_control) %>% filter(state == "1") %>% mutate(group = "Control")
df_treat   <- tidy(aj_ipcw_treat)   %>% filter(state == "1") %>% mutate(group = "Treatment")

start_rows <- tibble(
  time = 0, estimate = 0, conf.low = 0, conf.high = 0,
  group = c("Control", "Treatment")
)

km_df <- bind_rows(start_rows, df_control, df_treat)
km_df$estimate <- km_df$estimate
km_df$conf.low <- km_df$conf.low
km_df$conf.high <- km_df$conf.high

ggplot(km_df, aes(x = time, y = estimate, color = group, fill = group)) +
  geom_step(linewidth = 1) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    x = "Time",
    y = "Probability of Prostate Cancer Death (Total Effect) ",
    color = "Group",
    fill = "Group"
  ) +
  theme_minimal()
```

![](Part-Thirty-Eight_files/figure-GFM/unnamed-chunk-24-1.png)<!-- -->

We see that the treatment slightly decreases the probability of death
due to prostate cancer, which corresponds to our estimates of the direct
treatment effect.

Again, we can compare our result with the implementations at
<https://palolili23.github.io/SER_competing_events_workshop/R/index.html#content>
and
<https://www.elenadudukina.com/post/competing-events/2022-11-24-competing-events/>.

``` r
Treated_te_hazardP <-
  nonParametricCumHaz(
    longProstRed$weights_cens,
    inputdata = longProstRed,
    grp = 1,
    outcomeProstate = TRUE)

Treated_te_hazardO <-
  nonParametricCumHaz(
    longProstRed$weights_cens,
    inputdata = longProstRed,
    grp = 1,
    outcomeProstate = FALSE)

cumIncTreated_te <- nonParametricCumInc(Treated_te_hazardP, Treated_te_hazardO)

Placebo_te_hazardP <-
  nonParametricCumHaz(
    longProstRed$weights_cens,
    inputdata = longProstRed,
    grp = 0,
    outcomeProstate = TRUE)

Placebo_te_hazardO <-
  nonParametricCumHaz(
    longProstRed$weights_cens,
    inputdata = longProstRed,
    grp = 0,
    outcomeProstate = FALSE)


cumIncPlacebo_te <- nonParametricCumInc(Placebo_te_hazardP, Placebo_te_hazardO)

cumIncTreated_te_60 <- cumIncTreated_te[length(cutTimes)] 
cumIncPlacebo_te_60 <- cumIncPlacebo_te[length(cutTimes)]

te_rr <- cumIncTreated_te_60 / cumIncPlacebo_te_60
te_rd <- cumIncTreated_te_60 - cumIncPlacebo_te_60

round(data.frame(
  prob60_mainev_treat_total_effect = cumIncTreated_te_60,
  prob60_mainev_control_total_effect = cumIncPlacebo_te_60,
  difference = te_rd,
  ratio = te_rr
),2)
```

    ##   prob60_mainev_treat_total_effect prob60_mainev_control_total_effect difference ratio
    ## 1                             0.22                               0.28      -0.06  0.78

The total effect on the competing event is as follows.

``` r
prob60_treat = aj_ipcw_treat$pstate[dim(aj_ipcw_treat$pstate)[1],3]
prob60_control = aj_ipcw_control$pstate[dim(aj_ipcw_control$pstate)[1],3]

round(data.frame(
  prob60_compev_treat_total_effect = prob60_treat,
  prob60_compev_control_total_effect = prob60_control,
  difference = prob60_treat - prob60_control,
  ratio = prob60_treat/prob60_control
),2)
```

    ##   prob60_compev_treat_total_effect prob60_compev_control_total_effect difference ratio
    ## 2                             0.51                               0.43       0.08  1.19

``` r
df_control <- tidy(aj_ipcw_control) %>% filter(state == "2") %>% mutate(group = "Control")
df_treat   <- tidy(aj_ipcw_treat)   %>% filter(state == "2") %>% mutate(group = "Treatment")

start_rows <- tibble(
  time = 0, estimate = 0, conf.low = 0, conf.high = 0,
  group = c("Control", "Treatment")
)

km_df <- bind_rows(start_rows, df_control, df_treat)
km_df$estimate <- km_df$estimate
km_df$conf.low <- km_df$conf.low
km_df$conf.high <- km_df$conf.high

ggplot(km_df, aes(x = time, y = estimate, color = group, fill = group)) +
  geom_step(linewidth = 1) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    x = "Time",
    y = "Probability of Other Cause of Death (Total Effect) ",
    color = "Group",
    fill = "Group"
  ) +
  theme_minimal()
```

![](Part-Thirty-Eight_files/figure-GFM/unnamed-chunk-27-1.png)<!-- -->

The treatment increases the probability of death from other causes,
which matches our previous result.

## Separable Direct Effect

<https://palolili23.github.io/SER_competing_events_workshop/R/index.html#content>
and
<https://www.elenadudukina.com/post/competing-events/2022-11-24-competing-events/>
also include computation of the third causal effect known as separable
direct effect (Stensrud et al. 2022).

The separable direct effect is somewhat similar to the controlled direct
effect in that it captures the direct effect of treatment on the
probability of the event, rather than the total effect, which also
includes the indirect effect arising from the treatment’s alteration of
the probability of competing events.

The controlled direct effect isolates the direct effect of treatment by
assuming an intervention in which competing events cannot happen
``` math
\text{Controlled Direct Effect} = P[Y^t_m(D= d, Y^t_c = 0) = 1] - P[Y^t_m(D= d, Y^t_c = 0) = 1],
```
where $`Y^t_m`$ denotes the indicator that the main event occurred in
the follow-up period $`0, 1, \ldots, t`$, and where $`Y^t_c`$ denotes
the indicator that the competing event occurred in the follow-up period
$`0, 1, \ldots, t`$.

Separable direct effect isolates the direct effect in a slightly
different way. It assumes a scenario in which we split the treatment
$`D`$ into two parts $`D_m`$ and $`D_c`$; $`D_m`$ affects only the
probability of the main event of interest and $`D_c`$ affects only the
probability of the competing events. Then we can define the causal
effect of treatment as (Stensrud et al. 2022)
``` math
\text{Separable Direct Effect} = P[Y^t_m(D_m= 1, D_c = 0) = 1] - P[Y^t_m(D_m= 0, D_c = 0) = 1].
```

There are two main reasons why one would prefer the separable direct
effect over the controlled direct effect. Firstly, the controlled direct
effect often does not make sense on a fundamental level. Intervention
that prevents competing events (in our case, intervention that prevents
deaths from other causes) is usually impossible. Secondly, and more
crucially, our estimation procedure for controlled direct effects relies
on a very strong, untestable assumption that competing events behave
like conditionally independent censoring.

In contrast, separable direct effect has much more reasonable
identifiability conditions (Stensrud et al. 2022): the standard
assumptions of conditional exchangeability, consistency, and positivity,
and the additional *dismissible component assumption*
``` math
P[Y_m^{t+1}(d_m, d_c) = 1\mid Y_m^t = 0, Y_c^t = 0, X]
```
does not depend on $`d_c`$ and
``` math
P[Y_c^{t+1}(d_m, d_c) = 1 \mid Y_m^t =0, Y_c^t=0, X]
```
does not depend on $`d_m`$, which is a mathematical description of the
ability to split the treatment effect into two distinct components,
i.e., two distinct causal pathways.

For example, in our case, diethylstilbestrol (synthetic estrogen) doses
lower testosterone levels which decreases the risk of prostate cancer
death, but it also increase blood coagulation which increases which
increases the risk of cardiovascular death (i.e., the main source of
deaths due to other causes). Consequently, we can imagine, at least in
principle, an intervention that affects the results only through a
single causal pathway, e.g., just through lowering testosterone levels
keeping blood coagulation levels the same. The separable direct effect
cannot be applied when both the main event and the competing event are
affected by the same mechanism, e.g., both would be affected by the
treatment through say blood coagulation.

Let’s compute the separable direct effect. We will follow the
implementation from
<https://palolili23.github.io/SER_competing_events_workshop/R/index.html#content>.
First, we will convert the survival data to long format and add a
treatment column to represent the second treatment component.

``` r
options(width=2000)
longProstRed_sde <- longProstRed[,c('patno','dtime','rx','normalAct','age','hx','hg', 'prostateDeath', 'otherDeath', 'eventCens')]
longProstRed_sde$crx <- longProstRed_sde$rx
head(longProstRed_sde)
```

    ##   patno dtime rx normalAct age hx       hg prostateDeath otherDeath eventCens crx
    ## 1     3     0  1         1  69  1 13.39844             0          0         0   1
    ## 2     3     1  1         1  69  1 13.39844             0          0         0   1
    ## 3     3     2  1         1  69  1 13.39844             0          0         0   1
    ## 4     3     3  1         1  69  1 13.39844             0          0         0   1
    ## 5     3     4  1         1  69  1 13.39844             0          0         0   1
    ## 6     3     5  1         1  69  1 13.39844             0          0         0   1

Next, we will fit a logistic model of the competing event as a function
of the second component of the treatment (*crx*).

``` r
logit_compev_model <-
  glm(
    otherDeath ~ crx*(dtime + I(dtime ^ 2) + I(dtime ^ 3)) + normalAct + age + hx + hg,
    data = longProstRed_sde,
    family = binomial()
  )
```

We will now create two new datasets, each consisting of data of all
individuals across all time periods $`0, 1, \ldots, T_\text{max}`$. The
first copy represents the treat-all strategy (*rx* = *crx* = 1), and the
second copy represents the placebo strategy (*rx* = *crx* = 0). We will
also predict the hazard function of the competing events using the model
above.

``` r
n <- length(unique(longProstRed_sde$patno))
baseline <- longProstRed_sde[longProstRed_sde$dtime == 0, ]

treated <- baseline[rep(1:n, each = length(cutTimes)), ]
treated$dtime <- rep(cutTimes, n)
treated$rx <- 1
treated$crx <- 1

placebo <- baseline[rep(1:n, each = length(cutTimes)), ] 
placebo$dtime <- rep(cutTimes, n)
placebo$rx <- 0
placebo$crx <- 0

# hazard for treated 
treated$hazardc <- predict(logit_compev_model, newdata = treated, type = 'response')

# hazard for placebo
placebo$hazardc <- predict(logit_compev_model, newdata = placebo, type = 'response')
```

Finally, we compute the censoring weights for the original dataset.

``` r
logit_censoring_model <-
  glm(
    eventCens ~ rx*(dtime + I(dtime ^ 2) + I(dtime ^ 3)) + normalAct + age + hx + hg,
    data = longProstRed_sde,
    family = binomial()
  )

predC <- 1 - predict(logit_censoring_model, newdata = longProstRed_sde, type = 'response')
cum_pred_C <- unlist(aggregate(predC ~ longProstRed_sde$patno, FUN = cumprod)$predC, use.names = F)

ipw_cens <- 1 / cum_pred_C
```

We can now use formula (11) in (Stensrud et al. 2022)
``` math
P[Y_m^{t+1}(d_m, d_c)] = \sum_{k = 0}^t \mathbb{E} \left[w_t(1-Y_m^t)(1-Y_c^t)Y_m^{t+1} \mid D = d_m\right],
```
where
``` math
w_t = \frac{I(C^{t+1} = 0)}{\prod P[C^{t+1} = 0 \mid C^t = Y_m^t = Y^t_c = 0, X, D = d_m]}\frac{\prod P[Y_m^{t+1} = 0 \mid C^t = Y_m^t = Y^t_c = 0, X, D = d_c]}{\prod P[Y_m^{t+1} = 0 \mid C^t = Y_m^t = Y^t_c = 0, X, D = d_m]}.
```
Since we want to compute $`P[Y_m^{t+1}(1, 0)]`$, the weights are the
product of the inverse probability-of-censoring weights for the treated
group and the ratio of cumulative hazards under placebo and under
treatment for the treated group.

``` r
# combine original dataset with computed hazards under placebo/treatment
weightFrame <-
  data.frame(
    dtime = treated$dtime,
    patno = treated$patno,
    predCd0 = (1 - treated$hazardc),
    predCd1 = (1 - placebo$hazardc)
    
  )

compWeightsO <-
  merge(longProstRed_sde,
        weightFrame,
        by = c('patno', 'dtime'),
        all.x = TRUE, sort = FALSE)

predCd0 <- compWeightsO$predCd0
predCd1 <- compWeightsO$predCd1

# compute cumulative products
cum_predCd0 <- unlist(aggregate(predCd0 ~ compWeightsO$patno, FUN = cumprod)$predCd0, use.names = F) 
cum_predCd1 <- unlist(aggregate(predCd1 ~ compWeightsO$patno, FUN = cumprod)$predCd1,use.names = F)

# final weights
ipw_d <- cum_predCd1 / cum_predCd0
ipw_sep <- ipw_d / cum_pred_C
```

``` r
# this function estimates the expectation  using the weighted sample mean

discrete_cuminc_prost <- function(weight_vector, inputdata, grp=0, outcome_y=TRUE,follow_up=1:max_time){
  event_vec <- rep(NA, length.out=length(follow_up))
  counter <- 1 

  n_grp <- sum(inputdata$dtime==0 & inputdata$rx==grp)
  for(i in follow_up){
    if(outcome_y){
      indices <- inputdata$dtime==i & inputdata$rx == grp & inputdata$eventCens==0 & inputdata$otherDeath==0 
      eventIndicator <- indices & inputdata$prostateDeath==1 
    }else{
      indices <- inputdata$dtime==i & inputdata$rx == grp & inputdata$eventCens==0  
      eventIndicator <- indices &  inputdata$otherDeath==1
    }
    event_vec[counter] <- sum(weight_vector[eventIndicator]) / n_grp
    counter <- counter+1
  }
  output_cuminc <- cumsum(event_vec)
  return(output_cuminc)
}

cumIncTreatsepIPW <- discrete_cuminc_prost(ipw_sep,  longProstRed, grp = 1, follow_up = cutTimes)
cumIncTreatedIPW <- discrete_cuminc_prost(ipw_cens, longProstRed, grp = 1, follow_up = cutTimes)
cumIncPlaceboIPW <- discrete_cuminc_prost(ipw_cens, longProstRed, grp = 0, follow_up = cutTimes)

df_control <- data.frame(estimate = cumIncPlaceboIPW) %>% mutate(group = "Control", time = cutTimes)
df_treat <- data.frame(estimate = cumIncTreatedIPW) %>% mutate(group = "Treatment", time = cutTimes)
df_treat_sep <- data.frame(estimate = cumIncTreatsepIPW) %>% mutate(group = "Treatment SDE", time = cutTimes)

start_rows <- tibble(
  time = 0, estimate = 0, group = c("Control", "Treatment", "Treatment SDE")
)

km_df <- bind_rows(start_rows, df_control, df_treat, df_treat_sep)

ggplot(km_df, aes(x = time, y = estimate, color = group, fill = group)) +
  geom_step(linewidth = 1) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    x = "Time",
    y = "Probability of Prostate Cancer Death",
    color = "Group",
    fill = "Group"
  ) +
  theme_minimal()
```

![](Part-Thirty-Eight_files/figure-GFM/unnamed-chunk-33-1.png)<!-- -->

The red and green curves correspond to the ordinary cumulative incidence
function for the main event $`P[Y_m^{t}(D = d)]`$ under placebo
($`D = 0`$) and treatment ($`D = 1`$), respectively; their difference
represents the total effect we computed previously. The blue curve is
the estimator of $`P[Y_m^{t}(D = (1, 0))]`$, and hence, the difference
$`P[Y_m^{t}(D = (1, 0))] - P[Y_m^{t}(D = 0)]`$ represents the separable
direct effect.

The separable direct effect is very close to the total effect. This
indicates that the separable indirect effect
``` math
P[Y_m^{t}(D = 1)] - P[Y_m^{t}(D = (1,0))
```
caused by the effect is that the treatment effect on the event of
interest, through its effect on the competing event, is small. Overall,
we would conclude that the treatment has a direct effect on the
probability of death due to prostate cancer.

## References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-byar1980choice" class="csl-entry">

Byar, David P, and Sylvan B Green. 1980. “The Choice of Treatment for
Cancer Patients Based on Covariate Information.” *Bulletin Du Cancer* 67
(4): 477–90.

</div>

<div id="ref-stensrud2022separable" class="csl-entry">

Stensrud, Mats J, Jessica G Young, Vanessa Didelez, James M Robins, and
Miguel A Hernán. 2022. “Separable Effects for Causal Inference in the
Presence of Competing Events.” *Journal of the American Statistical
Association* 117 (537): 175–83.

</div>

</div>
