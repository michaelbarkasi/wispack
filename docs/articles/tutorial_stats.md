# Customizing statistical analyses

## Introduction

The purpose of a wisp model is to test whether a factor \xi has an
effect \beta\_\xi (such that \beta\_\xi \neq 0) on the spatial
distribution of a gene’s expression, that distribution being
parameterized in terms of expression rate, expression-rate transition
points, and transition slopes. The true value of \beta\_\xi is estimated
by resampling, either using a Markov chain Monte Carlo (MCMC) algorithm,
or by refitting the model to resamples of the data (bootstrapping). This
tutorial will not explain how the MCMC walk and bootstrap resampling are
performed; these details are covered in the [paper introducing
wisp](https://doi.org/10.1101/2025.06.11.659209). Instead, this tutorial
will focus on how p-values and confidence intervals (CI) are computed
from the sampling (i.e., hypothesis testing), how the MCMC and
bootstrapping approaches compare, and how to adjust various key settings
in wispack.[^1]

## Hypothesis testing

Suppose for each spatial parameter z, gene g, context c, and factor \xi
we have some set of resamples of the associated effect \beta, either
generated via MCMC walk or bootstrapping. How do we compute p-values and
confidence intervals?

### Computations

Let \bar{\Phi} be the matrix of all of these values \beta, with rows I
corresponding to resamples and columns J corresponding to the various
combinations of z, g, c, and \xi. Let \Phi\_{IJ} be an element of this
matrix, \langle\Phi\rangle_J be a column of the matrix, and
\langle\Phi\rangle_I be a row of the matrix. Then a CI for significance
level \alpha can be computed for each parameter J via the quantiles of
the sampled values:

\text{CI}(J,\alpha) = \langle Q_J(\alpha/2), Q_J(1-\alpha/2)\rangle

In wispack, the quantiles Q_J are computed using type 7 linear
interpolation (the default for R) over \langle\Phi\rangle_J.

To compute p-values, we use the empirical cumulative distribution
function:

\text{ecdf}(X,X^\prime) = \frac{\|\\X\leq
X^\prime\\\|\_{\\}}{\|X\|\_{\\}}

with \|\cdot\|\_{\\} being the cardinality operator. For each parameter
J, we compute the two-sided p-value by first recentering the sampled
values \langle\Phi\rangle_J around the null hypothesis of zero effect
(i.e., \mu = 0):

\langle\Phi\rangle_J^{\mu=0} = \langle\Phi_J -
\mu(\langle\Phi\rangle_J)\rangle_J

for \Phi_J the scalar value of the effect \beta of parameter J to be
tested. Next, the probability of observing a value of at least
\|\Phi\_{IJ}\|\_{\text{abs}} for the effect \beta of parameter J,
assuming the true value is zero, is computed as:

p(\Phi\_{IJ}) = 1 - \text{ecdf}(\langle\Phi\rangle_J^{\mu=0},
\|\Phi\_{IJ}\|\_{\text{abs}}) +
\text{ecdf}(\langle\Phi\rangle_J^{\mu=0}, -\|\Phi\_{IJ}\|\_{\text{abs}})

with \|\cdot\|\_{\text{abs}} being absolute value. Wispack uses either
Holm-Bonferroni or Bonferroni corrections for multiple comparisons, with
Holm-Bonferroni the default.

### Implementation

Suppose we have the results from a run of wisp, such as this one which
matches the example from the RORB
[tutorial](https://michaelbarkasi.github.io/wispack/articles/tutorial_corticallaminar.md),
except that in addition to the default thousand-step MCMC walk with a
hundred-step burn-in, it also performs a thousand bootstrap resamples.
(As noted in that tutorial, the demo data and the layer-boundary bins
were put into laminar coordinates in June 2025 with an earlier version
of the coordinate transform, and are not reprocessed here.) Let’s fit
this model (this takes a few minutes, owing to the bootstraps):

``` r

# Set random seed for reproducibility
set.seed(123)
# Load wispack
library(wispack, quietly = TRUE)
# Grab data
layer.boundary.bins <- read.csv(
  system.file(
      "extdata",
      "S1_layer_boundary_bins.csv",
      package = "wispack"
    )
  )
countdata <- read.csv(
  system.file(
      "extdata",
      "S1_laminar_countdata_demo.csv.gz",
      package = "wispack"
    )
  )
data.variables <- list(
    species    = "gene",
    ran        = "mouse",
    timeseries = "age"
  )
model <- wisp(
    count.data     = countdata,
    variables      = data.variables,
    model.settings = list(LRO_cost = "none"),
    plot.settings  = list(
      print.plots    = FALSE,
      dim.boundaries = colMeans(layer.boundary.bins)),
    bootstraps.num = 1000,
    max.fork       = 20,
    verbose        = TRUE
  )
```

``` scroll-output
## 
## Parsing data and settings for wisp model
## ----------------------------------------
## 
## Model settings:
##  buffer_factor: 0.05
##  ctol: 1e-06
##  max_penalty_at_distance_factor: 0.01
##  LRO_cost: none
##  LROcutoff: 2
##  LROwindow_factor: 1.25
##  rise_threshold_factor: 0.8
##  max_evals: 1000
##  rng_seed: 42
##  warp_precision: 1e-07
##  round_none: TRUE
##  trtKO: none
##  max_bin: 0
##  inf_warp: 450359962.73705
## 
## Plot settings:
##  print.plots: FALSE
##  dim.boundaries: 78.5, 65.25, 44, 0
##  log.scale: FALSE
##  splitting_factor: 
##  CI_style: TRUE
##  splitting_factor_colors: 120, 240
##  colors: 
##  plot_title: 
##  x_label: 
##  y_label: 
##  y.lim: 
##  label_size: NA
##  title_size: 20
##  axis_size: 12
##  legend_size: 10
##  count_size: 1.5
##  count_jitter: 0.5
##  count.alpha.ran: 0.25
##  count.alpha.none: 0.25
##  pred.alpha.ran: 0.9
##  pred.alpha.none: 1
## 
## MCMC settings:
##  MCMC.burnin: 100
##  MCMC.steps: 1000
##  MCMC.step.size: 0.5
##  MCMC.prior: 1
##  MCMC.neighbor.filter: 1
## 
## Variable dictionary:
##  count: count
##  bin: bin
##  context: context
##  species: gene
##  ran: mouse
##  timeseries: age
##  fixedeffects: hemisphere, age
## 
## Parsed data (head only):
## ------------------------------
##   count bin context species ran hemisphere timeseries
## 1     0 100  cortex  Bcl11b   1       left         12
## 2     0  99  cortex  Bcl11b   1       left         12
## 3     0  93  cortex  Bcl11b   1       left         12
## 4     0  98  cortex  Bcl11b   1       left         12
## 5     0  94  cortex  Bcl11b   1       left         12
## 6     0  94  cortex  Bcl11b   1       left         12
## ----
## 
## Initializing Cpp (wspc) model
## ----------------------------------------
## Context grouping levels: "cortex"
## Species grouping levels: "Bcl11b" "Cux2" "Fezf2" "Nxph3" "Rorb" "Satb2"
## Random-effect grouping levels: "none" "1" "2" "3" "4"
## 
## Infinity handling:
## machine epsilon: (eps_): 2.22045e-16
## pseudo-infinity (inf_): 1e+100
## warp_precision: 1e-07
## implied pseudo-infinity for unbounded warp (inf_warp): 4.5036e+08
## 
## Extracting variables and data information:
## Max bin: 100
## Fixed effects: "hemisphere" "timeseries"
## Ref levels: "left" "12"
## Time series detected: "12" "18"
## Created treatment levels: "ref" "right" "18" "right18"
## Total rows in summed count data table: 12000
## Number of rows with unique model components: 120
## 
## Running LRO change-point detection and setting initial parameters
## ----------------------------------------
## 
## Estimated change points
## Estimated initial parameters
## Number of parameters: 300
## Size of boundary vector: 1260
## 
## Estimating model parameters
## ----------------------------------------
## 
## Running MCMC stimulations
## step: 1/1100
## step: 110/1100
## step: 220/1100
## step: 330/1100
## step: 440/1100
## step: 550/1100
## step: 660/1100
## step: 770/1100
## step: 880/1100
## step: 990/1100
## All complete!
## Acceptance rate (aim for 0.2-0.3): 0.246085
## Penalized nll: 11976.4
## 
## MCMC simulation complete... 
## MCMC run time (total), minutes: 0.365
## MCMC run time (per retained step), seconds: 0.02
## MCMC run time (per step), seconds: 0.02
## 
## Running bootstrap fits
## Performing initial fit of full data
## Penalized nll: 11976.4
## Batch: 1/50, 0.126585 sec/bs
## Batch: 5/50, 0.117247 sec/bs
## Batch: 10/50, 0.115474 sec/bs
## Batch: 15/50, 0.121832 sec/bs
## Batch: 20/50, 0.127755 sec/bs
## Batch: 25/50, 0.123575 sec/bs
## Batch: 30/50, 0.119737 sec/bs
## Batch: 35/50, 0.113465 sec/bs
## Batch: 40/50, 0.113096 sec/bs
## Batch: 45/50, 0.122024 sec/bs
## All complete!
## 
## Bootstrap simulation complete... 
## Bootstrap run time (total), minutes: 2.043
## Bootstrap run time (per sample), seconds: 0.123
## Bootstrap run time (per sample, per thread), seconds: 2.452
## 
## Computing p-values and CI for model parameters
## ----------------------------------------
## 
## Grabbing sample results, only resamples with converged fit... 
## Computing 95% confidence intervals... 
## Estimating p-values from resampled parameters... 
## 
## Recommended resample size for alpha = 0.05, 171 tests
## with bootstrapping/MCMC: 3420
## Actual resample size: 1001
## 
## Stat summary (head only):
## ------------------------------
##                                  parameter      estimate      CI.low    CI.high   p.value p.value.adj    alpha.adj significance
## 1       baseline_cortex_Rt_Bcl11b_Tns/Blk1  3.3880114451  3.30500897 3.40212815        NA          NA           NA             
## 2   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk1 -0.0003773747 -0.07507784 0.07339858 0.9890110    2.967033 0.0166666667           ns
## 3      beta_Rt_cortex_Bcl11b_18_X_Tns/Blk1  0.6072410701  0.51496657 0.72377372 0.0000000    0.000000 0.0002923977          ***
## 4 beta_Rt_cortex_Bcl11b_right18_X_Tns/Blk1  0.0461743004 -0.08550940 0.14890972 0.2657343   13.818182 0.0009615385           ns
## 5       baseline_cortex_Rt_Bcl11b_Tns/Blk2  2.2781929967  1.99837574 2.55129060        NA          NA           NA             
## 6   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk2  0.0822301676 -0.45766257 0.51713430 0.6013986   16.237762 0.0018518519           ns
## ----
## 
## Computing 95% CI for predicated values by bin... 
## 
## Analyzing residuals
## ----------------------------------------
## 
## Computing residuals... 
## Making masks... 
## Making plots and saving stats... 
## 
## Log-residual summary by grouping variables (head only):
## ------------------------------
##          group      mean        sd  variance
## 1          all 0.2389661 0.3918609 0.1535550
## 2 ran_lvl_none 0.2321238 0.3174750 0.1007903
## 3    ran_lvl_1 0.2384415 0.3968682 0.1575043
## 4    ran_lvl_2 0.2132537 0.3938506 0.1551183
## 5    ran_lvl_3 0.2751780 0.4605209 0.2120795
## 6    ran_lvl_4 0.2426757 0.4399106 0.1935213
## ----
## 
## Making plots
## ----------------------------------------
## 
## Making MCMC walks plots... 
## Making MCMC vs bootstrap parameter distribution comparison plots... 
## Making effect parameter distribution plots... 
## Making rate-count plots... 
## Making time series plots... 
## Making parameter plots...
```

The function wisp will automatically compute p-values and CIs, unless
its option fit_only is set to TRUE (by default, it’s FALSE). However,
wisp does not allow for customizing the computations for p-values and
CIs. By default, it uses \alpha = 0.05 and a Holm-Bonferroni correction.

This default analysis can be accessed from the output of wisp via its
object stats and sub-object parameters:

``` r

print(head(model$stats$parameters))
```

``` scroll-output
##                                  parameter      estimate      CI.low    CI.high   p.value p.value.adj    alpha.adj significance
## 1       baseline_cortex_Rt_Bcl11b_Tns/Blk1  3.3880114451  3.30500897 3.40212815        NA          NA           NA             
## 2   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk1 -0.0003773747 -0.07507784 0.07339858 0.9890110    2.967033 0.0166666667           ns
## 3      beta_Rt_cortex_Bcl11b_18_X_Tns/Blk1  0.6072410701  0.51496657 0.72377372 0.0000000    0.000000 0.0002923977          ***
## 4 beta_Rt_cortex_Bcl11b_right18_X_Tns/Blk1  0.0461743004 -0.08550940 0.14890972 0.2657343   13.818182 0.0009615385           ns
## 5       baseline_cortex_Rt_Bcl11b_Tns/Blk2  2.2781929967  1.99837574 2.55129060        NA          NA           NA             
## 6   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk2  0.0822301676 -0.45766257 0.51713430 0.6013986   16.237762 0.0018518519           ns
```

To customize the computations for p-values and CIs, we can use the
function sample_stats. This function assumes that resamples have already
been generated, by either MCMC walk or bootstrapping. It itself does not
run these resamples; it merely extracts p-values and CIs from them. The
function sample_stats allows for setting a new alpha level and for
switching between Holm-Bonferroni and Bonferroni corrections. It returns
a copy of model with (1) a new or (if it already existed) re-written
entry parameters under stats holding a data frame giving, for each
parameter, its name, estimate, confidence interval (CI.low, CI.high),
p-value, adjusted p-value (p.value.adj), adjusted alpha (alpha.adj), and
significance level (significance), and also (2) new (or re-written) 95%
confidence interval range columns in count.data.summed for predicted log
count by bin.

``` r

model <- sample_stats(
    model,
    alpha      = 0.01,
    Bonferroni = TRUE,
    verbose    = TRUE
  )
```

``` scroll-output
## 
## 
## Computing p-values and CI for model parameters
## ----------------------------------------
## 
## Grabbing sample results, only resamples with converged fit... 
## Computing 95% confidence intervals... 
## Estimating p-values from resampled parameters... 
## 
## Recommended resample size for alpha = 0.01, 171 tests
## with bootstrapping/MCMC: 17100
## Actual resample size: 1001
## 
## Stat summary (head only):
## ------------------------------
##                                  parameter      estimate      CI.low    CI.high   p.value p.value.adj    alpha.adj significance
## 1       baseline_cortex_Rt_Bcl11b_Tns/Blk1  3.3880114451  3.27271827 3.42939874        NA          NA 5.847953e-05             
## 2   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk1 -0.0003773747 -0.11319229 0.09238264 0.9890110   169.12088 5.847953e-05           ns
## 3      beta_Rt_cortex_Bcl11b_18_X_Tns/Blk1  0.6072410701  0.51454410 0.72512609 0.0000000     0.00000 5.847953e-05          ***
## 4 beta_Rt_cortex_Bcl11b_right18_X_Tns/Blk1  0.0461743004 -0.09743408 0.15046710 0.2657343    45.44056 5.847953e-05           ns
## 5       baseline_cortex_Rt_Bcl11b_Tns/Blk2  2.2781929967  1.72553705 2.65759197        NA          NA 5.847953e-05             
## 6   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk2  0.0822301676 -0.47422397 0.54076186 0.6013986   102.83916 5.847953e-05           ns
## ----
## 
## Computing 95% CI for predicated values by bin...
```

Above we switched from \alpha = 0.05 to \alpha = 0.01 and from a
Holm-Bonferroni to a Bonferroni correction. As can be seen in the print
out, if verbose is set to TRUE, sample_stats will print out both the
head of model\$stats\$parameters and also information about the
threshold \alpha and the number of hypothesis tests run. In this case,
\alpha = 0.01 and 171 tests were run. In addition, the function
sample_stats estimates the number of resamples needed for threshold
\alpha and outputs both this number and the actual number of resamples
used. In this case, it’s recommended that 17,100 resamples are used, but
only 1,001 are given (the thousand bootstraps, plus the original fit of
the model to the data). Hence, if this were a real analysis, either
\alpha should be increased (e.g., back up to 0.05), or the number of
bootstraps increased.

## MCMC

By default, wispack resamples effects \beta using a MCMC walk of a
thousand steps with a hundred-step burn-in.

### Adjusting settings

The settings for the MCMC walk can be adjusted with the MCMC.settings
argument of the wisp function:

``` r

# Set new MCMC values 
MCMC.settings.new <- list(
      MCMC.burnin          = 1e2,
      MCMC.steps           = 1e3,
      MCMC.step.size       = 0.5,
      MCMC.prior           = 1.0, 
      MCMC.neighbor.filter = 1
    )

# Use new settings in wisp
model <- wisp(
    count.data      = countdata,
    variables       = data.variables,
    MCMC.settings   = MCMC.settings.new,
    plot.settings   = list(
        print.plots    = FALSE, 
        dim.boundaries = colMeans(layer.boundary.bins)
      ),
    bootstraps.num  = 1000, 
    max.fork        = 5,
    verbose         = TRUE
  )
```

This code chunk is just for demonstration; it is not run. Also, the
values shown are the defaults.

- **MCMC.burnin**: Number of initial steps to discard as burn-in. This
  is the number of steps it’s expected to take to find a reasonable fit
  of the data.
- **MCMC.steps**: Total number of MCMC steps to run after burn-in. These
  are the steps used for estimating the effects \beta.
- **MCMC.step.size**: Step size for the MCMC walk. Larger values lead to
  larger jumps in parameter space, which can help escape local minima,
  but can also lead to lower acceptance rates.
- **MCMC.prior**: For a given effect value \beta, a random step
  \beta^\prime is accepted or rejected based on the ratio
  \text{P}(\beta^\prime) / \text{P}(\beta), where the probabilities
  \text{P}(\cdot) are computed using Bayes rule from the product of the
  likelihood \text{P}(y\|\beta) and the prior \text{P}(\beta). The
  likelihoods are straightforward to compute; the priors are not. For
  transition-points, it’s assumed that all positions – and hence all
  effects \beta are equally likely. Thus, the prior drops out. For rates
  and slopes, however, the prior is assumed to be a normal distribution
  centered at zero. The value of MCMC.prior sets the standard deviation
  of this normal distribution. Currently this variable must be a single
  numeric value.
- **MCMC.neighbor.filter**: If this value is \>1, then only every
  MCMC.neighbor.filter-th step is saved for statistical analysis. This
  can help reduce autocorrelation between samples.

### Plotting walks

Wispack includes plot with type = “MCMC.walks” for visualizing MCMC
walks.

``` r

MCMC_walk_plots <- plot(
 model,
 type        = "MCMC.walks",
 print.plots = FALSE,
 verbose     = FALSE, 
 low_samples = 10
)
```

This function returns three plots: one showing the walks taken by
high-valued parameters (i.e., mean \>20), one showing the walks taken by
low-valued parameters (i.e., mean \leq 20), and one showing the negative
log-likelihood (NLL) across the MCMC steps. It’s assumed that the vast
majority of model parameters will be low-valued. Thus, it’s impractical
to plot them all. So, the low_samples argument sets the number of
low-value parameters to plot. Parameters are chosen at random, as a
sampling to see how the MCMC walk behaves.

``` r

print(MCMC_walk_plots$plot.walks.parameters_low)
```

![](tutorial_stats_files/figure-html/plot_MCMC_walks_low-1.png)

As can be seen, there is high autocorrelation between steps, i.e., the
value at a given point is much closer to the values of its neighbors
than to the values of more distant points. This is undesirable, as it
means that many of the samples are not independent. A higher value for
MCMC.neighbor.filter may help, as it essentially skips nearby samples.

Now, for the walks from the high-value parameters (which will generally
include only the baseline values for transition points):

``` r

print(MCMC_walk_plots$plot.walks.parameters_high)
```

![](tutorial_stats_files/figure-html/plot_MCMC_walks_high-1.png)

Here again we see high amounts of autocorrelation.

Finally, we can inspect the negative log-likelihood (NLL) across the
MCMC steps:

``` r

print(MCMC_walk_plots$plot.walks.nll)
```

![](tutorial_stats_files/figure-html/plot_MCMC_walks_nll-1.png)

Notice that the NLL is generally decreasing across the MCMC steps, but
only by about \sim 0.2\\. This suggests that the MCMC walk is exploring
a minima without much chance of escaping. This is good if it’s the
global minima, but bad if it’s a local minima. We can get some insight
into whether the MCMC walk has found the global minima by looking at how
its NLL values compare to the NLL value found by the gradient-descent
optimization (L-BFGS) used to fit the model to the data initially. plot
with type = “MCMC.walks” makes this comparison easy, as it normalizes
the NLL values from the MCMC walk by dividing them by the NLL value from
the initial fit. The plot shows these values hover around 1.01, meaning
that the MCMC walk stays around 1\\ worse than the initial fit. Hence,
the walk is caught in a local minima.

### Reconciling MCMC and L-BFGS

Despite being the default, MCMC walks are often a poor choice for all
but the simplest wisp models, given the high autocorrelation and
tendency to get trapped in local minima. MCMC walks are the default
because they are computationally much faster and can be run on a single
core. However, using them often requires throwing out the initial fit
from L-BFGS. To see why, first note that the wisp function returns two
matrices of parameter resamples plus a character string specifying the
type of resamples to be used:

``` r

paste0(names(model)[grep("sample.params", names(model))], collapse = ", ")
```

``` scroll-output
## [1] "sample.params.type, sample.params.bs, sample.params.MCMC"
```

The matrices sample.params.bs and sample.params.MCMC contain the
bootstrap and MCMC resamples, respectively. The matrix
sample.params.\<sample.params.type\> is used by the sample_stats
function. If sample.params.bs is present, then sample.params.type will
be “bs”, otherwise it will be “MCMC”. Thus, when both MCMC walks and
bootstrap resamples are run, sample.params ignores the MCMC walks and
uses the bootstrap resamples. However, we can force a change by manually
resetting sample.params.type to “MCMC”. Let’s make a copy of our model
that uses the MCMC walks and re-run the statistical analysis on it:

``` r

model_MCMC                    <- model
model_MCMC$sample.params.type <- "MCMC"
model_MCMC                    <- sample_stats(model_MCMC)
```

``` scroll-output
## 
## 
## Computing p-values and CI for model parameters
## ----------------------------------------
## 
## Grabbing sample results... 
## Computing 95% confidence intervals... 
## Estimating p-values from resampled parameters... 
## 
## Recommended resample size for alpha = 0.05, 171 tests
## with bootstrapping/MCMC: 3420
## Actual resample size: 1001
## 
## Stat summary (head only):
## ------------------------------
##                                  parameter      estimate      CI.low    CI.high  p.value p.value.adj    alpha.adj significance
## 1       baseline_cortex_Rt_Bcl11b_Tns/Blk1  3.3880114451 3.257259190 3.57683057       NA          NA           NA             
## 2   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk1 -0.0003773747 0.009057961 0.01865859 0.957043    0.957043 0.0500000000           ns
## 3      beta_Rt_cortex_Bcl11b_18_X_Tns/Blk1  0.6072410701 0.387548476 0.60704006 0.000000    0.000000 0.0002923977          ***
## 4 beta_Rt_cortex_Bcl11b_right18_X_Tns/Blk1  0.0461743004 0.032824337 0.06588826 0.000000    0.000000 0.0002941176          ***
## 5       baseline_cortex_Rt_Bcl11b_Tns/Blk2  2.2781929967 1.923734236 2.64818473       NA          NA           NA             
## 6   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk2  0.0822301676 0.069129014 0.10433351 0.000000    0.000000 0.0002958580          ***
## ----
## 
## Computing 95% CI for predicated values by bin...
```

Now, let’s plot the values \beta for RORB for the effect of age in the
left hemisphere. We will highlight the value found by the L-BFGS fit
with a large yellow asterisk. Here are the distributions from the
bootstrap resamples:

``` r

plots.param <- plot(model, type = "parameters", species = "Rorb", print.plots = FALSE, verbose = FALSE)
print(
  plots.param$plot_treatment_18_cortex_Rorb + 
    scale_y_continuous(expand = expansion(mult = 0.1)) +
    geom_point(aes(y = means), shape = 8, size = 4, stroke = 2, color = "black",  na.rm = TRUE) + 
    geom_point(aes(y = means), shape = 8, size = 4, stroke = 1, color = "yellow", na.rm = TRUE)
  )
```

![](tutorial_stats_files/figure-html/plot_RORB_bootstrap-1.png)

Notice that the L-BFGS fits mostly fall near the medians (i.e., peaks)
of the distributions. The L-BFGS fits are certainly all *within* the
distributions found by the bootstraps. This is to be expected, as the
bootstrapped resamples are got by performing new L-BFGS fits to
resamples of the count data.

In contrast, by plotting the distributions from the MCMC walks, we can
see that the L-BFGS fits never fall near the median, and often fall well
outside the range of MCMC walk values. Within the MCMC walk results, the
L-BFGS fit is often an outlier.

``` r

plots.param_MCMC <- plot(model_MCMC, type = "parameters", species = "Rorb", print.plots = FALSE, verbose = FALSE)
print(
  plots.param_MCMC$plot_treatment_18_cortex_Rorb + 
    scale_y_continuous(expand = expansion(mult = 0.1)) +
    geom_point(aes(y = means), shape = 8, size = 4, stroke = 2, color = "black",  na.rm = TRUE) + 
    geom_point(aes(y = means), shape = 8, size = 4, stroke = 1, color = "yellow", na.rm = TRUE)
  )
```

![](tutorial_stats_files/figure-html/plot_RORB_MCMC-1.png)

The reason for this mismatch is that the MCMC walk gets stuck in a local
minima and cannot properly explore the parameter space. Both the L-BFGS
gradient descent and the MCMC walk start from the same set of initial
parameters, but they don’t end up in the same place.

Three possible solutions suggest themselves:

1.  Increase the value of MCMC.step.size to allow for more exploration
    of the parameter space.
2.  Set MCMC.burnin to zero and start the walk from the L-BFGS fit.
3.  Discard the L-BFGS fit and use the median of the MCMC walk as the
    estimate of each effect \beta.

Each of these options have downsides. In practical terms, (1) is often
unworkable, as significantly larger step sizes tend to lead to
acceptance rates near (or at) zero. Option (2), interestingly, has the
same problem, unless step size is so small that the acceptance rate is
very high, leaving the space around the L-BFGS fit underexplored. (As to
implementing this option, if the number of burn-in steps is set to zero,
wispack will automatically switch to starting the walk at the L-BFGS
fit.) In both cases, the root issue is presumably the non-linearity of
the model: small changes to viable parameters often produce large
changes in predictions, leading to a worse fit with the data. The L-BFGS
fit gets around this issue because following the gradient allows for
navigating around these non-linearities.

We’re left with option (3), which is unsatisfactory (of course) because
it leaves us with final estimates that are known to be suboptimal fits.
Still, if we wish to implement it, the argument use.median in the wisp
function allows for doing so. If this argument is set to TRUE, then the
median of the MCMC walk is used as the estimate of each effect \beta,
rather than the L-BFGS fit. As an example, we can re-run the model:

``` r

# Grab data 
countdata <- read.csv(
  system.file(
      "extdata", 
      "S1_laminar_countdata_demo.csv.gz", 
      package = "wispack"
    )
  )

# Specify variables for wisp
data.variables <- list(
    species    = "gene",
    ran        = "mouse",
    timeseries = "age"
  )

# Run with median
model_median <- wisp(
    count.data     = countdata,
    variables      = data.variables,
    use.median     = TRUE,
    model.settings = list(LRO_cost = "none"), 
    plot.settings  = list(print.plots = FALSE),
    bootstraps.num = 0, 
    verbose        = TRUE
  )
```

``` scroll-output
## 
## Parsing data and settings for wisp model
## ----------------------------------------
## 
## Model settings:
##  buffer_factor: 0.05
##  ctol: 1e-06
##  max_penalty_at_distance_factor: 0.01
##  LRO_cost: none
##  LROcutoff: 2
##  LROwindow_factor: 1.25
##  rise_threshold_factor: 0.8
##  max_evals: 1000
##  rng_seed: 42
##  warp_precision: 1e-07
##  round_none: TRUE
##  trtKO: none
##  max_bin: 0
##  inf_warp: 450359962.73705
## 
## Plot settings:
##  print.plots: FALSE
##  dim.boundaries: 
##  log.scale: FALSE
##  splitting_factor: 
##  CI_style: TRUE
##  splitting_factor_colors: 120, 240
##  colors: 
##  plot_title: 
##  x_label: 
##  y_label: 
##  y.lim: 
##  label_size: NA
##  title_size: 20
##  axis_size: 12
##  legend_size: 10
##  count_size: 1.5
##  count_jitter: 0.5
##  count.alpha.ran: 0.25
##  count.alpha.none: 0.25
##  pred.alpha.ran: 0.9
##  pred.alpha.none: 1
## 
## MCMC settings:
##  MCMC.burnin: 100
##  MCMC.steps: 1000
##  MCMC.step.size: 0.5
##  MCMC.prior: 1
##  MCMC.neighbor.filter: 1
## 
## Variable dictionary:
##  count: count
##  bin: bin
##  context: context
##  species: gene
##  ran: mouse
##  timeseries: age
##  fixedeffects: hemisphere, age
## 
## Parsed data (head only):
## ------------------------------
##   count bin context species ran hemisphere timeseries
## 1     0 100  cortex  Bcl11b   1       left         12
## 2     0  99  cortex  Bcl11b   1       left         12
## 3     0  93  cortex  Bcl11b   1       left         12
## 4     0  98  cortex  Bcl11b   1       left         12
## 5     0  94  cortex  Bcl11b   1       left         12
## 6     0  94  cortex  Bcl11b   1       left         12
## ----
## 
## Initializing Cpp (wspc) model
## ----------------------------------------
## Context grouping levels: "cortex"
## Species grouping levels: "Bcl11b" "Cux2" "Fezf2" "Nxph3" "Rorb" "Satb2"
## Random-effect grouping levels: "none" "1" "2" "3" "4"
## 
## Infinity handling:
## machine epsilon: (eps_): 2.22045e-16
## pseudo-infinity (inf_): 1e+100
## warp_precision: 1e-07
## implied pseudo-infinity for unbounded warp (inf_warp): 4.5036e+08
## 
## Extracting variables and data information:
## Max bin: 100
## Fixed effects: "hemisphere" "timeseries"
## Ref levels: "left" "12"
## Time series detected: "12" "18"
## Created treatment levels: "ref" "right" "18" "right18"
## Total rows in summed count data table: 12000
## Number of rows with unique model components: 120
## 
## Running LRO change-point detection and setting initial parameters
## ----------------------------------------
## 
## Estimated change points
## Estimated initial parameters
## Number of parameters: 300
## Size of boundary vector: 1260
## 
## Estimating model parameters
## ----------------------------------------
## 
## Running MCMC stimulations
## step: 1/1100
## step: 110/1100
## step: 220/1100
## step: 330/1100
## step: 440/1100
## step: 550/1100
## step: 660/1100
## step: 770/1100
## step: 880/1100
## step: 990/1100
## All complete!
## Acceptance rate (aim for 0.2-0.3): 0.246085
## 
## MCMC simulation complete... 
## MCMC run time (total), minutes: 0.356
## MCMC run time (per retained step), seconds: 0.019
## MCMC run time (per step), seconds: 0.019
## 
## Computing p-values and CI for model parameters
## ----------------------------------------
## 
## Grabbing sample results... 
## Computing 95% confidence intervals... 
## Estimating p-values from resampled parameters... 
## 
## Recommended resample size for alpha = 0.05, 171 tests
## with bootstrapping/MCMC: 3420
## Actual resample size: 1001
## 
## Stat summary (head only):
## ------------------------------
##                                  parameter    estimate      CI.low    CI.high p.value p.value.adj    alpha.adj significance
## 1       baseline_cortex_Rt_Bcl11b_Tns/Blk1 3.425420516 3.257259190 3.57683057      NA          NA           NA             
## 2   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk1 0.009900353 0.008899514 0.01985140       0           0 0.0002923977          ***
## 3      beta_Rt_cortex_Bcl11b_18_X_Tns/Blk1 0.484414278 0.387548976 0.60580230       0           0 0.0002941176          ***
## 4 beta_Rt_cortex_Bcl11b_right18_X_Tns/Blk1 0.052372627 0.032824377 0.06588796       0           0 0.0002958580          ***
## 5       baseline_cortex_Rt_Bcl11b_Tns/Blk2 2.193585848 1.923734236 2.64818473      NA          NA           NA             
## 6   beta_Rt_cortex_Bcl11b_right_X_Tns/Blk2 0.091021492 0.069129264 0.10433317       0           0 0.0002976190          ***
## ----
## 
## Computing 95% CI for predicated values by bin... 
## 
## Analyzing residuals
## ----------------------------------------
## 
## Computing residuals... 
## Making masks... 
## Making plots and saving stats... 
## 
## Log-residual summary by grouping variables (head only):
## ------------------------------
##          group        mean        sd  variance
## 1          all  0.19688703 0.5245301 0.2751318
## 2 ran_lvl_none  0.20263236 0.3713979 0.1379364
## 3    ran_lvl_1 -0.24153966 0.4482183 0.2008997
## 4    ran_lvl_2  0.01479666 0.5115663 0.2617001
## 5    ran_lvl_3  0.53343585 0.5029123 0.2529208
## 6    ran_lvl_4  0.46936460 0.4971271 0.2471353
## ----
## 
## Making plots
## ----------------------------------------
## 
## Making MCMC walks plots... 
## Making effect parameter distribution plots... 
## Making rate-count plots... 
## Making time series plots... 
## Making parameter plots...
```

Now, let’s plot the age-effect parameters again, this time with the
median estimate from the MCMC walk highlighted:

``` r

median_plots.param <- plot(model_median, type = "parameters", species = "Rorb", print.plots = FALSE, verbose = FALSE)
print(
  median_plots.param$plot_treatment_18_cortex_Rorb +
    scale_y_continuous(expand = expansion(mult = 0.1)) +
    geom_point(aes(y = means), shape = 8, size = 4, stroke = 2, color = "black",  na.rm = TRUE) +
    geom_point(aes(y = means), shape = 8, size = 4, stroke = 1, color = "yellow", na.rm = TRUE)
  )
```

![](tutorial_stats_files/figure-html/plot_RORB_median-1.png)

As can be seen, we have more-or-less the same distributions as the first
MCMC walk, except now the estimates (yellow asterisks) fall exactly at
the median, by design. Note also that without the outlier of the L-BFGS
fit, the significance levels are different.

## Bootstraps

Given the above issues with MCMC walks, it is usually preferable to
perform hypothesis testing with bootstrap resamples. Using bootstrapping
to do the resampling ensures that the samples come from a fit that’s at
least as good as the fit found by L-BFGS optimization, because each
bootstrap refits the model to a resample of the data using L-BFGS.

### Adjusting settings

Unlike MCMC walks, there aren’t any technical settings for
bootstrapping. The only options available are directly in the wisp
function: bootstraps.num sets the number of bootstrap resamples to
perform, max.fork sets the number of CPU cores to use in parallel for
performing the bootstraps, converged.resamples.only controls whether
only parameters from resamples with a converged fit are used for
statistical analysis, and use.median will also work with bootstrapping.

### Limitations

There are two important limitations to note about the bootstrapping
implemented by wispack. The first concerns parallelization. Wispack uses
process forking (via custom Rcpp code) to run fits of bootstrapped data
in parallel. Forking is only available on Unix-based systems such as Mac
and Linux. It’s not possible on Windows. A value for max.fork greater
than one on Windows will trigger a warning and the value will be
automatically reset to one.

The second limitation is that the data supplied to wisp via the
count.data must be resamplable. For any row in the count data, a
resampled value for count is chosen from the set of rows with matching
values for the variables bin, context, species, ran, as well as any
other variables specified in the fixedeffects argument of variables
input. Hence, if there is only one observation for a given combination
of modeling variables, bootstrapping will not be possible. From a
mathematical point of view, the nature of these observations is
irrelevant; however, a typical application would be for each row to
represent a cell or sub-bin spatial region, with multiple observations
per variable combination coming from multiple cells or sub-bins.

### Comparison with MCMC

Beyond the comparisons already made, wispack provides plot with type =
“MCMC.bs.comparison” for visualizing autocorrelation and normality in
the resampled parameters.

``` r

bs_comp_plots <- plot(
  model,
  type        = "MCMC.bs.comparison",
  print.plots = FALSE,
  verbose     = FALSE
)
```

plot with type = “MCMC.bs.comparison” returns three plots in a list,
labeled plot_sample_correlations, plot_comparison_Shapiro, and
plot_comparison_density. The first plot shows next-step autocorrelation
for both MCMC walks and bootstrap resamples. The plot shows density of
autocorrelation values over the population of resampled model
parameters. As expected from plots of the MCMC walks, there are a high
number of parameters with autocorrelation \>0.5. In contrast, the
bootstrap resamples show essentially zero autocorrelation.

``` r

print(
  bs_comp_plots$plot_sample_correlations + 
    theme(plot.title = element_text(hjust = 0.5, size = model$plot.settings$title_size*0.75))
)
```

![](tutorial_stats_files/figure-html/plot_autocorrelation-1.png)

Another important consideration is the distribution of the resampled
parameter values. The plots of the age effect show this distribution
(for each parameter separately) as a violin plot. From these it’s clear
that the bootstrap resamples are more normal than the MCMC walk
resamples. We can get a more complete picture by looking at the
distribution of Shapiro-Wilk normality test p-values across all
parameters, which is the second plot provided by plot with type =
“MCMC.bs.comparison”. As seen in the plot, the two resampling methods
produce mirror results: MCMC walks produce many parameter distributions
with low p-values (i.e., non-normal distributions), while bootstrap
resamples produce many parameter distributions with high p-values (i.e.,
normal distributions).

``` r

print(
  bs_comp_plots$plot_comparison_Shapiro +
    theme(plot.title = element_text(hjust = 0.5, size = model$plot.settings$title_size*0.75))
)
```

![](tutorial_stats_files/figure-html/plot_shapiro_wilk-1.png)

Finally, the third plot of plot with type = “MCMC.bs.comparison”
provides another look at the parameter distributions produced by each
method by plotting a few randomly chosen distributions:

``` r

print(
  bs_comp_plots$plot_comparison_density +
    theme(plot.title = element_text(hjust = 0.5, size = model$plot.settings$title_size*0.75))
)
```

![](tutorial_stats_files/figure-html/plot_random_parameter_distributions-1.png)

A natural question to ask concerns the false-positive rate,
false-discovery rate, and power of the bootstrap-based hypothesis
testing. This question is addressed in the [benchmarking
tutorial](https://michaelbarkasi.github.io/wispack/articles/tutorial_benchmarks.md).

[^1]: An earlier version of the comparison between MCMC and bootstrap
    resampling, using v1.0 of wispack, is provided in the original
    [preprint](https://doi.org/10.1101/2025.06.11.659209). It shows
    essentially the same thing, albeit with slightly different
    specifics.
