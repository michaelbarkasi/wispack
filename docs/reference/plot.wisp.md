# Plot a fitted wisp model

S3 method for [`plot`](https://rdrr.io/r/graphics/plot.default.html) on
objects returned by
[`wisp`](https://michaelbarkasi.github.io/wispack/reference/wisp.md)
(class `"wisp"`). Pick which plot to make with `type`. (This replaces
the pre-2.6.0 API, where each plot had its own dotted, `plot.*`-named
function; see `vignette("release_notes", package = "wispack")` for the
old-name to `type` mapping.)

## Usage

``` r
# S3 method for class 'wisp'
plot(
  x,
  type = "ratecount",
  print.plots = TRUE,
  verbose = TRUE,
  species = "all",
  decompose = FALSE,
  ...,
  plot_title = NULL,
  x_label = NULL,
  y_label = NULL,
  colors = NULL,
  title_size = NULL,
  axis_size = NULL,
  legend_size = NULL,
  label_size = NULL,
  count_size = NULL,
  count_jitter = NULL,
  log.scale = NULL,
  CI_style = NULL,
  dim.boundaries = NULL,
  y.lim = NULL,
  splitting_factor = NULL,
  splitting_factor_colors = NULL,
  count.alpha.none = NULL,
  count.alpha.ran = NULL,
  pred.alpha.none = NULL,
  pred.alpha.ran = NULL
)
```

## Arguments

- x:

  List, output of the
  [`wisp`](https://michaelbarkasi.github.io/wispack/reference/wisp.md)
  function (an object of class `"wisp"`).

- type:

  Character string, which plot to make. Defaults to `"ratecount"`. One
  of:

  - `"ratecount"`: plot the fitted model and observed data (counts)
    together for visual comparison, optionally with independent block
    boundaries. Set `decompose = TRUE` to instead plot the individual
    pieces of this plot, for a single species, separately. See the
    "ratecount" section below for its extra arguments.

  - `"timeseries"`: plot timeseries effects, separated by a splitting
    factor (e.g., hemisphere). See the "timeseries" section below.

  - `"parameters"`: violin (or bar) plots of the fitted wisp parameters,
    including confidence intervals if available. See the "parameters"
    section below.

  - `"effect.dist"`: histograms of the fitted parameters. See the
    "effect.dist" section below.

  - `"species.summary"`: rate-count, residual, and parameter plots for
    one species level, combined on one plot. See the "species.summary"
    section below.

  - `"MCMC.walks"`: sampling of random walks and negative log likelihood
    from MCMC simulations. See the "MCMC.walks" section below.

  - `"MCMC.bs.comparison"`: visually compare normality and
    autocorrelation of bootstrap and MCMC parameter estimates. See the
    "MCMC.bs.comparison" section below.

- print.plots:

  Logical, defaults to TRUE. If TRUE, prints the plot(s) to the current
  graphics device; if FALSE, only returns them (without printing). Has
  no effect for `type = "species.summary"`, which always prints its
  combined plot (see the "species.summary" section below).

- verbose:

  Logical, defaults to TRUE. If TRUE, prints updates about the plotting
  process.

- species:

  Character vector, or the string `"all"` (the default), giving which
  species level(s) to include. Only used by
  `type %in% c("ratecount", "timeseries", "parameters", "species.summary")`;
  passing a non-default `species` for any other `type` raises a warning
  and is otherwise ignored. When `decompose = TRUE`, `species` must be
  exactly one species level (i.e. not `"all"`, and not a multi-element
  vector), or a clear error is raised.

- decompose:

  Logical, defaults to FALSE. Only meaningful when `type = "ratecount"`;
  if TRUE, plots the individual pieces of the rate-count plot (data
  points only, fit lines only, and data points plus fit lines for
  individual random levels) for a single species separately, instead of
  the ordinary combined rate-count plot. This replaces the pre-2.6.0
  `type = "decomposition"` (see
  `vignette("release_notes", package = "wispack")`). Setting
  `decompose = TRUE` for any other `type` is an error.

- ...:

  Arguments specific to the plot selected by `type`; see the sections
  below. An argument the selected `type` does not take is an error.

- plot_title, x_label, y_label:

  Character, text to use in place of the built-in plot title and axis
  labels: a single string, or a vector named by plot. See the "Titles
  and axis labels" section. Not used by `type = "species.summary"`.

- colors:

  Named list of character vectors (or, as a shorthand, one character
  vector) giving the colors of the plotted data. See the "Colors"
  section.

- title_size, axis_size, legend_size:

  Numeric, text sizes (in points) of the plot title, of the axis titles
  and tick labels, and of the legend.

- label_size:

  Numeric, size of the text labelling dimension boundaries, in the
  millimeter units of
  [`geom_label`](https://ggplot2.tidyverse.org/reference/geom_text.html).
  If NA, it follows `axis_size`.

- count_size, count_jitter:

  Numeric, size of the points showing observed counts in rate-count
  plots, and the width of the horizontal jitter applied to them.

- log.scale:

  Logical, if TRUE, plots rates and counts on a log scale; if FALSE,
  plots raw rates and counts. Used by rate-count and time-series plots.

- CI_style:

  Logical, if TRUE, rate-count plots show predicted lines with
  confidence-interval shading; if FALSE, predicted lines for each random
  level together with the observed counts. Has no effect when
  `decompose = TRUE`.

- dim.boundaries:

  Numeric vector, independent block boundaries to mark on rate-count
  plots with vertical lines; if it is named, the names label the lines.
  NULL for none.

- y.lim:

  Numeric vector of length 2, limits for the y-axis of rate-count plots.
  If NULL, the limits are automatic.

- splitting_factor:

  Character string, the name of the fixed effect by which to split
  time-series plots. If NULL, the first non-timeseries fixed effect is
  used. If "none", will not split.

- splitting_factor_colors:

  Numeric vector of two hues (0 to 360), one for each level of the
  splitting factor, from which the default treatment and block colors
  are made.

- count.alpha.none, count.alpha.ran:

  Numeric, transparency of the count points of rate-count plots, for the
  random level "none" and for the other random levels. Have no effect
  when `decompose = TRUE`.

- pred.alpha.none, pred.alpha.ran:

  Numeric, transparency of the predicted lines of rate-count plots, for
  the random level "none" and for the other random levels. Have no
  effect when `decompose = TRUE`.

## Value

The return value depends on `type`; see the sections below. Most types
return a named list of ggplot objects, except
`type = "species.summary"`, which returns nothing (plots are printed to
the current graphics device) and `type = "MCMC.walks"` and
`type = "MCMC.bs.comparison"`, which return `NULL` if the model lacks
the samples they need.

## Appearance settings

The arguments after `...` control how plots look. Each has the same name
as an element of the `plot.settings` argument of
[`wisp`](https://michaelbarkasi.github.io/wispack/reference/wisp.md),
and each defaults to the value the model was fitted with
(`x$plot.settings`), so re-plotting a model reuses its own settings
unless they are overridden here. Every element of `plot.settings` can be
given here, and every appearance argument here can be set in
`plot.settings`. Because they come after `...`, they must be named in
full.

The one exception is `print.plots`: `plot.settings$print.plots` only
controls the preview plots printed during the fit, while this function's
own `print.plots` defaults to `TRUE` regardless.

A setting that a given `type` does not use is ignored, with a warning if
it was given in the call. Models fitted before version 2.7.1 store
`dim.boundaries` under its older name, `dim.bounds`; both names are
still accepted, here and in `plot.settings`.

## Titles and axis labels

`plot_title`, `x_label` and `y_label` replace the built-in text. A call
usually returns several plots. A single string is put on every plot of
the call; a character vector named by plot (the names of the returned
list) sets them one by one, leaving the plots it does not name as they
are:

    p <- plot(model, type = "ratecount", print.plots = FALSE)
    names(p)
    plot(model, type = "ratecount", plot_title = c(plot_all = "All genes"), x_label = "Cortical depth (bin)")

## Colors

`colors` sets the colors of the plotted data (lines, points, ribbons and
bars), not of the plot background or text. It is a named list saying
what to color, with one color per level of that thing:

- `treatment`: the treatment levels of rate-count plots
  (`x$treatment$names`), one color each.

- `species`: the species levels, in the reference-level rate-count plot.

- `block`: the lines of time-series plots, which are blocks, or blocks
  within each level of the splitting factor (named as in the plot's
  legend, e.g. `"Block 1, left"`).

- `parameter`: parameter plots, by kind of parameter: `rate`, `point`
  (transition points) and `slope`.

- `method`: `MCMC` and `Bootstrap`, in the MCMC-bootstrap comparison
  plots.

- `walks`: colors to interpolate between for the parameter walks of the
  MCMC walk plots (any number).

- `nll`: `neg.loglik` and `penalized`, in the MCMC
  negative-log-likelihood plot.

- `histogram`: the single fill color of the effect-distribution
  histograms.

- `boundary`: the single color of the dimension-boundary lines.

Each element is a character vector of colors. If it is named, the names
are matched to the levels and the levels it leaves out keep their
default colors; if it is unnamed, it must give one color per level, in
order. For example,
`colors = list(treatment = c(ref = "black", right = "firebrick"), boundary = "gray50")`.
As a shorthand, a plain character vector is taken as the colors of the
main group of the plot being made: `treatment` for rate-count plots,
`block` for time series, `parameter` for parameter plots, `histogram`
for effect distributions, `walks` for MCMC walks and `method` for the
MCMC-bootstrap comparison. In `plot.settings`, where the colors are read
by every plot type, use the list form. The hues of the default treatment
and block colors can also be moved with `splitting_factor_colors`.

## ratecount

Takes wisp model results (a fitted line) and observed data (counts) and
plots them together for visual comparison. Can also include independent
block boundaries for comparison if provided. With `decompose = TRUE`,
instead returns the individual pieces of this plot (data points only,
fit lines only, and data points plus fit lines for individual random
levels) for a single species, plotted separately.

- `rans.to.print` Character vector, list of random levels to include on
  each species plot. If c(), all random levels are included. Not
  accepted when `decompose = TRUE`.

Returns a list of ggplot objects for rate-count plots (or, with
`decompose = TRUE`, for the decomposed rate-count plots).

## timeseries

Plots timeseries effects from wisp results, separated by a splitting
factor (e.g., hemisphere).

- `tertiary_effects` Character vector, or NULL (default). Any fixed
  effects besides `timeseries` and the splitting factor are pruned down
  to a single level before rates are reconstructed (otherwise treatments
  belonging to different levels of those extra fixed effects would be
  mixed together). If NULL, each such fixed effect is pruned down to its
  reference level. Otherwise, for each additional fixed effect, if one
  of the levels named in `tertiary_effects` matches one of its levels,
  that level is used instead of the reference level.

Returns a list of ggplot objects for timeseries plots.

## parameters

Makes nicely formatted violin (or bar) plots of the fitted wisp
parameters, including confidence intervals if stat information is
available.

- `violin` Logical, if TRUE (default), plots violin plots for each
  parameter; if FALSE, uses bar plots.

- `species.classes` List, a list of character vectors specifying which
  species levels to include together in plots. If NULL, all species
  levels are plotted separately.

- `mc_type` Character string, type of model component to plot ("rate",
  "tpoint", "tslope"). If NULL, all model components are plotted.

Returns a list of ggplot objects for parameter plots.

## effect.dist

Makes nicely formatted histograms of fitted parameters from wisp
results. Has no `species` argument; `species` is ignored (with a
warning) if set to a non-default value for this type. Returns a list of
ggplot objects containing histograms of fitted parameters.

## species.summary

Summarizes all important information (rate-count, residual, and
parameter plots) for one or more individual species levels, each on one
combined plot. Note that
[`wisp()`](https://michaelbarkasi.github.io/wispack/reference/wisp.md)
does not store built plot objects on its return value, so this always
rebuilds the rate-count, residual, and parameter plots it needs fresh
from `x`. Unlike every other `type`, this one always prints its combined
plots to the current graphics device; `print.plots` has no effect here,
and neither do `plot_title`, `x_label` and `y_label`.

- `contexts` Character vector, optional, specifies which context levels
  to summarize. Defaults to all.

Returns nothing; plots are printed to the current graphics device.

## MCMC.walks

Makes nicely formatted plots of the random walks and (normalized)
negative log likelihood sampled during MCMC simulation. Returns `NULL`
early if the model has no MCMC sampling (i.e. `x$sample.params.MCMC` is
empty/NULL). Has no `species` argument; `species` is ignored (with a
warning) if set to a non-default value for this type.

- `low_samples` Integer, number of low-value parameters to plot.
  Defaults to 10.

Returns a list of ggplot objects containing plots of walks for low-value
parameters, high-value parameters, and normalized negative log
likelihood (or `NULL`, see above).

## MCMC.bs.comparison

Allows for visual comparison of the parameter estimates from
bootstrapping vs MCMC simulation. Shows density for ten representative
parameters from bootstrapping and MCMC walk, the distributions of
Shapiro-Wilk p-values for bootstrapping vs MCMC walks, and the density
of autocorrelation results for bootstrapping vs MCMC walks. Has no
`species` argument; `species` is ignored (with a warning) if set to a
non-default value for this type.

- `ran.seed` Integer, random seed for reproducibility. Defaults to 1234.
  If NULL, no seed set.

Returns a list of ggplot objects containing plots of representative
parameter distributions, Shapiro-Wilk normality test results, and
autocorrelation plots for bootstrap and MCMC parameter estimates.

## Examples

``` r
set.seed(1)
n_bins <- 20
bin <- sample(seq_len(n_bins), 400, replace = TRUE)
lambda <- rep(c(2, 8), each = n_bins / 2)
countdata <- data.frame(bin = bin, count = rpois(400, lambda[bin]))
model <- wisp(
  countdata,
  fit_only       = TRUE,
  model.settings = list(LRO_cost = "none"),
  plot.settings  = list(print.plots = FALSE),
  verbose        = FALSE
)
rc <- plot(model, type = "ratecount", print.plots = FALSE, verbose = FALSE)
names(rc)
#> [1] "plot_pred_context_context_fixEff_species"

# Change the text and its size, and the color of the fitted line
rc <- plot(
  model,
  type        = "ratecount",
  plot_title  = "Simulated counts",
  x_label     = "Position (bin)",
  y_label     = "Counts per bin",
  title_size  = 14,
  colors      = list(treatment = "steelblue"),
  print.plots = FALSE,
  verbose     = FALSE
)
```
