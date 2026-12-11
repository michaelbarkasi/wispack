# Release Notes

## Planned changes for future releases

- Experiment with extending the treatment knock-out (trtKO)
  functionality into a likelihood-ratio test for hypothesis testing.
  Update the tutorial on customizing statistical analyses, if needed.
- Autodetect fixed-effect type, e.g., fixed-effect columns of R type
  “character” or “factor” are treated as two-level categorical factors,
  and numeric columns are treated as discrete additive effects (e.g.,
  like a time series). Will need to update the RORB tutorial and any
  other tutorials which discuss time-series modeling.
- Ensure any columns flagged as a time series are also treated as
  fixed-effects.
- Add a check during the fit to see if any transition points can be
  replaced with a slope.
- Add variable check to the loading of plot.settings in wisp. Currently
  only runs check_list without doing a more substantive check. Compare
  with the more detailed checks of MCMC.settings.
- Allow MCMC.prior to be a vector of different prior distributions for
  each parameter. When completed, update the tutorial on customizing
  statistical analyses.
- Ensure nested loops for matrix operations have the major axis (column)
  on outside.
- Extracellular (out-of-soma) transcripts do not follow a Poisson
  distribution, and so any attempt to model them with wisp needs to
  account for this.

## Version 2.7.0 (December 11, 2026)

This release changes the laminar bins that cortical_coordinate_transform
assigns, so results built on it should be regenerated.

- Made cortical_coordinate_transform deterministic. Each hemisphere’s
  laminar curve was flattened by an nls fit to a random half of the
  leveling layer’s cells, and the plots drew random samples from all
  loaded cells. A mouse’s bins therefore depended on the random seed, on
  which other mice were loaded with it and in what order, and slightly
  on the machine. On 11 RNAscope mice, changing only the seed moved 45%
  of cells into a different bin, by up to 10 bins. Now:
  - The curve is a robust, deterministic fit to all of the layer’s
    cells: a quadratic fitted to the medians of equal-count bins along
    the columnar axis, so a few stray cells cannot bend it. As before,
    it is subtracted relative to its vertex (or, for a nearly straight
    layer, the layer’s median position).
  - Plots are thinned deterministically, and the function neither uses
    nor changes the random state.
  - Transformed coordinates are rounded to six decimal places before
    binning, so last-digit floating-point differences between machines
    cannot move cells across bin edges.
  - A mouse’s bins depend only on its own cells. Tests check that they
    are identical alone, with other mice, in any order, under any seed
    and after last-digit noise, and against a stored reference.
- Layer boundaries (layer.boundary.bins) are now a low quantile of each
  layer’s bins in each hemisphere, set by the new argument
  boundary_quantile (default 0.02), instead of the lowest bin, which one
  stray cell could move. boundary_quantile = 0 gives the previous
  definition. As before, boundaries only draw reference lines on plots
  and do not enter fits.
- Changed how the LRO change-point grid search handles failed grid
  points:
  - Feasibility warnings from individual points are no longer raised;
    the search warns only if every point fails.
  - A point fails if its fit does not converge (success code other than
    3, the test already used for bootstrap resamples) or ends with
    infeasible parameters. Failed points are no longer chosen unless
    every point fails.
  - LRO.grid.search.results gains the columns feasible_start and failed,
    and a verbose fit prints a one-line count of failed points.

## Version 2.6.6 (December 11, 2026)

- Fixed the layer boundaries returned by cortical_coordinate_transform
  (its layer.boundary.bins). Each boundary is the floor (lowest bin on
  the laminar axis) of a layer, meant to be averaged over the left and
  right hemispheres, but the average was written mean(minL, minR), which
  passes the right hemisphere’s floor to mean‘s trim argument. Every
  boundary was therefore the left hemisphere’s floor alone. Boundaries
  are now the average of the two hemispheres’ floors, rounded to a whole
  bin. A layer found in only one hemisphere takes that hemisphere’s
  floor (previously, a layer missing from the left hemisphere gave Inf,
  with a warning), and a layer found in neither hemisphere of a mouse is
  NA. Model fits were never affected: these boundaries only draw
  reference lines on plots (through plot.settings\$dim.bounds or
  dim.boundaries) and are not used in fitting. The layer boundaries used
  in the tutorials, and shipped in inst/extdata, come from manual CCFv3
  registration rather than from this function, so no tutorial output
  changed.
- Fixed compilation against RcppEigen 0.5 (Eigen 5), which removed
  Eigen::all: the one use is now Eigen::indexing::all, which works with
  both Eigen 3.4 and Eigen 5. Also fixed a crash that Eigen 5 would
  otherwise cause in every fit: Eigen 5’s setZero() clears a vector’s
  memory directly when it judges the element type safe to, which for
  Stan’s autodiff variables leaves null pointers. The one vector of
  autodiff variables that was zeroed this way is now set with
  setConstant() instead. Builds against either Eigen version give
  bit-identical fits.
- Updated a stale path to the ELLA source in the benchmarks tutorial’s
  Python setup chunk, which had stopped the tutorial from rendering.

## Version 2.6.5 (November 2, 2026)

- The win-builder submission that confirmed 2.6.4’s fix also surfaced a
  CRAN timing NOTE: run_attractor_sim_benchmarks’s example ran ~14s
  elapsed, over CRAN’s 10s-per-example check threshold. Wrapped the
  timed call in (skipped by default R CMD check, still exercised by
  CRAN’s own periodic extended checks) rather than shrinking the example
  further and risking the bootstrap convergence the example’s own
  comment already warns about.

## Version 2.6.4 (November 2, 2026)

- Fixed a Windows-only package-load failure caught by a second
  win-builder submission: after fixing 2.6.3’s compilation error,
  wispack.dll compiled and linked but then failed to load (“module not
  found”), because it’s linked against RcppParallel’s bundled TBB DLLs
  (-ltbb -ltbbmalloc, see src/Makevars.win) while RcppParallel was only
  ever declared in LinkingTo, never Imports – so R never loaded it (and
  the TBB DLLs it bundles) before loading wispack’s own compiled code.
  Added RcppParallel to Imports and imported one of its functions in
  NAMESPACE (never called directly – the import’s only purpose is the
  side effect of loading the namespace first), matching the same pattern
  already used for nloptr and the approach other Stan-ecosystem packages
  use for this exact issue.

## Version 2.6.3 (November 2, 2026)

- Fixed a Windows-only build failure (`src/Makevars.win`): the
  `StanHeaders:::CxxFlags(TRUE)`/`LdFlags(TRUE)` calls were missing the
  cat() wrapper that src/Makevars (Unix) already had, so Rscript.exe
  auto-printed the result with R’s default print() formatting (the
  leading \[1\] index marker included); that literal \[1\] token then
  reached g++ as a bogus linker-input argument, failing compilation on
  win-builder. Caught by a win-builder submission ahead of CRAN
  submission.
- CRAN-incoming-feasibility cleanup, also caught by that submission:
  quoted ‘WSPmm’ in the Title/Description fields (avoids a “possibly
  misspelled words” NOTE for the acronym); switched the lme4::lmer link
  in the README to the canonical CRAN URL form; and switched the nine
  tutorial links in the README from relative articles/tutorial\_\*.html
  paths (which don’t resolve inside the installed package, only on the
  pkgdown site) to their absolute
  [`https://michaelbarkasi.github.io/wispack/`](https://michaelbarkasi.github.io/wispack/)`…`
  URLs.
- Added README.Rmd/README_cache/README_files to .Rbuildignore (missed
  when README.md was converted to a generated file in 2.6.1), which had
  been bloating the CRAN tarball and triggering an extra “non-standard
  top-level files” flag.

## Version 2.6.2 (November 2, 2026)

- **Breaking change**: fixed a misspelled name in plot.wisp’s type =
  “MCMC.bs.comparison” return value – the list element
  plot_comparison_Shaprio is now plot_comparison_Shapiro (as in the
  Shapiro-Wilk normality test it plots). The typo was baked into the
  package itself, not just documentation: it was also the plot’s own
  title (“Shaprio-Wilk Normality Test…”) and x-axis label, both now
  corrected to “Shapiro-Wilk”. Any code accessing the old
  plot_comparison_Shaprio name needs to be updated to
  plot_comparison_Shapiro.
- Fixed several typos in the tutorials: “choosen” → “chosen”
  (model_attractor_simulation_wisp/benchmarks and statistics tutorials),
  “neglative” → “negative” (statistics tutorial), “psuedo”/“exibhiting”
  → “pseudo”/“exhibiting” (benchmarks tutorial), “predications” →
  “predictions” and “effets” → “effects” (plotting tutorial), and
  “synthethase” → “synthetase” (liver radial zonation tutorial, GLUL’s
  real name).
- Fixed a corrupted HTML tag in the multi-context tutorial (a dropped
  opening \< left a context reference rendering as literal markup
  instead of styled text).

## Version 2.6.1 (November 2, 2026)

- plot.wisp’s type argument now defaults to “ratecount”, so plot(model)
  no longer requires naming a type.
- Fixed plot.wisp silently ignoring the plot.settings a model was
  originally fit with when later re-plotting it: type = “ratecount” and
  type = “timeseries” now default their own log.scale, CI_style,
  dim.boundaries, count.alpha.ran/count.alpha.none,
  pred.alpha.ran/pred.alpha.none, and splitting_factor arguments to the
  model’s own plot.settings (as configured in the original wisp() call),
  rather than to a fixed value – matching how type = “species.summary”
  already behaved, and how every type’s cosmetic sizing/color settings
  already worked. These arguments can still be overridden on the plot()
  call itself. **Note:** a call that relied on the old behavior (a
  non-default plot.settings being ignored on manual re-plotting) will
  now see that setting applied by default; pass the argument explicitly
  to plot() to keep the old output.
- Fixed analyze_residuals’s description, which had been copy-pasted from
  an unrelated internal helper (pvalues.samples) and incorrectly claimed
  the function computes p-values from an empirical CDF; it does not – it
  computes and summarizes raw/log residuals by group. Also expanded its
  documented return value with the group and plot-naming structure.
- Expanded the wisp example, and the coef.wisp/confint.wisp
  documentation, to explain and demonstrate how to recover the original
  per-instance rate from a fitted Rt parameter (exponentiate, subtract
  one, divide by the mean number of data rows per bin – see the “Poisson
  processes and sigmoids” tutorial), and to distinguish it from the
  tslope/tpoint parameters (already on their natural scale) and the
  wfactor_rate/wfactor_slope/wfactor_point random-effect warping-factor
  parameters (present only when the random-effect factor has more than
  one level; a different kind of quantity from the like-named base
  parameters, not a rescaled version of one).
- README.md is now generated from a new README.Rmd (via
  devtools::build_readme()), carrying the same self-updating “date
  (vX.Y)” build stamp as the other articles, instead of a hand-typed
  string that had already drifted out of date.
- Fixed the peak-memory table under “Result 2” of the forking article,
  which was missing its 20-bootstraps/20-workers row – the data point
  the following paragraph’s “holding workers fixed at 20, doubling
  bootstraps from 20 to 40” comparison actually depends on.

## Version 2.6.0 (October 29, 2026)

- **Breaking API change**: the eight dotted plotting functions
  (plot.ratecount, plot.timeseries, plot.parameters, plot.effect.dist,
  plot.species.summary, plot.MCMC.walks, plot.decomposition,
  plot.MCMC.bs.comparison) have been removed. They looked like S3
  methods but never were one, since wisp() used to return a plain,
  unclassed list, so plot() could never dispatch to them; users had to
  call each by its full dotted name. wisp() now classes its return value
  “wisp”, and all plotting goes through one real, exported S3 method,
  plot.wisp, selected with a type argument. All other arguments to each
  old function are unchanged and are simply passed through …. The
  old-name to new-call mapping is:
  - plot.ratecount(model, …) → plot(model, type = “ratecount”, …)
  - plot.timeseries(model, …) → plot(model, type = “timeseries”, …)
  - plot.parameters(model, …) → plot(model, type = “parameters”, …)
  - plot.effect.dist(model, …) → plot(model, type = “effect.dist”, …)
  - plot.species.summary(model, …) → plot(model, type =
    “species.summary”, …)
  - plot.MCMC.walks(model, …) → plot(model, type = “MCMC.walks”, …)
  - plot.decomposition(model, …) → plot(model, type = “decomposition”,
    …)
  - plot.MCMC.bs.comparison(model, …) → plot(model, type =
    “MCMC.bs.comparison”, …)
- plot.wisp’s print.plots, verbose, and species arguments, previously
  only available by name on the underlying per-type functions (and so
  only reachable through …), are now named formals on plot.wisp itself:
  plot.wisp(x, type, print.plots = TRUE, verbose = TRUE, species =
  “all”, decompose = FALSE, …). Two of these are **breaking changes**:
  - print.plots now defaults to TRUE at the plot.wisp level (every
    underlying function’s own old default was FALSE). A call that relied
    on the old default to stay silent (e.g. in a script or
    non-interactive context) must now pass print.plots = FALSE
    explicitly to keep the old behavior.
  - species now defaults to the string “all” (translated internally to
    c()) rather than c() directly; this is purely a more readable public
    spelling of the same default and changes nothing about which species
    are plotted. species is only forwarded to type %in% c(“ratecount”,
    “timeseries”, “parameters”, “species.summary”) (the types whose
    underlying function actually has a species argument); passing a
    non-default species for any other type now raises a warning and is
    otherwise ignored, rather than erroring with “unused argument” or
    being silently (and confusingly) absorbed by ….
  - verbose defaults to TRUE, matching every underlying function’s own
    existing default, so this is not a behavior change.
- **Breaking API change**: type = “decomposition” has been removed as a
  standalone plot.wisp type and folded into type = “ratecount” as a
  display mode, selected with a new decompose argument. plot(model, type
  = “decomposition”, species = “X”, …) becomes plot(model, type =
  “ratecount”, species = “X”, decompose = TRUE, …). As before, decompose
  = TRUE requires species to resolve to exactly one species level (not
  “all”, not a multi-element vector), or a clear error is raised;
  setting decompose = TRUE for any type other than “ratecount” is also
  an error. Unlike the old standalone type, the decomposed rate-count
  plots now honor the dispatcher’s shared print.plots and verbose
  arguments, just like every other type.
- Added five new, real, dispatchable S3 methods for the “wisp” class,
  for the same reason plot.wisp was made a real S3 method in the
  breaking change above (plain exportPattern-based registration is not
  reliably found by dispatch once colorspace, a Depends: of this
  package, turns a base generic into an S4 generic for the session – so
  each of these also carries an explicit @method roxygen tag and an
  explicit S3method() NAMESPACE entry):
  - print.wisp(x, …): terse console digest of a fitted model (parameter
    count, grouping levels, resampling method/counts, and a stats
    summary).
  - summary.wisp(object, …) / print.summary.wisp(x, …): summary()
    returns an object of class “summary.wisp” wrapping
    objectstatsparameters plus model-size/fit-setting context; print()
    formats it for console display.
  - residuals.wisp(object, type = c(“raw”, “log”), …): returns the
    residual summary statistics (by group) computed during the fit, for
    either raw residuals or log-residuals.
  - coef.wisp(object, …): returns the fitted parameter estimates as a
    plain named numeric vector, per the usual R coef() convention.
  - confint.wisp(object, parm = NULL, level = 0.95, …): returns the
    already-computed confidence intervals (stored at whatever alpha was
    used when sample_stats last ran, default 95%) directly when level =
    0.95; for any other level, transparently re-runs sample_stats
    (cheaply – it only re-quantiles the already-stored resampled
    parameters, without refitting) to recompute at the requested level.
  - All five give a clear, specific error (or message) rather than a
    cryptic one when called on a model fit with fit_only = TRUE (i.e. no
    statistical analysis was ever run).
- Renamed the two exported warping/sigmoid math utilities wisp.warp and
  wisp.sigmoid to wisp_warp and wisp_sigmoid (dot to underscore). This
  is a pure rename with no change to arguments or behavior; it removes
  the last two function names in the package that looked like (but never
  were) S3 methods for a wisp generic (wisp() is the model-fitting
  function itself, not a generic, and never will be one).

## Version 2.5.1 (October 3, 2026)

- Updated .Rbuildignore.

## Version 2.5 (October 3, 2026)

- Improved time series parsing.
- Updated time series plots to allow for tertiary effects.

## Version 2.4 (July 3, 2026)

- Part 2 of a major code refactor/optimization.
- Finished refactoring wspc object class and its initialization method
  into a more organized structure.
- Fixed issue in extrapolate_none.
- Added option to level preprocessing coordinate transform (the
  cortical_coordinate_transform function) based on different layers.
- Updated Roxygen2 descriptions for user-facing R functions.
- Checked all tutorials to ensure they work with current version and
  removed auto-dating, so their current working version is properly
  documented. Included footnotes on saved and pre-processed code chunks.
- Substantial code cleaning.

## Version 2.3 (June 16, 2026)

- Part 1 of a major code refactor/optimization.
- Improved algorithm in check_parameter_feasibility for finding nearby
  feasible initial parameters.
- Improved placement of check_parameter_feasibility within the various
  fit, MCMC, and bootstrap pipelines.
- Converted several large-signature stand-alone functions into wspc
  methods: compute_gamma_dispersion, make_extrapolation_pool,
  find_count_log_means, estimate_change_points, and
  estimate_initial_parameters.
- Simplified parameter vector handling.
- Wrote checks into tutorials, to ensure code changes do not change
  results.
- Replaced some R Lists with std::vector.
- Improved weight-matrix construction.
- Replaced pcg with std rng, to ease licensing issues.
- Removed stan variables from wspc objects.
- Replaced R-style masking with numeric indexing for summed count data.
- Added print.settings argument splitting_factor_colors to wisp to allow
  users to specify colors for the splitting factor in ratecount and
  timeseries plots.
- Performed extensive optimization of the code, leading to a x2 or x3
  speedup in running wisp.
- Documentation updated, but not yet rebuilt.

## Version 2.2 (June 5, 2026)

- Added model.settings argument max_bin to wisp which allows users to
  specify the largest bin number. If left at zero, the function will
  infer the maximum bin number from the count data.
- Aligned matrix nested loops to major axis (column) to improve
  computational efficiency.
- Updated plot.decomposition to allow for multiple contexts.
- Fixed plot.timeseries to plot single-block species.
- Added LRO parameter grid search option. (Very effective!)
- Updated preprocessing functions for making count data.
- Fixed batch size for forking.

## Version 2.1 (March 1, 2026)

- Added model.settings argument trtKO to wisp which enables excluding
  treatments to run reduced models.
- Replaced corrupted data file “corticallaminar_model.rds” with working
  version (hopefully for the last time!).
- Fixed memory leak related to CI computation.

## Version 2.0 (Feb 19, 2026)

- Release attached to NAR resubmission.
- Redesigned plots.
- Added attractor simulation functionality and benchmarking.
- Includes first-draft versions of package tutorials.
- Note that the package data file “corticallaminar_model.rds” was
  corrupted and should be pulled from the latest version or latest
  commit on the main branch.

## Version 1.1

- Added discrete time-series modeling functionality (the timeseries
  variable option) and plotting (the function plot.timeseries).
- Ensured code would robustly run for any data including at least count
  and bin columns, without need for context, species, ran, or
  fixed-effect variables.
- Added explicit fit_only option to wisp to avoid running any parameter
  estimation (MCMC or bootstrapping).

## Version 1.0

- Initial public release of wispack, as used in [this
  preprint](https://doi.org/10.1101/2025.06.11.659209).
- Defines the wisp function for implementing wisps.
- Introduces one-dimensional warped sigmoidal Poisson-process
  mixed-effect modeling (one-dimensional wisps) for testing for
  functional spatial effects in spatial transcriptomics data.
