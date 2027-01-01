
#' @useDynLib wispack, .registration = TRUE
#' @import Rcpp
#' @import methods
NULL

.onLoad <- function(libname, pkgname) {
  Rcpp::loadModule("wspc", TRUE)
  loadNamespace("colorspace")
  loadNamespace("nloptr") # ensures its registered NLopt C routines are resolvable via R_GetCCallable
}

# Main function for generating WSPmm model #############################################################################

#' Fit wisp to count data
#'
#' This function takes a data frame of wisp variables (as columns) and fits a wisp model to it. Statistical analyses and plots are generated from the fitted model.
#'
#' @param count.data Data.frame, data to be modeled, with columns for model variables (count, bin, context, species, ran, fixedeffects), or equivalent variables as specified in the \code{variables} argument.
#' @param variables List, names of the columns in \code{count.data} that correspond to the model variables. The list should contain only (but not necessarily all) named elements: \code{count}, \code{bin}, \code{context}, \code{species}, \code{ran}, \code{timeseries}, and \code{fixedeffects}.
#' @param fit_only Logical, if TRUE, only fits the model to the full data set using L-BFGS and returns the fitted model without running resampling (MCMC or bootstrapping); if FALSE, runs MCMC and/or bootstrapping to estimate parameter uncertainty.
#' @param use.median Logical, if TRUE, the median of the resamples is used as the final parameter estimates; if FALSE, the fit by L-BFGS on the full, original data is used.
#' @param bootstraps.num Integer, number of bootstrap resamples to perform. If 0, only MCMC is run.
#' @param converged.resamples.only Logical, if TRUE, only resamples with a converged fit are used for statistical analysis; if FALSE, all resamples are used. Applies only to bootstraps. 
#' @param max.fork Integer, maximum number of parallel processes to use for bootstrapping. Applies only on Mac and Linux. Must be 1 for windows.
#' @param verbose Logical, if TRUE, prints information during the fitting process.
#' @param model.settings List, settings for the C++ model, including: \itemize{
#'    \item \code{buffer_factor} = 0.05: The minimum distance between t-points must be this proportion of \code{max_bin}.
#'    \item \code{ctol} = 1e-6: Convergence tolerance for L-BFGS.
#'    \item \code{max_penalty_at_distance_factor} = 0.01: Maximum penalty applied to negative log-likelihood when at a non-trivial distance from parameter bounds.
#'    \item \code{LRO_cost} = "AIC": Character string giving cost function to use when evaluating likelihood-ratio outlier (LRO) parameters for testing for expression-rate transition points in the data ("AIC", "BIC", "NLL"; anything else defaults to the hand-specified LROcutoff and LROwindow_factor).
#'    \item \code{LROcutoff} = 2.0: Cutoff used in the \code{LROcp_find} function, a multiple of standard deviation. Specifically, each point is evaluated as the ratio of the likelihood of the data on a model with a transition point to the likelihood of the data on a model without a change point. A point is taken to be a transition point only if this ratio is more than this number of standard deviations above the mean across all points.  
#'    \item \code{LROwindow_factor} = 1.25: controls size of window used in \code{LROcp_find} algorithm (window = LROwindow_factor X bin_num X buffer_factor)
#'    \item \code{rise_threshold_factor} = 0.8: Amount of detected rise as fraction of total required to end run when making initial estimates of transition-point slopes. 
#'    \item \code{max_evals} = 1000: Maximum number of evaluations for optimization, when using L-BFGS. 
#'    \item \code{rng_seed} = 42: Seed for random number generator used internal to C++.
#'    \item \code{warp_precision} = 1e-7: Decimal precision to retain when selecting really big number as pseudo infinity for unbound warping.
#'    \item \code{round_none} = TRUE: Logical specifying whether to round extrapolated counts for "none" (no random effect) to nearest integer. 
#'    \item \code{trtKO} = c("none"): List of effect names to remove from the model, e.g., model without the Factor1 x Factor2 interaction. Must match one of the treatment levels of the full model. 
#'    \item \code{max_bin} = 0.0: Largest bin number; if left zero, will infer from count data
#'    }
#' @param MCMC.settings List, settings for the MCMC simulation, including: \itemize{
#'    \item \code{MCMC.burnin} = 1e2: Number of random-walk steps to take to find the optimal parameters. If zero, will start the walk from the L-BFGS parameters.
#'    \item \code{MCMC.steps} = 1e3: Number of random-walk steps to take when resampling parameters. 
#'    \item \code{MCMC.step.size} = 0.5: Standard deviation of the normal distribution controlling random-walk step size. 
#'    \item \code{MCMC.prior} = 1.0: Prior to compute the Bayesian update controlling step acceptance. 
#'    \item \code{MCMC.neighbor.filter} = 1: Will only save every this-many steps as a resample. 
#'    }
#' @param plot.settings List, settings for how plots look. They control the preview plots printed during this fit,
#'   and (all but \code{print.plots}) are stored on the returned model as the defaults for \code{\link{plot.wisp}}
#'   (e.g. \code{plot(model, type = "ratecount")}) when re-plotting it later. Every setting here is also an argument
#'   of \code{\link{plot.wisp}}, under the same name and with the same meaning, so any of them can be overridden for a
#'   single plot. Settings: \itemize{
#'    \item \code{print.plots} = TRUE: Logical indicating whether to print plots as they are produced during the model fit. 
#'    \item \code{dim.boundaries} = NULL: Vector of bins; if non-empty, rate-count plots will plot vertical dot-dashed lines at these coordinates to indicate a prior-known boundary along the spatial dimension, labelled with the vector's names if it has any. Note that these values are not used in any way during the model fit itself. (Before version 2.7.1 this setting was named \code{dim.bounds}; that name is still accepted, and the returned model's \code{plot.settings} carries the value under both names.)
#'    \item \code{log.scale} = FALSE: Logical indicating whether plots should show the log of expression-rate values (plus 1). 
#'    \item \code{splitting_factor} = NULL: Name of a fixed-effect factor. Must be either empty or length 1. If provided, rate-count and time-series plots will determine the color hue of treatment levels by the value of this fixed-effect in that level. Within splitting factor levels, the other fixed-effect factor level determines color brightness. Note that this splitting-factor color scheme only has an effect if there are exactly two fixed-effect levels (one of which can be a time series, but the splitting factor itself cannot be a time series). 
#'    \item \code{CI_style} = TRUE: Logical indicating whether rate-count plots should show (TRUE:) predicted treatment-level expression rates free of individual effects plus shading showing 95% confidence invervals, or (FALSE:) observed data as points, plus fitted treatment-level expression rates for both individual samples and predictions free of individual effects. 
#'    \item \code{splitting_factor_colors} = c(120, 240): Vector of two numbers (range 0:360) giving the hue of each level of the splitting factor. 
#'    \item \code{colors} = NULL: Named list of colors for the plotted data, e.g. \code{list(treatment = c(ref = "black", right = "firebrick"))}, with one color per level of what is being colored. See the "Colors" section of \code{\link{plot.wisp}}.
#'    \item \code{plot_title}, \code{x_label}, \code{y_label} = NULL: Text to use in place of the built-in plot titles and axis labels; a single string (used on every plot), or a vector named by plot. See the "Titles and axis labels" section of \code{\link{plot.wisp}}.
#'    \item \code{y.lim} = NULL: Vector of two numbers giving the y-axis limits of rate-count plots; automatic if NULL.
#'    \item \code{title_size} = 20, \code{axis_size} = 12, \code{legend_size} = 10: Text sizes (in points) of plot titles, of axis titles and tick labels, and of legends.
#'    \item \code{label_size} = NA: Size of the text labelling dimension boundaries. If NA, it follows \code{axis_size}.
#'    \item \code{count_size} = 1.5: Size of the points showing observed counts. 
#'    \item \code{count_jitter} = 0.5: Scale of jitter to apply when plotting data for a given input. 
#'    \item \code{count.alpha.ran}, \code{count.alpha.none}, \code{pred.alpha.ran}, and \code{pred.alpha.none}: Controls for plot element alpha-levels. 
#'    }
#' @param ran.seed Integer, random seed for reproducibility. Used within R. If NULL, no seed is set. Default is 1234.
#' @return List giving the results of the fitted model, including: \itemize{
#'    \item \code{model.component.list}: Character vector \code{c("Rt", "tslope", "tpoint")} giving the main model components; always "Rt" = rate, "tslope" = transition-point slope, and "tpoint" = transition-point location.
#'    \item \code{count.data.summed}: Data frame of the fitted data. There is one row per combination of spatial bin, fixed effects, and random effects. Contains columns for \code{bin}, \code{count} (sum of spots with a given species label), \code{pred} (predicted rate), \code{count.log} log of the count, plus one, \code{pred.log} (log of predicted rate plus one), \code{context}, \code{species}, \code{ran} (random-effect level), and \code{treatment} (treatment level).
#'    \item \code{LRO.grid.search.results}: Matrix of grid-search results used to select the LRO change-point detection settings (one row per candidate \code{LROwindow_factor}/\code{LROcutoff} pair, with the resulting log-likelihood and AIC/BIC-style cost columns, the fit's \code{success_code}, \code{feasible_start} (1 if the starting parameters were or could be made feasible) and \code{failed} (1 if the fit did not converge, success code other than 3, or ended with infeasible parameters)). The lowest-cost point that did not fail is chosen. Failures at individual points are expected and are not reported as warnings; a warning is given only if every point fails, in which case the lowest-cost point is used anyway. Empty when \code{model.settings$LRO_cost = "none"}, since the grid search is then skipped.
#'    \item \code{fitted.parameters}: Vector of all fitted model parameters.
#'    \item \code{gamma.dispersion}: Matrix giving the estimated gamma dispersion of the gamma-convolved Poisson model.
#'    \item \code{param.names}: Names of the model parameters, matching the order of \code{fitted.parameters}.
#'    \item \code{fix}: List containing four elements: \code{names} (names of fixed-effect factors), \code{lvls} (list, each element the names of the levels of a fixed-effect factor), \code{treat.lvl} (as before, but excluding reference levels), and \code{ref.lvl} (as before, but containing only the reference-level).
#'    \item \code{treatment}: List with two elements: \code{names} (names of the treatment levels) and \code{components} (list, each element the names of the fixed-effect factor levels constituting that treatment level).
#'    \item \code{weight.matrix}: Matrix of weights for reconstructing treatment-level rates from the fitted model components; row \code{i} gives the weights needed to compute treatment \code{i}.
#'    \item \code{grouping.variables}: List containing character vectors \code{context.lvls}, \code{species.lvls}, and \code{ran.lvls} holding, respectively, the grouping levels of the context, species, and random-effect grouping variabes.
#'    \item \code{param.idx0}: List containing zero-indexed index values for \code{fitted.parameters} for different combinations of treatment levels and grouping factors.
#'    \item \code{token.pool}: List of integer vectors, one per row of \code{count.data.summed}, giving the indices of the raw count tokens pooled into that row; used internally to resample bootstrap replicates.
#'    \item \code{settings}: A copy of the original model settings provided to the \code{wisp} function.
#'    \item \code{sample.params.type}: A character string, "bs" or "MCMC", specifies which type of resamples were used to compute stats.
#'    \item \code{sample.params.bs}: A data frame giving the resampled parameters from bootstrapping (if any).
#'    \item \code{sample.params.MCMC}: A data frame giving the resampled parameters from the MCMC resampling (if any).
#'    \item \code{diagnostics.bs}: Diagnostic information for each bootstrap resample.
#'    \item \code{diagnostics.MCMC}: Diagnostic information for each MCMC random-walk step (i.e., resample).
#'    \item \code{stats}: List containing a main data frame \code{parameters} with the results (p-values, estimate, confidence intervals, etc) of the statistical analysis of the model parameters, plus data frames holding model residuals.
#'    \item \code{plot.settings}: A copy of the (defaulted) plot settings provided to the \code{wisp} function; used by \code{\link{plot.wisp}} when re-plotting a fitted model. Note that \code{wisp()} does not store built plot objects in its return value (doing so for a large model could add gigabytes); call \code{plot(model, type = ...)} (e.g. \code{type = "ratecount"}, \code{"parameters"}, \code{"species.summary"}) to regenerate specific plots on demand from this returned list.
#'    \item \code{variables}: A copy of the resolved \code{variables} list (the column-name mapping actually used for the fit, after defaults were filled in).
#'    }
#' @examples
#' # A tiny synthetic count-data set with one obvious transition point: two
#' # spatial blocks of 10 bins each, with Poisson-process counts at rates 2 and 8.
#' set.seed(1)
#' n_bins <- 20
#' bin <- sample(seq_len(n_bins), 400, replace = TRUE)
#' lambda <- rep(c(2, 8), each = n_bins / 2)
#' countdata <- data.frame(bin = bin, count = rpois(400, lambda[bin]))
#'
#' # fit_only = TRUE skips MCMC/bootstrap resampling, so this fits in well under
#' # a second; see sample_stats() for estimating parameter uncertainty.
#' model <- wisp(
#'   countdata,
#'   fit_only       = TRUE,
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   verbose        = FALSE
#' )
#' model$fitted.parameters
#'
#' # The two rate ("Rt") parameters above (about 3.89 and 5.06) don't look like the
#' # true rates of 2 and 8 used to simulate the data. That's because wisp fits the
#' # log transform (plus one) of the *summed* count within each bin, not the
#' # per-row rate itself. To recover the original rates, exponentiate the fitted
#' # rate, subtract one, and divide by the mean number of data rows per bin within
#' # that block (see the "Poisson processes and sigmoids" tutorial for the full
#' # explanation):
#' tokens_per_bin <- tabulate(countdata$bin, nbins = n_bins)
#' for (block in 1:2) {
#'   bins           <- (block - 1) * 10 + seq_len(10)
#'   mean_tokens    <- mean(tokens_per_bin[bins])
#'   rate_param     <- model$fitted.parameters[block]
#'   recovered_rate <- (exp(rate_param) - 1) / mean_tokens
#'   cat("Block", block, "recovered rate:", round(recovered_rate, 3), "\n")
#' }
#' @export
wisp <- function(
    count.data, 
    variables                = list(), 
    fit_only                 = FALSE,
    use.median               = FALSE,
    bootstraps.num           = 0, 
    converged.resamples.only = TRUE,
    max.fork                 = 1,
    verbose                  = TRUE,
    model.settings           = list(),
    MCMC.settings            = list(),
    plot.settings            = list(),
    ran.seed                 = 1234
  ) {
   
    # Make reproducible
    if (!is.null(ran.seed)) set.seed(ran.seed)
    
    # Data checks and parsing ####
    
    # Helper function 
    check_list <- function(
      user_input,
      default_list
    ) {
      list_name <- deparse(substitute(user_input))
      default_list.names <- names(default_list)
      # ... check if variables are provided 
      if (length(user_input) > 0) {
        # ... check that provided input is a list with valid names
        if (!inherits(user_input, "list")) {
          stop(paste0(list_name, " must be a list"))
        } else if (is.null(names(user_input))) {
          stop(paste0(list_name, " must be a list with named elements"))
        } else if (!all(names(user_input) %in% default_list.names)) {
          stop(paste0(list_name, " can contain only the following elements: ", paste(default_list.names, collapse = ", ")))
        } else {
          # ... check that each element is of the correct type
          for (v in names(user_input)) {
            if (length(default_list[[v]]) > 0) {
              expected_type <- class(default_list[[v]]) 
              if (class(user_input[[v]]) != expected_type && !is.null(user_input[[v]])) {
                stop(paste0(list_name, "$", v, " must be of type ", expected_type))
              }
            }
          }
        }
      }
      return(default_list.names)
    }
    
    # Parse variable names
    # ... names of columns in count.data giving each model variable
    vars <- list( 
      count        = "count",
      bin          = "bin", 
      context      = "context", 
      species      = "species",
      ran          = "ran",
      timeseries   = "timeseries", 
      fixedeffects = c()
    )
    # ... check that provided variables is a list with valid names
    variables.names <- check_list(variables, vars)
    variables.names <- variables.names[variables.names != "fixedeffects" & variables.names != "timeseries"] 
    # ... load 
    for (v in names(variables)) {
      vars[[v]] <- variables[[v]]
    }
    
    # Relabel and rearrange data columns 
    # ... check that count.data is a dataframe
    if (!inherits(count.data, "data.frame")) {
      stop("count.data must be a data frame")
    }
    # ... check for context, species, and ran in data frame
    check_col <- function(c_name, var, dat) {
      coln <- colnames(dat)
      # if column name provided ...
      if (c_name %in% names(var)) {
        # ... but not in dataframe
        if (!(var[[c_name]] %in% coln)) {
          # ... then add column repping the provided name
          coln <- c(coln, var[[c_name]])
          dat  <- cbind(dat, rep(var[[c_name]], nrow(dat)))
        }
      } else { # if no column name provided ...
        # ... and the default name is not in dataframe
        if (!(c_name %in% coln)) {
          # ... then add the default as a column repping c_name
          coln <- c(coln, c_name)
          dat  <- cbind(dat, rep(c_name, nrow(dat)))
        }
      }
      colnames(dat) <- coln
      return(dat)
    }
    for (cn in c("context", "species", "ran")) {
      count.data <- check_col(cn, variables, count.data)
      old_names  <- colnames(count.data)
    }
    ordered_cols <- unlist(vars[variables.names])
    # ... check for count and bin columns
    if (!all(ordered_cols %in% old_names)) {
      stop(
        paste0(
          "Not all needed variable names found as column names in count.data, missing: ", 
          paste(ordered_cols[!(ordered_cols %in% old_names)], collapse = ", ")
        )
      )
    }
    # ... parse fixed effects
    if (length(vars$fixedeffects) == 0) {
      # ... extract fixed effect names (if any), if not given
      fe_cols <- !(old_names %in% ordered_cols)
      if (sum(fe_cols) > 0) {
        vars$fixedeffects <- old_names[fe_cols]
      } 
    } else {
      # ... if fixed effects name given, load
      fe_cols <- old_names %in% vars$fixedeffects
      if (!all(vars$fixedeffects %in% old_names)) {
        stop(
          paste0(
            "Not all fixed effect names found as column names in count.data, missing: ", 
            paste(vars$fixedeffects[!(vars$fixedeffects %in% old_names)], collapse = ", ")
          )
        )
      }
    } 
    
    # Update the time series column, if any
    timeseries_mask <- old_names == vars$timeseries
    # ... if timeseries is null, mask has length zero and nothing will happen on next line
    old_names[timeseries_mask] <- "timeseries"
    # Update count data 
    new_names      <- c(variables.names, old_names[fe_cols])
    data           <- cbind(count.data[,ordered_cols], count.data[,fe_cols])
    colnames(data) <- new_names
    # Ensure timeseries column is a plain numeric vector so C++ sorts levels numerically
    # (factors fail Rf_isNumeric and fall into lexicographic sort, e.g. "12" < "7")
    if ("timeseries" %in% colnames(data)) {
      ts_vals <- suppressWarnings(as.numeric(as.character(data[["timeseries"]])))
      if (any(is.na(ts_vals))) {
        stop(
          "Timeseries column contains non-numeric values; all time points must be numeric. ",
          "Non-parseable values: ",
          paste(unique(as.character(data[["timeseries"]])[is.na(ts_vals)]), collapse = ", ")
        )
      }
      data[["timeseries"]] <- ts_vals
    }
    
    # Parse model settings 
    # ... define default values
    sets <- list(
      buffer_factor                  = 0.05,                       
      ctol                           = 1e-6,                                
      max_penalty_at_distance_factor = 0.01,      
      LRO_cost                       = "AIC",                           
      LROcutoff                      = 2.0,                            
      LROwindow_factor               = 1.25,                    
      rise_threshold_factor          = 0.8,                
      max_evals                      = 1000,                           
      rng_seed                       = 42,                              
      warp_precision                 = 1e-7,                      
      round_none                     = TRUE,                          
      trtKO                          = c("none"),                          
      max_bin                        = 0.0                               
    )
    # ... check that provided model.settings is a list with valid names
    model.settings.names <- check_list(model.settings, sets)
    # ... check and load values
    for (s in names(model.settings)) {
      ms <- model.settings[[s]]
      if (!(s == "round_none" || s == "trtKO" || s == "max_bin")) {
        if (!(ms > 0)) {
          stop("All model.settings values must be positive numbers, except for 'round_none', 'trtKO', and 'max_bin'")
        }
      } else if (s == "buffer_factor" && !(ms < 1)) {
        stop("model.settings$buffer_factor must be a number between 0 and 1")
      } 
      if (s == "max_evals" || s == "rng_seed") {
        ms <- as.integer(ms)
      }
      if (
        s == "ctol" || 
        s == "max_penalty_at_distance_factor" || 
        s == "rise_threshold_factor" || 
        s == "warp_precision") {
        if (ms > 1) {
          warning(paste0("model.settings$", s, " should be a number less than 1"))
        }
      }
      if (s == "trtKO") {
        if (!inherits(ms, "character")) {
          stop("model.settings$trtKO must be a character vector of treatment names to knock out for the model fit")
        }
      }
      # ... load value 
      sets[[s]] <- ms
    }
    
    # Add inf_warp 
    sets$inf_warp <- sets$warp_precision / .Machine$double.eps
    
    # Parse plot settings 
    # ... the same names, with the same meanings, are the appearance arguments of plot.wisp()
    plotset       <- .wisp_plot_defaults()
    plot.settings <- .wisp_alias_settings(plot.settings)
    # ... check that provided plot.settings is a list with valid names 
    plot.settings.names <- check_list(plot.settings, plotset)
    # ... check and load values 
    plotset <- .wisp_merge_settings(plotset, plot.settings)
    # ... keep the name dim.boundaries had before 2.7.1 readable on the returned model
    plotset["dim.bounds"] <- plotset["dim.boundaries"]
    # ... the preview plots made during the fit: built only to be printed (if print.plots), not stored on the
    #     returned model; call plot(model, type = ...) on the fitted model to make them again
    preview <- function(type) {
      .wisp_plot(results, type, plotset, print.plots = plotset$print.plots, verbose = verbose)
    }
    
    # Parse MCMC settings
    MCMCset <- list(
      MCMC.burnin          = 1e2,
      MCMC.steps           = 1e3,
      MCMC.step.size       = 0.5,
      MCMC.prior           = 1.0, 
      MCMC.neighbor.filter = 1
    )
    if (!fit_only) {
      
      # Confirm forking is possible
      if (!(Sys.info()["sysname"] == "Darwin" || Sys.info()["sysname"] == "Linux")) {
        if (bootstraps.num > 0 && max.fork > 1) {
          if (verbose) .snk_report_progress("Forking not available on Windows, cannot bootstrap in parallel, setting max fork to 1")
          max.fork <- 1
        }
      } 
      
      # ... check that provided MCMC.settings is a list with valid names
      MCMC.settings.names <- check_list(MCMC.settings, MCMCset)
      # ... check and load values
      for (s in names(MCMC.settings)) {
        ms <- MCMC.settings[[s]]
        if (!(ms >= 0)) {
          stop("All MCMC.settings values must be >= 0")
        } else if (s == "MCMC.steps" && ms < 100 && ms > 0) {
          warning(paste0("MCMC.settings$", s, " should be at least 100"))
        } else if (s == "MCMC.step.size" && ms >= 2.0) {
          warning(paste0("Consider setting MCMC.settings$", s, " below 2.0"))
        } 
        # ... load value 
        MCMCset[[s]] <- ms
      }
      
      if (verbose) {
        .snk_report("Parsing data and settings for wisp model", initial_breaks = 1)
        .snk_horizontal_rule(reps = .snk_simple_break_reps,                end_breaks = 1)
        .snk_print_var_list("Model settings",      sets,     vert = TRUE, end_breaks = 1)
        .snk_print_var_list("Plot settings",       plotset[names(plotset) != "dim.bounds"], vert = TRUE, end_breaks = 1)
        .snk_print_var_list("MCMC settings",       MCMCset,  vert = TRUE, end_breaks = 1)
        .snk_print_var_list("Variable dictionary", vars,     vert = TRUE, end_breaks = 1)
        .snk_print_table("Parsed data",            data,                  end_breaks = 0)
      }
      
    } else {
      
      if (verbose) {
        .snk_report("Parsing data and settings for wisp model", initial_breaks = 1)
        .snk_horizontal_rule(reps = .snk_simple_break_reps,                end_breaks = 1)
        .snk_print_var_list("Model settings",      sets,     vert = TRUE, end_breaks = 1)
        .snk_print_var_list("Plot settings",       plotset[names(plotset) != "dim.bounds"], vert = TRUE, end_breaks = 1)
        .snk_print_var_list("Variable dictionary", vars,     vert = TRUE, end_breaks = 1)
        .snk_print_table("Parsed data",            data,                  end_breaks = 0)
      }
      
    }
    
    # Initialize cpp model ####
    if (verbose) {
      .snk_report("Initializing Cpp (wspc) model")
      .snk_horizontal_rule(reps = .snk_simple_break_reps, end_breaks = 1)
    }
    cpp_model <- new(wspc, data, sets, verbose)
    
    if (verbose) {
      .snk_report("Running LRO change-point detection and setting initial parameters", initial_breaks = 1)
      .snk_horizontal_rule(reps = .snk_simple_break_reps, end_breaks = 2)
    }
    
    # Search for best LRO parameters
    cpp_model$LRO_grid_search(verbose)
    
    # Find initial parameters using grid search results
    cpp_model$LRO_initial_param_ests(verbose, 0.0, 0.0)
    
    # Fit model to data ####
    
    if (fit_only) {
      
      if (verbose) {
        .snk_report("Fitting model to data", initial_breaks = 1)
        .snk_horizontal_rule(reps = .snk_simple_break_reps, end_breaks = 2)
      }
      
      # Fit model and grab results
      cpp_model$fit(verbose)
      results                    <- cpp_model$results()
      results[["plot.settings"]] <- plotset
      
      # Make rate plots (built only for their print.plots side effect; not stored on the
      # returned model -- call plot(model, type = "ratecount") directly on the fitted model to regenerate)
      preview("ratecount")

      # Make timeseries plots (same: side-effect only, not stored)
      if (any(timeseries_mask)) preview("timeseries")

    } else {

      # Estimate model parameters with MCMC or bootstrapping ####
      if (verbose) {
        .snk_report("Estimating model parameters", initial_breaks = 1)
        .snk_horizontal_rule(reps = .snk_simple_break_reps, end_breaks = 0)
      }
      
      # Run MCMC simulation
      if (MCMCset$MCMC.steps > 0) {
        
        if (verbose) .snk_report("Running MCMC stimulations", end_breaks = 1)
        start_time_MCMC <- Sys.time()
        MCMC_walk <- cpp_model$MCMC(
          MCMCset$MCMC.burnin,
          MCMCset$MCMC.steps, 
          MCMCset$MCMC.neighbor.filter,
          MCMCset$MCMC.step.size,
          MCMCset$MCMC.prior,
          MCMCset$MCMC.burnin == 0, # If no burnin, start from parameters found with gradient descent
          use.median,
          verbose 
        )
        rtMCMC <- Sys.time() - start_time_MCMC
        if (verbose) {
          .snk_report_progress("MCMC simulation complete")
          .snk_print_vec("MCMC run time (total), minutes",             c( as.numeric(rtMCMC, units = "mins")))
          .snk_print_vec("MCMC run time (per retained step), seconds", c( as.numeric(rtMCMC, units = "secs") / (MCMCset$MCMC.steps + MCMCset$MCMC.burnin)))
          .snk_print_vec("MCMC run time (per step), seconds",          c((as.numeric(rtMCMC, units = "secs") / (MCMCset$MCMC.steps + MCMCset$MCMC.burnin)) / MCMCset$MCMC.neighbor.filter), end_breaks = 0)
        }
        
        # Save MCMC estimates and diagnostics
        n_params           <- ncol(MCMC_walk) - 4
        sample.params.MCMC <- MCMC_walk[, 1:n_params, drop = FALSE] # drop = FALSE: a single-parameter model must stay a matrix, not collapse to a vector
        diagnostics.MCMC   <- data.frame(
          pen.neg.value    = MCMC_walk[,n_params + 1],
          neg.loglik       = MCMC_walk[,n_params + 2], 
          acceptance.ratio = MCMC_walk[,n_params + 3],
          ctr.num          = MCMC_walk[,n_params + 4]
        )
        
      } else {
        sample.params.MCMC <- NULL
        diagnostics.MCMC   <- NULL
      }
      
      # Run bootstrap fits
      if (bootstraps.num > 0) {
        
        # Check if MCMC was run, and, if so, reset initial parameters
        if (MCMCset$MCMC.steps > 0) {
          cpp_model$LRO_initial_param_ests(FALSE, 0.0, 0.0)
        }
        
        start_time_bs <- Sys.time()
        if (verbose) .snk_report("Running bootstrap fits", end_breaks = 1)
        sample_results <- cpp_model$bs_batch(
          bootstraps.num, 
          max.fork,
          use.median,
          verbose
        )
        rtbs <- Sys.time() - start_time_bs
        if (verbose) {
          .snk_report_progress("Bootstrap simulation complete")
          .snk_print_vec("Bootstrap run time (total), minutes",                  c(as.numeric(rtbs, units = "mins")))
          .snk_print_vec("Bootstrap run time (per sample), seconds",             c(as.numeric(rtbs, units = "secs") / bootstraps.num))
          .snk_print_vec("Bootstrap run time (per sample, per thread), seconds", c(as.numeric(rtbs, units = "secs") * max.fork / bootstraps.num), end_breaks = 0)
        }
        
        # Save bs estimates and diagnostics
        n_params         <- ncol(sample_results) - 4
        sample.params.bs <- sample_results[, 1:n_params, drop = FALSE] # drop = FALSE: a single-parameter model must stay a matrix, not collapse to a vector
        diagnostics.bs   <- data.frame( 
          pen.neg.value = sample_results[,n_params + 1],
          neg.loglik    = sample_results[,n_params + 2], 
          success.code  = sample_results[,n_params + 3],
          num.evals     = sample_results[,n_params + 4]
        )
        
      } else {
        sample.params.bs <- NULL
        diagnostics.bs   <- NULL
      }
      
      # Set resamples for analysis and take predicted values
      if (is.null(sample.params.bs) && !is.null(sample.params.MCMC)) {
        sample.params.type <- "MCMC"
        pred_values <- cpp_model$predict_rates_batch(as.matrix(sample.params.MCMC))
      } else if (!is.null(sample.params.bs)) {
        sample.params.type <- "bs"
        pred_values <- cpp_model$predict_rates_batch(as.matrix(sample.params.bs))
      } else {
        stop("If not running MCMC or bootstrapping, set fit_only = TRUE")
      }
      
      # Grab model results and add samples
      results <- cpp_model$results()
      results[["plot.settings"]]      <- plotset
      results[["sample.params.type"]] <- sample.params.type
      results[["sample.params.bs"]]   <- sample.params.bs
      results[["sample.params.MCMC"]] <- sample.params.MCMC
      results[["diagnostics.bs"]]     <- diagnostics.bs
      results[["diagnostics.MCMC"]]   <- diagnostics.MCMC
      results[["pred_values"]]        <- pred_values
      
      # Run statistical analysis ####
      
      # Run stats on samples
      results <- sample_stats(
        wisp.results        = results,
        conv.resamples.only = bootstraps.num != 0 && converged.resamples.only,
        verbose             = verbose
      )
      
      # Analyze residuals 
      residuals <- analyze_residuals(
        wisp.results = results,
        verbose      = verbose
      )
      results$stats$residuals     <- residuals$stats
      results$stats$residuals.log <- residuals$stats.log

      # Make plots of results ####
      # NOTE: none of the plot.*() calls below are stored on the returned model -- they are
      # called here only for their print.plots side effect (printing to the graphics device
      # during a live fit/knit). To regenerate any of these plots later, call
      # plot(model, type = ...) on the fitted model (e.g. type = "ratecount", "parameters",
      # "species.summary").

      if (verbose) {
        .snk_report("Making plots", initial_breaks = 1)
        .snk_horizontal_rule(reps = .snk_simple_break_reps)
      }

      # Plot MCMC walks, both parameters and negloglik
      if (!is.null(diagnostics.MCMC)) {
        preview("MCMC.walks")
        # Plot normality comparison of MCMC and bootstrap estimates
        if (bootstraps.num != 0) preview("MCMC.bs.comparison")
      }

      # Plot effect parameter distribution
      preview("effect.dist")

      # Make rate plots
      preview("ratecount")

      # Make timeseries plots
      if (any(timeseries_mask)) preview("timeseries")

      # Make parameter plots (side-effect only, not stored -- see note above; kept here,
      # unconditionally, even though its return value is discarded, because the parameter plots
      # draw from the global RNG stream (see R/wisp_plots.R) to downsample points for their violin
      # plots, so skipping this call would shift the RNG stream state at the point wisp()
      # returns relative to prior releases, silently changing any RNG-sensitive computation a
      # caller runs afterward on the returned model)
      if (verbose) .snk_report_progress("Making parameter plots")
      for (sps in results$grouping.variables$species.lvls) {
        .wisp_plot(results, "parameters", plotset, print.plots = FALSE, verbose = FALSE, species = sps)
      }

      # Print summary plots
      if (plotset$print.plots) preview("species.summary")

    }

    # Add metadata to results
    results[["variables"]] <- variables

    # Classed so that plot(model, type = ...) dispatches to plot.wisp() below.
    class(results) <- c("wisp", class(results))

    cpp_model$clear_stan_mem()
    return(results)
    
  }

# Analysis methods #####################################################################################################

# Helper function to compute p-values using ecdf from parameter resamples
pvalues.samples <- function(
    mu.B,       # Numeric vector of sampled values of a variable X, e.g., bootstrapped or MCMC estimates, used to make an empirical cumulative distribution function (ecdf).
    mu.obs      # Numeric value of the observed variable X, e.g., the mean of mu.B or an actual observation.
  ) {
    # Basic idea: Instead of centering data > bootstrapping > estimate parameter, bootstrap > estimate parameter > center data
    # ... This function takes a vector mu.B of sampled values of a variable X, and a single observation mu.obs of the same variable, and computes the p-value of mu.obs using the empirical cumulative distribution function (ecdf) of mu.B.
    Fn <- ecdf(mu.B - mean(mu.B))
    abs.mu.obs <- abs(mu.obs)
    return(
      1 - Fn(abs.mu.obs) + Fn(-abs.mu.obs)
    )
  }

# Helper function to remove non-converging bootstrap resamples prior to stat analysis
convergence_mask <- function(
    wisp.results,
    threshold = 0.9
  ) {
    mask    <- wisp.results$diagnostics.bs$success.code == 3
    n_conv  <- sum(mask)
    n_total <- nrow(wisp.results$diagnostics.bs)
    if (n_conv / n_total < threshold) {
      warning_message <- paste0("Warning: Only ", n_conv, " out of ", n_total, " resamples converged to fit. Results may be unreliable.")
      warning(warning_message)
    } 
    return(mask)
  }

#' Estimate p-values and confidence intervals from resampled parameters
#'
#' Runs statistical analysis on the resampled parameters from the wisp function. It computes p-values and confidence intervals for each parameter, adjusting for multiple comparisons using either the Bonferroni correction or the Holm-Bonferroni method.
#'
#' @param wisp.results List, output of the wisp function.
#' @param alpha Numeric value giving significance level for p-values and confidence intervals. Default is 0.05.
#' @param Bonferroni Logical, if TRUE, uses the Bonferroni correction for multiple comparisons; if FALSE, uses the Holm-Bonferroni method. Default is FALSE.
#' @param conv.resamples.only Logical, if TRUE, only resamples with a converged fit are used for statistical analysis; if FALSE, all resamples are used. Default is TRUE.
#' @param verbose Logical, if TRUE, prints information during the statistical analysis.
#' @return A copy of wisp.results with (1) a new entry \code{parameters} under \code{stats} holding a data frame giving, for each parameter, its name, estimate, confidence interval (CI.low, CI.high), p-value, adjusted p-value (p.value.adj), adjusted alpha (alpha.adj), and significance level (significance), and also (2) 95% confidence interval range columns in \code{count.data.summed} for predicted log count by bin.
#' @examples
#' # A small synthetic data set with a transition point, a two-level fixed
#' # effect ("age"), and two random-effect levels ("ran"), fit with a handful
#' # of bootstrap resamples so sample_stats() has something to work with.
#' set.seed(1)
#' grid <- expand.grid(bin = 1:20, age = c(12, 18), ran = c("r1", "r2"), rep = 1:6)
#' base_rate <- ifelse(grid$bin <= 10, 3, 9)
#' age_effect <- ifelse(grid$age == 18, 1.5, 1)
#' grid$count <- rpois(nrow(grid), base_rate * age_effect)
#' countdata <- data.frame(
#'   bin = grid$bin, count = grid$count, age = grid$age, ran = grid$ran,
#'   species = "demoGene", context = "demoContext"
#' )
#'
#' model <- wisp(
#'   countdata,
#'   variables      = list(timeseries = "age"),
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   MCMC.settings  = list(MCMC.steps = 100, MCMC.burnin = 20),
#'   bootstraps.num = 10,
#'   max.fork       = 1,
#'   verbose        = FALSE
#' )
#'
#' # wisp() already ran sample_stats() internally (stats are in model$stats);
#' # call it again directly to recompute at a stricter significance level.
#' model_99 <- sample_stats(model, alpha = 0.01, verbose = FALSE)
#' head(model_99$stats$parameters)
#' @export
sample_stats <- function(
    wisp.results,
    alpha               = 0.05,
    Bonferroni          = FALSE,
    conv.resamples.only = TRUE,
    verbose             = TRUE
  ) {
    
    # Multiple comparisons correction explanation:
    #   - If the Bonferroni correction is used, alpha and p_values are adjusted  
    #       by the number of tests performed.
    #   - If the Holm-Bonferroni method is used, alpha and p_values are adjusted by 
    #       the number of tests performed minus the rank of the p-value plus 1. 
    #   - In both cases, the CI are presented as "(1-alpha)%", but calculated with adjustment.
    
    # Run stats on results
    if (verbose) {
      .snk_report("Computing p-values and CI for model parameters", initial_breaks = 2)
      .snk_horizontal_rule(reps = .snk_simple_break_reps)
    }
   
    # Grab results
    sampled_params <- wisp.results[[paste0("sample.params.", wisp.results$sample.params.type)]]
    if (conv.resamples.only && wisp.results$sample.params.type == "bs") {
      if (verbose) .snk_report_progress("Grabbing sample results, only resamples with converged fit")
      sampled_params <- sampled_params[convergence_mask(wisp.results),]
    } else {
      if (verbose) .snk_report_progress("Grabbing sample results")
    }
    # ... check they exist
    if (length(sampled_params) == 0 || is.null(dim(sampled_params))) {
      .snk_report_progress("\nNo samples to analyze") 
      return(wisp.results)
    }
   
    # Grabbing indexes of parameters to test
    test_mask        <- grepl("beta_Rt|beta_tslope|beta_tpoint", wisp.results$param.names)
    
    # Compute 95% confidence intervals
    if (verbose) .snk_report_progress("Computing 95% confidence intervals")
    sample.params_ci <- apply(sampled_params, 2, quantile, probs = c(alpha/2, 1 - alpha/2), na.rm = TRUE)
    
    # Estimate p_values from samples
    if (verbose) .snk_report_progress("Estimating p-values from resampled parameters")
    n_params         <- length(wisp.results$fitted.parameters)
    p_values         <- rep(NA,  n_params)
    p_values_adj     <- rep(NA,  n_params)
    sig_marks        <- rep(" ", n_params)
    for (n in seq_len(n_params)) {
      if (test_mask[n]) {
        p_values[n]  <- pvalues.samples(sampled_params[,n], wisp.results$fitted.parameters[n]) 
      }
      if (is.na(p_values[n]) && test_mask[n]) stop("Problem with p-value calculation, NA")
    }
    
    # Check resample size 
    num_of_tests     <- sum(test_mask)
    recommended_resample_size <- num_of_tests / alpha
    if (verbose) {
      .snk_report(paste0("Recommended resample size for alpha = ", alpha, ", ", num_of_tests, " tests"))
      .snk_print_vec("with bootstrapping/MCMC", c(recommended_resample_size))
      .snk_print_vec("Actual resample size", c(nrow(sampled_params)))
    }
    
    # Estimate significance, adjusting for multiple comparisons
    if (!Bonferroni) {
      # Use Holm-Bonferroni method to calculate p-values
      p_value_order               <- order(p_values, na.last = NA)
      p_values_adj[p_value_order] <- p_values[p_value_order] * (num_of_tests:1)
      alpha_adj                   <- rep(NA, n_params)
      alpha_adj[p_value_order]    <- alpha / (num_of_tests:1)
      # Adjust CI
      for (i in p_value_order) {
        sample.params_ci[,i]      <- quantile(
          sampled_params[,i], 
          probs = c(alpha_adj[i]/2, 1 - alpha_adj[i]/2),
          na.rm = TRUE
        )
      }
    } else {
      # Use Bonferroni method to calculate p-values
      p_values_adj                <- p_values * num_of_tests
      alpha_adj                   <- alpha / num_of_tests
      # Adjust CI
      sample.params_ci            <- apply(sampled_params, 2, quantile, probs = c(alpha_adj[1]/2, 1 - alpha_adj[1]/2), na.rm = TRUE)
    }
    sig_marks[!is.na(p_values_adj) & p_values_adj < alpha/50]                           <- "***"     # < 0.001
    sig_marks[!is.na(p_values_adj) & p_values_adj < alpha/5 & p_values_adj >= alpha/50] <- "**"      # < 0.01, >= 0.001
    sig_marks[!is.na(p_values_adj) & p_values_adj < alpha   & p_values_adj >= alpha/5]  <- "*"       # < 0.05, >= 0.01
    sig_marks[!is.na(p_values_adj) & p_values_adj >= alpha]                             <- "ns"      # >= 0.05
    
    # Make summary table
    wisp.results[["stats"]][["parameters"]] <- data.frame(
      parameter    = wisp.results$param.names,
      estimate     = unname(wisp.results$fitted.parameters),
      CI.low       = sample.params_ci[1,], 
      CI.high      = sample.params_ci[2,], 
      p.value      = p_values, 
      p.value.adj  = p_values_adj,
      alpha.adj    = alpha_adj,
      significance = sig_marks
    )
    rownames(wisp.results[["stats"]][["parameters"]]) <- NULL
    
    # Print summary table of stat analysis 
    if (verbose) .snk_print_table("Stat summary", wisp.results[["stats"]][["parameters"]], head = TRUE, initial_breaks = 1)
    
    # Compute 95% CI for predicated values by bin 
    if (verbose) {.snk_report_progress("Computing 95% CI for predicated values by bin", initial_breaks = 1)}
    pred_values <- wisp.results$pred_values
    if (conv.resamples.only && wisp.results$sample.params.type == "bs") pred_values <- pred_values[,convergence_mask(wisp.results)]
    # ... ^^ columns contain predicted values for a given sampled parameter set, rows are bins interacting with covariates.
    # ... note: It doesn't make sense to "adjust" these CIs for multiple comparisons using Holm-Bonferroni, as there's
    #      no conversion from the number of parameters (which provide a basis for such adjustments) to the number of
    #      bins (which would be needed). A Bonferroni correction would make sense, but might not be desired by all users. 
    CI_alpha                                 <- 0.05
    CI_pred_values                           <- t(apply(pred_values, 1, quantile, probs = c(CI_alpha/2, 1 - CI_alpha/2)))
    wisp.results$count.data.summed$pred.low  <- CI_pred_values[,1]
    wisp.results$count.data.summed$pred.high <- CI_pred_values[,2]
    
    # Return modified copy of wisp.results
    return(wisp.results)
    
  }

#' Analyze residuals from wisp fit
#'
#' Computes raw and log-scale residuals (predicted minus observed count, per row of
#' \code{wisp.results$count.data.summed}) for a fitted \code{\link{wisp}} model, then summarizes and visualizes
#' them by group -- overall, by random-effect level, by treatment level, and by context/species combination. For
#' each group, builds a histogram of the log-residuals and a Q-Q plot comparing their ordered values against both
#' a standard-normal and a gamma-convolved-normal theoretical quantile (using the model's fitted gamma dispersion),
#' plus the mean, standard deviation, and variance of the residuals.
#'
#' @param wisp.results List, output of the wisp function.
#' @param verbose Logical, if TRUE, prints information during the statistical analysis.
#' @return A list with three elements: \code{stats} and \code{stats.log}, data frames (one row per group) giving
#'   the \code{group} name plus \code{mean}, \code{sd}, and \code{variance} of the raw and log residuals,
#'   respectively; and \code{plots}, a flat list of the histogram, Q-Q, and side-by-side combined plots for each
#'   group, named \code{"<group>_hist"}, \code{"<group>_qq"}, and \code{"<group>_resid"}.
#' @examples
#' set.seed(1)
#' n_bins <- 20
#' bin <- sample(seq_len(n_bins), 400, replace = TRUE)
#' lambda <- rep(c(2, 8), each = n_bins / 2)
#' countdata <- data.frame(bin = bin, count = rpois(400, lambda[bin]))
#'
#' # analyze_residuals() only needs predicted vs. observed counts, so it works
#' # even on a fit_only = TRUE model (no resampling required).
#' model <- wisp(
#'   countdata,
#'   fit_only       = TRUE,
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   verbose        = FALSE
#' )
#' resid_summary <- analyze_residuals(model, verbose = FALSE)
#' resid_summary$stats
#' @export
analyze_residuals <- function(
    wisp.results,
    verbose = TRUE
  ) {
    
    if (verbose) {
      .snk_report("Analyzing residuals", initial_breaks = 2)
      .snk_horizontal_rule(reps = .snk_simple_break_reps)
    }
    
    if (verbose) .snk_report_progress("Computing residuals")
    # Compute residuals 
    wisp.results$count.data.summed$residuals     <- wisp.results$count.data.summed$pred - wisp.results$count.data.summed$count
    wisp.results$count.data.summed$residuals.log <- wisp.results$count.data.summed$pred.log - wisp.results$count.data.summed$count.log
    # ... positive residuals mean we overshot, negative residuals mean undershooting
    
    qq_convolved <- function(
      gp, 
      resids            = wisp.results$count.data.summed$residuals.log,
      contexts          = wisp.results$count.data.summed$context,
      species           = wisp.results$count.data.summed$species,
      dispersion.matrix = wisp.results$gamma.dispersion
    ) {
      
      clean_contexts <- contexts[!is.na(resids)]
      clean_species  <- species[!is.na(resids)]
      resids         <- resids[!is.na(resids)] 
      n              <- length(resids)
      sd_resid       <- sd(resids)
      mean_resid     <- mean(resids)
      dispersion     <- rep(NA, n)
      for (j in colnames(dispersion.matrix)) {
        for (i in rownames(dispersion.matrix)) {
          mask <- clean_contexts == j & clean_species == i
          if (dispersion.matrix[i, j] > 0) dispersion[mask] <- dispersion.matrix[i, j]
        }
      }
      resid_order <- order(resids)
      resids      <- resids[resid_order]
      dispersion  <- dispersion[resid_order]
      
      qnorm_dgamma_sd <- function(norm_obs, norm_mean, X, gamma_expected, gamma_variance) {
        out <- qnorm(norm_obs, mean = norm_mean, sd = X)
        if (!is.na(gamma_expected) && !is.na(gamma_variance)) {
          if (gamma_expected > 0 && gamma_variance > 0) {
            gamma_shape <- gamma_expected * gamma_expected / gamma_variance
            out         <- out * dgamma(x = X, shape = gamma_shape, rate = gamma_shape / gamma_expected)
          } 
        }
        return(out)
      }
      
      convolved_quantile <- rep(NA, n)
      for (i in 1:n) {
        if (is.na(dispersion[i])) {
          this_quantile <- NA
        } else {
          this_quantile <- integrate(
            f = qnorm_dgamma_sd, 
            lower          = 0,
            upper          = Inf, 
            norm_obs       = (i - 0.5)/n, 
            norm_mean      = 0,
            gamma_expected = sd_resid,
            gamma_variance = dispersion[i]
          )$value
        }
        convolved_quantile[i] <- this_quantile
      }
      
      qq1 <- qqnorm(resids, plot.it = FALSE)
      
      # Put into one data frame with a group column
      df <- rbind(
        data.frame(sample = qq1$y,  theoretical = qq1$x,              group = "Normal"),
        data.frame(sample = resids, theoretical = convolved_quantile, group = "convolved")
      )
      
      # Create the ggplot
      resid_plot <- ggplot(df, aes(x = theoretical, y = sample, color = group)) +
        geom_point(size = 1.5, na.rm = TRUE) +  
        geom_abline(intercept = mean_resid, slope = sd_resid, color = "black", linewidth = 0.8, linetype = "dashed") +  
        labs(
          y     = "Ordered Log-residuals",
          x     = "Theoretical Quantiles",
          title = paste0("Q-Q Plot of Log-residuals (", gp, ")")
        ) +
        scale_color_manual(
          name   = "Quantile Distribution",
          labels = c("Normal", "Gamma Convolved"),
          values = c("Normal" = "steelblue", "convolved" = "red")
        ) +
        theme_minimal() +
        theme(
          legend.position = "bottom",
          plot.title       = element_text(hjust = 0.5, size = wisp.results$plot.settings$title_size),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        )
      
      return(resid_plot)
      
    }
    
    if (verbose) .snk_report_progress("Making masks")
    # Grab masks for subsets of interest
    mask_list          <- list()
    mask_list[["all"]] <- rep(TRUE, ncol(wisp.results$count.data.summed))
    mask_ctr           <- 1
    for (rn_lvl in wisp.results$grouping.variables$ran.lvls) {
      mask_list[[paste0("ran_lvl_", rn_lvl)]]    <- wisp.results$count.data.summed$ran == rn_lvl
      mask_ctr                                   <- mask_ctr + 1
    }
    for (trt_lvl in wisp.results$treatment$names) {
      mask_list[[paste0("treatment_", trt_lvl)]] <- wisp.results$count.data.summed$treatment == trt_lvl
    }
    for (cxt_lvl in wisp.results$grouping.variables$context.lvls) {
      for (sps_lvl in wisp.results$grouping.variables$species.lvls) {
        mask_list[[paste0(cxt_lvl, "_", sps_lvl)]] <- wisp.results$count.data.summed$species == sps_lvl & 
          wisp.results$count.data.summed$context == cxt_lvl
      }
    }
    
    if (verbose) .snk_report_progress("Making plots and saving stats")
    plots.residuals               <- list()
    length(plots.residuals)       <- 3 * length(mask_list)
    names(plots.residuals)        <- c(paste0(names(mask_list),"_qq"), paste0(names(mask_list),"_hist"), paste0(names(mask_list),"_resid"))
    stats.residuals               <- as.data.frame(matrix(NA, nrow = length(mask_list), ncol = 4))
    stats.residuals.log           <- as.data.frame(matrix(NA, nrow = length(mask_list), ncol = 4))
    colnames(stats.residuals)     <- c("group", "mean", "sd", "variance") 
    colnames(stats.residuals.log) <- c("group", "mean", "sd", "variance") 
    for (gpi in seq_along(mask_list)) {
      gp <- names(mask_list)[gpi]
      
      # Basic histogram
      df_wide          <- na.omit(wisp.results$count.data.summed[mask_list[[gp]],])
      hist_resids_plot <- ggplot(df_wide, aes(x=residuals.log)) +
        geom_histogram(bins = 50, fill = "steelblue", color = "black", na.rm = TRUE) + 
        labs(x = "Log-residual Value", y = "Frequency", title = paste0("Histogram of Log-residuals (",gp,")")) +
        theme_minimal() + 
        theme(
          legend.position  = "bottom",
          plot.title       = element_text(hjust = 0.5, size = wisp.results$plot.settings$title_size),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        )
      
      # qq-plot
      qq_resids_plot <- qq_convolved(
        gp                = gp,
        resids            = df_wide$residuals.log,
        contexts          = df_wide$context,
        species           = df_wide$species,
        dispersion.matrix = wisp.results$gamma.dispersion
      )
      plots.residuals[[paste0(gp,"_qq")]] <- qq_resids_plot
      residual_plots <- list(hist_resids_plot, qq_resids_plot)
      
      # Save separately then combine
      plots.residuals[[paste0(gp,"_hist")]]  <- hist_resids_plot
      plots.residuals[[paste0(gp,"_resid")]] <- do.call(arrangeGrob, c(residual_plots, ncol = 2))
      
      # Find and save residual summary stats
      stats.residuals[gpi,] <- data.frame(
        group    = gp,
        mean     = mean(df_wide$residuals, na.rm = TRUE),
        sd       = sd(df_wide$residuals, na.rm = TRUE),
        variance = var(df_wide$residuals, na.rm = TRUE)
      )
      
      # Find and save residual summary stats for log residuals
      stats.residuals.log[gpi,] <- data.frame(
        group    = gp,
        mean     = mean(df_wide$residuals.log, na.rm = TRUE),
        sd       = sd(df_wide$residuals.log, na.rm = TRUE),
        variance = var(df_wide$residuals.log, na.rm = TRUE)
      )
      
    }
    
    # Print results 
    if (verbose) {
      .snk_print_table(
        "Log-residual summary by grouping variables", 
        stats.residuals.log,
        initial_breaks = 1
      )
    }
    
    return(
      list(
        stats     = stats.residuals,
        stats.log = stats.residuals.log,
        plots     = plots.residuals
      )
    )

  }

# Standard S3 methods ###################################################################################################
#
# print.wisp(), summary.wisp()/print.summary.wisp(), residuals.wisp(), coef.wisp(), and confint.wisp() below are real,
# dispatchable S3 methods for the "wisp" class, following the same lesson learned from the plot.wisp() rework above
# (see the note at the top of the "Plotting methods" section): colorspace (a Depends: of this package) turns several
# base generics into S4 generics for the whole session by calling setMethod() on them when it loads, which makes plain
# exportPattern()-based S3 registration unreliable. So each of these methods carries both an explicit @method roxygen
# tag and an explicit S3method() entry in NAMESPACE, rather than relying solely on exportPattern().

#' Print a fitted wisp model
#'
#' Terse console summary of a fitted \code{\link{wisp}} model: number of fitted parameters, the grouping levels
#' (context/species/random-effect) the model was fit over, and which resampling method (bootstraps and/or MCMC) was
#' used to estimate parameter uncertainty. This is deliberately terse -- use \code{\link{summary.wisp}} for the full
#' parameter table, or \code{\link{plot.wisp}} to visualize the fit.
#'
#' @param x List, output of the \code{\link{wisp}} function (an object of class \code{"wisp"}).
#' @param ... Ignored; present only for S3 method consistency with \code{\link[base]{print}}.
#' @return \code{x}, invisibly (as is standard for \code{print} methods).
#' @examples
#' set.seed(1)
#' n_bins <- 20
#' bin <- sample(seq_len(n_bins), 400, replace = TRUE)
#' lambda <- rep(c(2, 8), each = n_bins / 2)
#' countdata <- data.frame(bin = bin, count = rpois(400, lambda[bin]))
#' model <- wisp(
#'   countdata,
#'   fit_only       = TRUE,
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   verbose        = FALSE
#' )
#' print(model)
#' @method print wisp
#' @export
print.wisp <- function(x, ...) {

  n_params  <- length(x$fitted.parameters)
  grp       <- x$grouping.variables
  n_context <- length(grp$context.lvls)
  n_species <- length(grp$species.lvls)
  n_ran     <- length(grp$ran.lvls[grp$ran.lvls != "none"])

  n_bs   <- if (!is.null(x$sample.params.bs))   nrow(x$sample.params.bs)   else 0L
  n_mcmc <- if (!is.null(x$sample.params.MCMC)) nrow(x$sample.params.MCMC) else 0L

  cat("Fitted wisp model\n")
  cat("-----------------\n")
  cat("Parameters:    ", n_params, "\n", sep = "")
  cat(
    "Grouping:      ", n_context, " context level(s), ", n_species, " species level(s), ",
    n_ran, " random-effect level(s)\n", sep = ""
  )
  if (n_bs == 0 && n_mcmc == 0) {
    cat("Resampling:    none (fit_only run; no parameter uncertainty estimated)\n")
  } else {
    cat(
      "Resampling:    ", n_bs, " bootstrap resample(s), ", n_mcmc, " MCMC step(s) retained ",
      "(sample.params.type = \"", x$sample.params.type, "\")\n", sep = ""
    )
  }
  if (is.null(x[["stats"]][["parameters"]])) {
    cat("Stats:         not computed (see sample_stats())\n")
  } else {
    n_sig <- sum(x$stats$parameters$significance %in% c("*", "**", "***"))
    cat("Stats:         ", nrow(x$stats$parameters), " parameter(s) tested, ", n_sig, " significant\n", sep = "")
  }
  cat("\nSee summary() for the full parameter table, or plot() to visualize the fit.\n")

  invisible(x)

}

#' Summarize a fitted wisp model
#'
#' Builds an object of class \code{"summary.wisp"}, primarily wrapping the parameter table computed by
#' \code{\link{sample_stats}} (\code{x$stats$parameters}), plus the same model-size/fit-setting context shown by
#' \code{\link{print.wisp}}. Use \code{\link{print.summary.wisp}} (dispatched automatically by \code{print()}) to
#' display the result.
#'
#' @param object List, output of the \code{\link{wisp}} function (an object of class \code{"wisp"}).
#' @param ... Ignored; present only for S3 method consistency with \code{\link[base]{summary}}.
#' @return An object of class \code{"summary.wisp"}: a list with elements \code{parameters} (the parameter table
#'   from \code{object$stats$parameters}, or \code{NULL} if statistical analysis was never run -- e.g. the model
#'   was fit with \code{fit_only = TRUE}), \code{n.context}, \code{n.species}, \code{n.ran}, \code{sample.params.type},
#'   \code{n.bs}, and \code{n.mcmc}.
#' @examples
#' set.seed(1)
#' grid <- expand.grid(bin = 1:20, age = c(12, 18), ran = c("r1", "r2"), rep = 1:6)
#' base_rate <- ifelse(grid$bin <= 10, 3, 9)
#' age_effect <- ifelse(grid$age == 18, 1.5, 1)
#' grid$count <- rpois(nrow(grid), base_rate * age_effect)
#' countdata <- data.frame(
#'   bin = grid$bin, count = grid$count, age = grid$age, ran = grid$ran,
#'   species = "demoGene", context = "demoContext"
#' )
#' model <- wisp(
#'   countdata,
#'   variables      = list(timeseries = "age"),
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   MCMC.settings  = list(MCMC.steps = 100, MCMC.burnin = 20),
#'   bootstraps.num = 10,
#'   max.fork       = 1,
#'   verbose        = FALSE
#' )
#' summary(model)
#' @export
summary.wisp <- function(object, ...) {

  grp <- object$grouping.variables

  out <- list(
    parameters         = object[["stats"]][["parameters"]],
    n.context          = length(grp$context.lvls),
    n.species          = length(grp$species.lvls),
    n.ran              = length(grp$ran.lvls[grp$ran.lvls != "none"]),
    sample.params.type = object$sample.params.type,
    n.bs               = if (!is.null(object$sample.params.bs))   nrow(object$sample.params.bs)   else 0L,
    n.mcmc             = if (!is.null(object$sample.params.MCMC)) nrow(object$sample.params.MCMC) else 0L
  )
  class(out) <- "summary.wisp"
  out

}

#' Print a wisp model summary
#'
#' Formats a \code{"summary.wisp"} object (as returned by \code{\link{summary.wisp}}) for console display.
#'
#' @param x An object of class \code{"summary.wisp"}, as returned by \code{\link{summary.wisp}}.
#' @param ... Ignored; present only for S3 method consistency with \code{\link[base]{print}}.
#' @return \code{x}, invisibly (as is standard for \code{print} methods).
#' @examples
#' set.seed(1)
#' n_bins <- 20
#' bin <- sample(seq_len(n_bins), 400, replace = TRUE)
#' lambda <- rep(c(2, 8), each = n_bins / 2)
#' countdata <- data.frame(bin = bin, count = rpois(400, lambda[bin]))
#' model <- wisp(
#'   countdata,
#'   fit_only       = TRUE,
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   verbose        = FALSE
#' )
#' # print() dispatches to print.summary.wisp() automatically for a "summary.wisp" object
#' print(summary(model))
#' @method print summary.wisp
#' @export
print.summary.wisp <- function(x, ...) {

  cat("Summary of fitted wisp model\n")
  cat("-----------------------------\n")
  cat(
    "Grouping: ", x$n.context, " context level(s), ", x$n.species, " species level(s), ",
    x$n.ran, " random-effect level(s)\n", sep = ""
  )
  if (x$n.bs == 0 && x$n.mcmc == 0) {
    cat("Resampling: none (fit_only run; no parameter uncertainty estimated)\n\n")
  } else {
    cat(
      "Resampling: ", x$n.bs, " bootstrap resample(s), ", x$n.mcmc, " MCMC step(s) retained ",
      "(sample.params.type = \"", x$sample.params.type, "\")\n\n", sep = ""
    )
  }

  if (is.null(x$parameters)) {
    cat(
      "No parameter statistics are available: this model was likely fit with fit_only = TRUE (or sample_stats() ",
      "was otherwise never run). Call sample_stats() on the fitted model to compute parameter estimates, ",
      "confidence intervals, and p-values.\n"
    )
  } else {
    .snk_print_table("Parameter estimates", x$parameters, head = FALSE, initial_breaks = 0, end_breaks = 0)
  }

  invisible(x)

}

#' Residuals from a fitted wisp model
#'
#' Returns the residual summary statistics (mean, sd, variance, by group) computed by
#' \code{\link{analyze_residuals}} and stored on the fitted model, either for raw residuals or log-residuals.
#'
#' @param object List, output of the \code{\link{wisp}} function (an object of class \code{"wisp"}).
#' @param type Character string, one of \code{"raw"} (default) or \code{"log"}, specifying whether to return the
#'   summary statistics for raw residuals (\code{object$stats$residuals}) or log-residuals
#'   (\code{object$stats$residuals.log}).
#' @param ... Ignored; present only for S3 method consistency with \code{\link[stats]{residuals}}.
#' @return A data frame of residual summary statistics by group (columns \code{group}, \code{mean}, \code{sd},
#'   \code{variance}), or an error if statistical analysis was never run on this model (e.g. it was fit with
#'   \code{fit_only = TRUE}).
#' @examples
#' set.seed(1)
#' grid <- expand.grid(bin = 1:20, age = c(12, 18), ran = c("r1", "r2"), rep = 1:6)
#' base_rate <- ifelse(grid$bin <= 10, 3, 9)
#' age_effect <- ifelse(grid$age == 18, 1.5, 1)
#' grid$count <- rpois(nrow(grid), base_rate * age_effect)
#' countdata <- data.frame(
#'   bin = grid$bin, count = grid$count, age = grid$age, ran = grid$ran,
#'   species = "demoGene", context = "demoContext"
#' )
#' model <- wisp(
#'   countdata,
#'   variables      = list(timeseries = "age"),
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   MCMC.settings  = list(MCMC.steps = 100, MCMC.burnin = 20),
#'   bootstraps.num = 10,
#'   max.fork       = 1,
#'   verbose        = FALSE
#' )
#' residuals(model)
#' residuals(model, type = "log")
#' @method residuals wisp
#' @export
residuals.wisp <- function(object, type = c("raw", "log"), ...) {

  type <- match.arg(type, choices = c("raw", "log"), several.ok = FALSE)

  if (is.null(object[["stats"]][["residuals"]])) {
    stop(
      "No residual statistics are available on this model: it was likely fit with fit_only = TRUE (residual ",
      "analysis runs only when resampling -- bootstraps or MCMC -- is performed). Re-fit with fit_only = FALSE, ",
      "or call analyze_residuals() directly on the fitted model."
    )
  }

  if (type == "raw") object$stats$residuals else object$stats$residuals.log

}

#' Fitted parameter estimates from a wisp model
#'
#' Returns the fitted wisp model parameter estimates as a plain named numeric vector, following the usual R
#' convention for \code{coef()} methods.
#'
#' @param object List, output of the \code{\link{wisp}} function (an object of class \code{"wisp"}).
#' @param ... Ignored; present only for S3 method consistency with \code{\link[stats]{coef}}.
#' @return A named numeric vector of fitted parameter estimates (names are the parameter names, matching
#'   \code{object$param.names}).
#' @note \code{object$fitted.parameters} is used directly, rather than \code{object$stats$parameters$estimate},
#'   as the source: it's already a named numeric vector (no extra reshaping needed to meet the \code{coef()}
#'   convention), and -- unlike \code{object$stats$parameters$estimate} -- it's always present, even for a model
#'   fit with \code{fit_only = TRUE} where no statistical analysis was ever run. The two are otherwise identical.
#'
#'   The returned vector mixes several different kinds of quantities, distinguishable by name (matching
#'   \code{object$param.names}; see \code{model.component.list} in the \code{\link{wisp}} return value for the
#'   three base component names). \code{"Rt"} entries are the fitted rate on the log(sum + 1) scale of the summed
#'   count within a bin, not the original per-instance rate -- to recover the latter, exponentiate the value,
#'   subtract one, and divide by the mean number of data rows per bin (see the \code{\link{wisp}} examples, or the
#'   "Poisson processes and sigmoids" tutorial, for the full back-transformation). \code{"tslope"} and
#'   \code{"tpoint"} entries are already on their natural, directly interpretable scales and need no such
#'   transformation. Whenever the random-effect grouping variable (\code{ran}) has more than one level, the
#'   vector additionally contains \code{"wfactor_rate"}, \code{"wfactor_slope"}, and \code{"wfactor_point"} entries
#'   (one per random-effect level) -- these are warping factors feeding into the warp function described in the
#'   "Random effects and warping" tutorial, a different kind of quantity altogether from the like-named base
#'   parameters; neither the \code{"Rt"} back-transformation above nor "use as-is" applies to them.
#' @examples
#' set.seed(1)
#' n_bins <- 20
#' bin <- sample(seq_len(n_bins), 400, replace = TRUE)
#' lambda <- rep(c(2, 8), each = n_bins / 2)
#' countdata <- data.frame(bin = bin, count = rpois(400, lambda[bin]))
#' model <- wisp(
#'   countdata,
#'   fit_only       = TRUE,
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   verbose        = FALSE
#' )
#' coef(model)
#' @method coef wisp
#' @export
coef.wisp <- function(object, ...) {
  object$fitted.parameters
}

#' Confidence intervals for wisp model parameters
#'
#' Returns confidence intervals for the fitted wisp model parameters. These were already computed once, at
#' whatever significance level (\code{alpha}) was in effect when \code{\link{sample_stats}} last ran on this model
#' (the default, both for \code{sample_stats()} and for the statistical analysis \code{\link{wisp}} runs
#' internally, is \code{alpha = 0.05}, i.e. a 95\% confidence level), and are stored as the \code{CI.low}/\code{CI.high}
#' columns of \code{object$stats$parameters}.
#'
#' If \code{level = 0.95} (the default, matching \code{sample_stats()}'s own default \code{alpha = 0.05}), the
#' already-stored \code{CI.low}/\code{CI.high} columns are returned directly -- exactly as they were computed during
#' the original fit (respecting whatever \code{Bonferroni}/\code{conv.resamples.only} choices were made then, even
#' if those differ from \code{sample_stats()}'s own defaults). If a different \code{level} is requested,
#' \code{\link{sample_stats}} is transparently re-run (with \code{alpha = 1 - level}, and otherwise its own
#' defaults for \code{Bonferroni} and \code{conv.resamples.only}, since this model does not record which choices
#' were used for its originally-stored statistics) to recompute the intervals at the requested level; this is cheap,
#' since it only re-quantiles the resampled parameters already stored on the model; it does not refit anything.
#'
#' @param object List, output of the \code{\link{wisp}} function (an object of class \code{"wisp"}).
#' @param parm Character vector, or NULL (default). Names of parameters to include (matching
#'   \code{object$param.names}); if NULL, confidence intervals for all parameters are returned. Follows the same
#'   \code{parm} semantics as \code{\link[stats]{confint}}.
#' @param level Numeric, the confidence level required. Defaults to 0.95, matching the confidence level
#'   \code{\link{wisp}}/\code{\link{sample_stats}} compute by default; see Details above for what happens when a
#'   different level is requested.
#' @param ... Additional arguments passed on to \code{\link{sample_stats}} when \code{level != 0.95} (e.g.
#'   \code{Bonferroni}, \code{conv.resamples.only}, \code{verbose}).
#' @return A matrix with one row per (selected) parameter and two columns, \code{CI.low} and \code{CI.high},
#'   row-named by parameter.
#' @note As with \code{\link{coef.wisp}}, the row names mix several different kinds of quantities. \code{"Rt"}
#'   rows are confidence bounds on the fitted rate on the log(sum + 1) scale of the summed count within a bin, not
#'   the original per-instance rate -- to recover the latter, exponentiate each bound, subtract one, and divide by
#'   the mean number of data rows per bin (see \code{\link{coef.wisp}}, the \code{\link{wisp}} examples, or the
#'   "Poisson processes and sigmoids" tutorial, for the full back-transformation). \code{"tslope"} and
#'   \code{"tpoint"} rows are already on their natural, directly interpretable scales and need no such
#'   transformation. Whenever the random-effect grouping variable (\code{ran}) has more than one level, the matrix
#'   additionally contains \code{"wfactor_rate"}, \code{"wfactor_slope"}, and \code{"wfactor_point"} rows (one per
#'   random-effect level) -- these are warping factors feeding into the warp function described in the "Random
#'   effects and warping" tutorial, a different kind of quantity altogether from the like-named base parameters;
#'   neither the \code{"Rt"} back-transformation above nor "use as-is" applies to them.
#' @examples
#' set.seed(1)
#' grid <- expand.grid(bin = 1:20, age = c(12, 18), ran = c("r1", "r2"), rep = 1:6)
#' base_rate <- ifelse(grid$bin <= 10, 3, 9)
#' age_effect <- ifelse(grid$age == 18, 1.5, 1)
#' grid$count <- rpois(nrow(grid), base_rate * age_effect)
#' countdata <- data.frame(
#'   bin = grid$bin, count = grid$count, age = grid$age, ran = grid$ran,
#'   species = "demoGene", context = "demoContext"
#' )
#' model <- wisp(
#'   countdata,
#'   variables      = list(timeseries = "age"),
#'   model.settings = list(LRO_cost = "none"),
#'   plot.settings  = list(print.plots = FALSE),
#'   MCMC.settings  = list(MCMC.steps = 100, MCMC.burnin = 20),
#'   bootstraps.num = 10,
#'   max.fork       = 1,
#'   verbose        = FALSE
#' )
#' confint(model)
#' confint(model, level = 0.90)
#' @method confint wisp
#' @export
confint.wisp <- function(object, parm = NULL, level = 0.95, ...) {

  if (is.null(object[["stats"]][["parameters"]])) {
    stop(
      "No parameter statistics are available on this model: it was likely fit with fit_only = TRUE. Call ",
      "sample_stats() on the fitted model first to compute confidence intervals."
    )
  }

  if (isTRUE(all.equal(level, 0.95))) {
    params_tab <- object$stats$parameters
  } else {
    alpha       <- 1 - level
    object      <- sample_stats(object, alpha = alpha, verbose = FALSE, ...)
    params_tab  <- object$stats$parameters
  }

  if (!is.null(parm)) {
    params_tab <- params_tab[params_tab$parameter %in% parm, , drop = FALSE]
  }

  out <- as.matrix(params_tab[, c("CI.low", "CI.high")])
  rownames(out) <- params_tab$parameter
  out

}

# Plotting methods: see R/wisp_plots.R (plot.wisp() and the functions that build its plots).

# Debugging and misc ###################################################################################################

#' Wisp warping function, implemented in R
#' 
#' This function provides an R implementation of the warping function used to warp model components before input into \code{wisp_sigmoid}.
#' 
#' @param z Numeric vector or matrix, values to warp. Scalar values fine as well. Matrix must be 2D.
#' @param b Numeric, warping bound (must be a single value).
#' @param w Numeric, warping factor (must be a single value).
#' @return Numeric vector or matrix, warped values. Returned object will have the same dimensions as input z.
#' @examples
#' # No warping (w = 0) returns the input unchanged
#' wisp_warp(c(1, 5, 10), b = 10, w = 0)
#'
#' # Positive warping factor compresses values toward the bound b
#' wisp_warp(c(1, 5, 10), b = 10, w = 2)
#'
#' # Works on a matrix too, preserving its dimensions
#' wisp_warp(matrix(1:4, 2, 2), b = 10, w = 1)
#' @export
wisp_warp <- function(
    z,
    b, 
    w  
  ) {
    
    if (length(b) != 1) stop("b must be a single value for warping bound")
    if (length(w) != 1) stop("w must be a single value for warping factor")
    if (!(length(z) > 0)) stop("z must be a vector or matrix of values to warp, but has length zero")
    if (max(z) > b) stop("z must be less than or equal to b")
    
    if (is.null(dim(z)) || length(dim(z)) == 1) {
      out <- rep(NA, length(z))
      for (i in 1:length(z)) {
        out[i] <- warp_mc_R(z[i], b, w)
      }
    } else if (length(dim(z)) == 2) {
      out <- array(NA, dim = dim(z))
      for (i in 1:(dim(z)[1])) {
        for (j in 1:(dim(z)[2])) {
          out[i,j] <- warp_mc_R(z[i,j], b, w)
        }
      }
    } else {
      stop("z must be a vector or matrix of values to warp, but unrecognized dim attribute detected")
    }
    return(out)
    
  }

#' Wisp sigmoid function, implemented in R
#' 
#' This function provides an R implementation of the wisp sigmoid function. It assumes the parameters Rt, tslope, and tpoint have already been warped by \code{wisp_warp}.
#' 
#' @param x Numeric, input spatial position, either a scalar, vector, or 2D array/matrix
#' @param Rt Numeric vector, rate parameters for the wisp function. Degree of the wisp model will be length of this vector minus 1.
#' @param tslope Numeric vector, slope scalars for the wisp function. Must be one less than the length of Rt.
#' @param tpoint Numeric vector, transition points for the wisp function. Must be one less than the length of Rt.
#' @return Numeric vector or matrix, wisp sigmoid values for given input. Returned object will have the same dimensions as input x.
#' @examples
#' # A single rate block (degree 0) is just a constant
#' wisp_sigmoid(c(1, 5, 10), Rt = 3, tslope = numeric(0), tpoint = numeric(0))
#'
#' # Two rate blocks separated by one transition point: far from the transition
#' # point, the sigmoid recovers each block's asymptotic rate
#' wisp_sigmoid(c(-1e3, 1e3), Rt = c(1, 9), tslope = 1, tpoint = 0)
#' @export
wisp_sigmoid <- function(
    x, 
    Rt,
    tslope,
    tpoint
  ) {
    
    # Check inputs
    if (length(Rt) != length(tslope) + 1) {stop("Rt must be one element longer than tslope")}
    if (length(tslope) != length(tpoint)) {stop("tslope must be the same length as tpoint")}
    deg <- length(Rt) - 1
    
    if (is.null(dim(x)) || length(dim(x)) == 1) {
      out <- rep(NA, length(x))
      for (i in 1:length(x)) {
        out[i] <- poly_sigmoid_R(x[i], deg, Rt, tslope, tpoint)
      }
    } else if (length(dim(x)) == 2) {
      out <- array(NA, dim = dim(x))
      for (i in 1:(dim(x)[1])) {
        for (j in 1:(dim(x)[2])) {
          out[i,j] <- poly_sigmoid_R(x[i,j], deg, Rt, tslope, tpoint)
        }
      }
    } else {
      stop("x must be a vector or matrix of values to warp, but unrecognized dim attribute detected")
    }
    return(out)
    
  }

#' Make plot demonstrating how the wisp function is warped by the warping factors
#' 
#' This function takes user-provided values for wisp function parameters and produces a panel of plots showing how the wisp model is warped by the warping factors
#' 
#' @param w Numeric, warping factor (must be a single value).
#' @param point_pos Numeric, x coordinate at which to place positive warp segment (must be a single value).
#' @param point_neg Numeric, x coordinate at which to place negative warp segment (must be a single value).
#' @param Rt Numeric vector, rate parameters for the wisp function. Degree of the wisp model will be length of this vector minus 1.
#' @param tslope Numeric vector, slope scalars for the wisp function. Must be one less than the length of Rt.
#' @param tpoint Numeric vector, transition points for the wisp function. Must be one less than the length of Rt.
#' @param w_factors Numeric vector, warping factors for the wisp function. Must be length 3. First element is the warping factor for Rt, second for tslope, and third for tpoint. Note that this is more restrictive than the real wisp model, which not only allows for different warping factors across the model components (Rt, tslope, and tpoint), but also across the different elements within each model component as well.
#' @param return_plots Logical, if TRUE, returns two separate plots; otherwise, returns nothing and prints combined plot.
#' @return Nothing. A ggplot object is printed to console.
#' @examples
#' warp_plots <- demo_warp_plots(
#'   w            = 2,
#'   point_pos    = 60,
#'   point_neg    = 40,
#'   Rt           = c(6, 3, 0.2, 6) * 4.65,
#'   tslope       = c(0.4, 0.75, 1),
#'   tpoint       = c(15, 38, 80),
#'   w_factors    = c(0.6, -0.9, 0.5),
#'   return_plots = TRUE
#' )
#' names(warp_plots)
#' @export
demo_warp_plots <- function(
    w            = 2,  
    point_pos    = 60,
    point_neg    = 40,
    Rt           = c(6, 3, 0.2, 6)*4.65,
    tslope       = c(0.4, 0.75, 1), 
    tpoint       = c(15, 38, 80),  
    w_factors    = c(0.6, -0.9, 0.5), 
    return_plots = FALSE 
  ) {
    
    # Font sizes 
    label_size  <- 5.5
    title_size  <- 20 
    axis_size   <- 12 
    legend_size <- 10
    
    # Data
    n     <- 1000
    x     <- (1:n)/10
    b     <- 100
    y     <- x
    y1    <- wisp_warp(x, b, w)
    y2    <- wisp_warp(x, b, -w)
    y_pos <- wisp_warp(point_pos, b, w)
    y_neg <- wisp_warp(point_neg, b, -w)
    
    # Organize into a data frame
    df <- data.frame(
      x     = rep(x, 3),
      y     = c(y, y1, y2),
      curve = factor(rep(c("w = 0", "w > 0", "w < 0"), each = length(x)))
    )
    df$curve <- relevel(df$curve, ref = "w = 0")
    
    df_segments <- data.frame(
      point_pos = point_pos,
      point_neg = point_neg,
      y_pos     = y_pos,
      y_neg     = y_neg
    )
    
    # Make the ggplot
    demo_plot_warpfunction <- ggplot(df, aes(x = x, y = y, color = curve)) +
      geom_line(linewidth   = 1.25) +
      geom_hline(yintercept = 100, linetype = "dashed", color = "darkgray", linewidth = 1) +
      geom_hline(yintercept = 0,   linetype = "dashed", color = "darkgray", linewidth = 1) +
      #coord_fixed(ratio = 1) +
      geom_segment(
        data = df_segments,
        aes(x = point_pos, xend = point_pos, y = point_pos, yend = y_pos),
        color = "cyan4", linetype = "dashed", linewidth = 0.75) + 
      geom_segment(
        data = df_segments,
        aes(x = point_neg, xend = point_neg, y = point_neg, yend = y_neg),
        color = "deeppink4", linetype = "dashed", linewidth = 0.75) +
      annotate("text", x = 10,             y = 95,                    label = "upper asymptote",      size = label_size, color = "black") +
      annotate("text", x = 90,             y = 5,                     label = "lower asymptote",      size = label_size, color = "black") +
      annotate("text", x = point_pos - 10, y = (y_pos + point_pos)/2, label = "varphi * (z)(b - z)",  size = label_size, color = "black", parse = TRUE) +
      annotate("text", x = point_neg + 10, y = (y_neg + point_neg)/2, label = "varphi * (b - z) * z", size = label_size, color = "black", parse = TRUE) +
      labs(
        x     = "z",
        y     = expression(omega * "(z, " * rho * ", b)"),
        title = "Wisp Warping Function",
        color = "Direction"
      ) +
      scale_color_manual(
        values = c("black", "deeppink2", "cyan3"),
        labels = c(expression(rho * " = 0"), expression(rho * " < 0"), expression(rho * " > 0"))
      ) +
      theme_minimal(base_size = 16) +
      theme(
        plot.title       = element_text(size = title_size, hjust = 0.5),
        axis.title       = element_text(size = axis_size),
        axis.text        = element_text(size = axis_size),
        legend.title     = element_text(size = legend_size),
        legend.text      = element_text(size = legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    # Construct poly-sigmoid curve, no warping
    x   <- seq(0, 100, length.out = n)
    y   <- rep(NA, n)
    deg <- length(Rt)-1
    for (i in 1:n) y[i] <- poly_sigmoid_R(
      x[i],   # input 
      deg,    # degree 
      Rt,     # Rates
      tslope, # slope scalars
      tpoint  # inflection points
    )
    
    # Construct poly-sigmoid curve, with warping
    yw      <- rep(NA, n)
    Rtw     <- wisp_warp(Rt,     100000, w_factors[1])
    tslopew <- wisp_warp(tslope, 100000, w_factors[2])
    tpointw <- wisp_warp(tpoint, 100,    w_factors[3])
    for (i in 1:n) yw[i] <- poly_sigmoid_R(
      x[i],    # input 
      deg,     # degree 
      Rtw,     # Rates
      tslopew, # slope scalars
      tpointw  # inflection points
    )
    df <- data.frame(x = c(x, x), y = c(y, yw), type = c(rep("unwarped", n), rep("warped", n)))
    
    # Compute slopes 
    m <- tslope 
    for (i in 1:length(tslope)) {
      m[i] <- m[i] * (Rt[i+1] - Rt[i]) / 4
    }
    mw <- tslopew
    for (i in 1:length(tslopew)) {
      mw[i] <- mw[i] * (Rtw[i+1] - Rtw[i]) / 4
    }
    
    # Make line segments to show slopes
    y0  <- tpoint 
    y0w <- tpointw
    for (i in 1:length(y0)) {
      y0[i] <- poly_sigmoid_R(
        y0[i],  # input 
        deg,    # degree 
        Rt,     # Rates
        tslope, # slope scalars
        tpoint  # inflection points
      )
    }
    for (i in 1:length(y0w)) {
      y0w[i] <- poly_sigmoid_R(
        y0w[i],  # input 
        deg,     # degree 
        Rtw,     # Rates
        tslopew, # slope scalars
        tpointw  # inflection points
      )
    }
    slope_run      <- ((max(y)-min(y))/abs(diff(Rt))) * 3 + c(6, 0, 0.5)
    slope_runw     <- ((max(yw)-min(yw))/abs(diff(Rtw))) * 3 + c(6, 0, 0.5)
    slope_seg_neg  <- y0 - slope_run*m 
    slope_seg_negw <- y0w - slope_runw*mw
    slope_seg_pos  <- y0 + slope_run*m 
    slope_seg_posw <- y0w + slope_runw*mw
    
    # Data frame to hold slope segments for plotting
    def_segments_slopes <- data.frame(
      slope_seg_neg_x = tpoint - slope_run,
      slope_seg_pos_x = tpoint + slope_run,
      slope_seg_neg_y = slope_seg_neg,
      slope_seg_pos_y = slope_seg_pos
    )
    def_segments_slopesw <- data.frame(
      slope_seg_neg_x = tpointw - slope_runw,
      slope_seg_pos_x = tpointw + slope_runw,
      slope_seg_neg_y = slope_seg_negw,
      slope_seg_pos_y = slope_seg_posw
    )
    
    # Data frame to hold rate segments for plotting
    def_segments_rates <- data.frame(
      x0 = c(0, tpoint) - max(x)*0.1,
      x1 = c(tpoint, max(x)) + max(x)*0.1,
      y0 = Rt,
      y1 = Rt
    )
    def_segments_ratesw <- data.frame(
      x0 = c(0, tpointw) - max(x)*0.1,
      x1 = c(tpointw, max(x)) + max(x)*0.1,
      y0 = Rtw,
      y1 = Rtw
    )
    
    # Compute y limits
    ylower <- min(
      min(c(
        def_segments_slopes$slope_seg_neg_y, def_segments_slopes$slope_seg_pos_y,
        def_segments_slopesw$slope_seg_neg_y, def_segments_slopesw$slope_seg_pos_y)),
      -mean(y)*0.05
    ) 
    yupper <- max(
      max(c(
        def_segments_slopes$slope_seg_neg_y, def_segments_slopes$slope_seg_pos_y,
        def_segments_slopesw$slope_seg_neg_y, def_segments_slopesw$slope_seg_pos_y)),
      max(y)*1.2
    )
    
    # Make plot
    demo_plot_warpedsigmoid <- ggplot(df) +
      geom_line(aes(x = x, y = y, color = type), linewidth = 1.5) +  
      geom_vline(xintercept = tpoint,  linetype = "dashed", color = "red4", linewidth = 1) +
      geom_vline(xintercept = tpointw, linetype = "dashed", color = "red",  linewidth = 1) +
      ylim(ylower, yupper) +
      coord_fixed() +
      geom_segment(
        data  = def_segments_rates,
        aes(x = x0,              xend = x1,               y = y0,              yend = y1),
        color = "darkgray",  linetype = "dashed", linewidth = 1) +
      geom_segment(
        data  = def_segments_ratesw,
        aes(x = x0,              xend = x1,               y = y0,              yend = y1),
        color = "gray",      linetype = "dashed", linewidth = 1) +
      geom_segment(
        data  = def_segments_slopes,
        aes(x = slope_seg_neg_x, xend = slope_seg_pos_x,  y = slope_seg_neg_y, yend = slope_seg_pos_y),
        color = "blue4",     linetype = "dashed", linewidth = 0.75) + 
      geom_segment(
        data  = def_segments_slopesw,
        aes(x = slope_seg_neg_x, xend = slope_seg_pos_x,  y = slope_seg_neg_y, yend = slope_seg_pos_y),
        color = "blue",      linetype = "dashed", linewidth = 0.75) +
      labs(
        x     = "x",
        y     = expression(Psi * "(x, r, s, p)"),
        title = "Wisp Sigmoid Function, Warped",
        color = "Type"
      )  +
      scale_color_manual(
        values = c("black", "orange3")
      ) +
      theme_minimal(base_size = 16) +
      theme(
        plot.title       = element_text(size = title_size, hjust = 0.5),
        axis.title       = element_text(size = axis_size),
        axis.text        = element_text(size = axis_size),
        legend.title     = element_text(size = legend_size),
        legend.text      = element_text(size = legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      ) 
    
    if (return_plots) {
      return(
        list(
          demo_plot_warpfunction  = demo_plot_warpfunction,
          demo_plot_warpedsigmoid = demo_plot_warpedsigmoid
        )
      )
    }
    
    grid.arrange(demo_plot_warpfunction, demo_plot_warpedsigmoid, ncol = 1)
    
  }

#' Make plot demonstrating how the wisp function is determined by the Rt, slope, and tpoint parameters
#' 
#' This function takes user-provided values for wisp function parameters and produces a panel of plots showing how the wisp model is determined by the Rt, slope, and tpoint parameters.
#' 
#' @param r Numeric, upper asymptote for logistic (must be a single value).
#' @param s Numeric, slope scalar at inflection point (must be a single value).
#' @param Rt Numeric vector, rate parameters for the wisp function. Degree of the wisp model will be length of this vector minus 1.
#' @param tslope Numeric vector, slope scalars for the wisp function. Must be one less than the length of Rt.
#' @param tpoint Numeric vector, transition points for the wisp function. Must be one less than the length of Rt.
#' @param return_plots Logical, if true, returns two separate plots; otherwise, returns nothing and prints combined plot
#' @return Nothing. A ggplot object is printed to console.
#' @examples
#' sigmoid_plots <- demo_sigmoid_plots(return_plots = TRUE)
#' names(sigmoid_plots)
#' @export
demo_sigmoid_plots <- function(
    r            = 4,  
    s            = 1,   
    Rt           = c(6, 3, 0.2, 6) * 4.65,  
    tslope       = c(0.4, 0.75, 1), 
    tpoint       = c(15, 38, 80), 
    return_plots = FALSE
  ) {
    
    # Font sizes 
    label_size  <- 5.5
    title_size  <- 20 
    axis_size   <- 12 
    legend_size <- 10
    
    # Check inputs
    if (length(Rt) != length(tslope) + 1) {
      stop("Rt must be one element longer than tslope")
    }
    if (length(tslope) != length(tpoint)) {
      stop("tslope must be the same length as tpoint")
    }
    if (length(r) != 1) {
      stop("r must be a single value for upper asymptote")
    }
    if (length(s) != 1) {
      stop("s must be a single value for slope scalar at inflection point")
    }
    
    # Plot 1, logistic function ####
    
    # Construct logistic curve
    n                   <- 1000
    x                   <- seq(-10, 10, length.out = n)
    y                   <- rep(NA, n)
    for (i in 1:n) y[i] <- sigmoid_stable_R(-x[i]*s)*r
    df                  <- data.frame(x = x, y = y)
    
    # Compute slope at inflection point (y0)
    y0 <- sigmoid_stable_R(-0*s)*r
    m  <- s*(y0*r - y0*y0)/r
    m  <- -m # ... flip because the x axis was flipped
    
    # Make line segment to show slope at inflection point
    slope_run     <- r/s
    slope_seg_neg <- y0 - slope_run*m
    slope_seg_pos <- y0 + slope_run*m
    
    # Data frame to hold segment for plotting
    df_segments <- data.frame(
      slope_seg_neg_x = -slope_run,
      slope_seg_pos_x = slope_run,
      slope_seg_neg_y = slope_seg_neg,
      slope_seg_pos_y = slope_seg_pos
    )
    
    # Plot logistic function 
    demo_plot_logistic <- ggplot(df, aes(x = x, y = y)) +
      geom_line(linewidth = 1.5)  +
      coord_fixed() +
      geom_hline(yintercept = r, linetype = "dashed", color = "darkgray", linewidth = 1) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "darkgray", linewidth = 1) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "red4",     linewidth = 1) +
      geom_segment(
        data = df_segments,
        aes(x = slope_seg_neg_x, xend = slope_seg_pos_x, y = slope_seg_neg_y, yend = slope_seg_pos_y),
        color = "blue4", linetype = "dashed", linewidth = 0.75) + 
      annotate("text", x = -7, y = r+0.75, label = "upper asymptote",  size = label_size, color = "black") +
      annotate("text", x = 7,  y = -0.75,  label = "lower asymptote",  size = label_size, color = "black") +
      annotate("text", x = 3,  y = r+0.75, label = "inflection point", size = label_size, color = "red4" ) +
      annotate("text", x = -2, y = r+1,    label = "slope",            size = label_size, color = "blue4", angle = atan(m)*57.3) +
      labs(
        x     = "x",
        y     = expression(psi * "(x, r, s)"),
        title = "The Logistic Function"
      )  +
      theme_minimal(base_size = 16) +
      theme(
        plot.title       = element_text(size = title_size, hjust = 0.5),
        axis.title       = element_text(size = axis_size),
        axis.text        = element_text(size = axis_size),
        legend.title     = element_text(size = legend_size),
        legend.text      = element_text(size = legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    # Plot 2, poly-sigmoid function ####
    
    # Construct poly-sigmoid curve 
    x   <- seq(0, 100, length.out = n)
    y   <- rep(NA, n)
    deg <- length(Rt)-1
    for (i in 1:n) y[i] <- poly_sigmoid_R(
      x[i],   # input 
      deg,    # degree 
      Rt,     # Rates
      tslope, # slope scalars
      tpoint  # inflection points
    )
    df <- data.frame(x = x, y = y)
    
    # Compute slopes 
    m <- tslope 
    for (i in 1:length(tslope)) {
      m[i] <- m[i] * (Rt[i+1] - Rt[i]) / 4
    }
    
    # Make line segments to show slopes
    y0 <- tpoint 
    for (i in 1:length(y0)) {
      y0[i] <- poly_sigmoid_R(
        y0[i],  # input 
        deg,    # degree 
        Rt,     # Rates
        tslope, # slope scalars
        tpoint  # inflection points
      )
    }
    slope_run     <- ((max(y)-min(y))/abs(diff(Rt))) * 3 + c(6, 0, 0.5)
    slope_seg_neg <- y0 - slope_run*m 
    slope_seg_pos <- y0 + slope_run*m 
    
    # Data frame to hold slope segments for plotting
    def_segments_slopes <- data.frame(
      slope_seg_neg_x = tpoint - slope_run,
      slope_seg_pos_x = tpoint + slope_run,
      slope_seg_neg_y = slope_seg_neg,
      slope_seg_pos_y = slope_seg_pos
    )
    
    # Data frame to hold rate segments for plotting
    def_segments_rates <- data.frame(
      x0 = c(0, tpoint) - max(x)*0.1,
      x1 = c(tpoint, max(x)) + max(x)*0.1,
      y0 = Rt,
      y1 = Rt
    )
    
    # Compute y limits
    ylower <- min(
      min(c(def_segments_slopes$slope_seg_neg_y, def_segments_slopes$slope_seg_pos_y)),
      -mean(y)*0.05
    ) 
    yupper <- max(
      max(c(def_segments_slopes$slope_seg_neg_y, def_segments_slopes$slope_seg_pos_y)),
      max(y)*1.2
    )
    
    # Compute block midpoints 
    block_midpoints <- c(0, tpoint) 
    block_midpoints <- block_midpoints + diff(c(block_midpoints, max(x)))/2
    
    # Make plot
    demo_plot_sigmoid <- ggplot(df, aes(x = x, y = y)) +
      geom_line(linewidth = 1.5) +  
      geom_vline(xintercept = tpoint, linetype = "dashed", color = "red4", linewidth = 1) +
      ylim(ylower, yupper) +
      coord_fixed() +
      geom_segment(
        data = def_segments_rates,
        aes(x = x0, xend = x1, y = y0, yend = y1),
        color = "darkgray", linetype = "dashed", linewidth = 1) +
      geom_segment(
        data = def_segments_slopes,
        aes(x = slope_seg_neg_x, xend = slope_seg_pos_x, y = slope_seg_neg_y, yend = slope_seg_pos_y),
        color = "blue4", linetype = "dashed", linewidth = 0.75) + 
      annotate("text", x = block_midpoints,     y = Rt+mean(Rt)*0.15, label = paste("rate", 1:length(Rt)),        size = label_size, color = "black") +
      annotate("text", x = tpoint-max(x)*0.08,  y = -max(y)*0.1,      label = paste("t-point", 1:length(tpoint)), size = label_size, color = "red4" ) +
      annotate("text", x = tpoint-max(x)*0.035, y = y0*0.95,          label = paste("slope", 1:length(tslope)),   size = label_size, color = "blue4", angle = atan(m)*57.3) +
      labs(
        x     = "x",
        y     = expression(Psi * "(x, r, s, p)"),
        title = "The Wisp Sigmoid Function"
      )  +
      theme_minimal(base_size = 16) +
      theme(
        plot.title       = element_text(size = title_size, hjust = 0.5),
        axis.title       = element_text(size = axis_size),
        axis.text        = element_text(size = axis_size),
        legend.title     = element_text(size = legend_size),
        legend.text      = element_text(size = legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    if (return_plots) {
      return(
        list(
          demo_plot_logistic = demo_plot_logistic,
          demo_plot_sigmoid  = demo_plot_sigmoid
        )
      )
    }
    
    grid.arrange(demo_plot_logistic, demo_plot_sigmoid, ncol = 1)
    
  }
