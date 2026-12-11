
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
#' @param plot.settings List, settings for plots to make. Besides controlling the live preview plots printed
#'   during this fit, most of these (all but \code{print.plots}) are also stored on the returned model and used
#'   as the defaults for \code{\link{plot.wisp}} (e.g. \code{plot(model, type = "ratecount")}) when re-plotting it
#'   later, unless overridden there. Settings, including: \itemize{
#'    \item \code{print.plots} = TRUE: Logical indicating whether to print plots as they are produced during the model fit. 
#'    \item \code{dim.bounds} = Vector of bins; if non-empty, rate-count plots will plot vertical dot-dashed lines as these coordinates to indicate a prior-known boundary along the spatial dimension. Note that these values are not used in any way during the model fit itself. 
#'    \item \code{log.scale} = False: Logical indicating whether plots should show the log of expression-rate values (plus 1). 
#'    \item \code{splitting_factor} = c(): Name of a fixed-effect factor. Must be either empty or length 1. If provided, rate-count and time-series plots will determine the color hue of treatment levels by the value of this fixed-effect in that level. Within splitting factor levels, the other fixed-effect factor level determines color brightness. Note that this splitting-factor color scheme only has an effect if there are exactly two fixed-effect levels (one of which can be a time series, but the splitting factor itself cannot be a time series). 
#'    \item \code{CI_style} = TRUE: Logical indicating whether rate-count plots should show (TRUE:) predicted treatment-level expression rates free of individual effects plus shading showing 95% confidence invervals, or (FALSE:) observed data as points, plus fitted treatment-level expression rates for both individual samples and predictions free of individual effects. 
#'    \item \code{splitting_factor_colors} = c(120, 240): Vector of two integers (range 0:360) giving the hue of each level of the splitting factor. 
#'    \item \code{label_size}, \code{title_size}, \code{axis_size}, \code{legend_size}, \code{count_size}: Controls for plot element sizes. 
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
    plotset <- list(
      print.plots             = TRUE,
      dim.bounds              = c(), 
      log.scale               = FALSE,
      splitting_factor        = c(),
      CI_style                = TRUE,
      splitting_factor_colors = c(120, 240), 
      label_size              = 5.5,
      title_size              = 20,
      axis_size               = 12, 
      legend_size             = 10,
      count_size              = 1.5,
      count_jitter            = 0.5,
      count.alpha.ran         = 0.25,
      count.alpha.none        = 0.25,
      pred.alpha.ran          = 0.9,
      pred.alpha.none         = 1.0
    )
    # ... check that provided plot.settings is a list with valid names 
    plot.settings.names <- check_list(plot.settings, plotset)
    # ... check and load values 
    for (s in names(plot.settings)) {
      plotset[[s]] <- plot.settings[[s]]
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
        .snk_print_var_list("Plot settings",       plotset,  vert = TRUE, end_breaks = 1)
        .snk_print_var_list("MCMC settings",       MCMCset,  vert = TRUE, end_breaks = 1)
        .snk_print_var_list("Variable dictionary", vars,     vert = TRUE, end_breaks = 1)
        .snk_print_table("Parsed data",            data,                  end_breaks = 0)
      }
      
    } else {
      
      if (verbose) {
        .snk_report("Parsing data and settings for wisp model", initial_breaks = 1)
        .snk_horizontal_rule(reps = .snk_simple_break_reps,                end_breaks = 1)
        .snk_print_var_list("Model settings",      sets,     vert = TRUE, end_breaks = 1)
        .snk_print_var_list("Plot settings",       plotset,  vert = TRUE, end_breaks = 1)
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
      .plot_ratecount(
        wisp.results       = results,
        log.scale          = plotset$log.scale,
        print.plots        = plotset$print.plots,
        CI_style           = plotset$CI_style,
        dim.boundaries     = plotset$dim.bounds,
        count.alpha.none   = plotset$count.alpha.none,
        count.alpha.ran    = plotset$count.alpha.ran,
        pred.alpha.none    = plotset$pred.alpha.none,
        pred.alpha.ran     = plotset$pred.alpha.ran,
        verbose            = verbose
      )

      # Make timeseries plots (same: side-effect only, not stored)
      if (any(timeseries_mask)) {
        .plot_timeseries(
          wisp.results     = results,
          splitting_factor = plotset$splitting_factor,
          log.scale        = plotset$log.scale,
          print.plots      = plotset$print.plots,
          verbose          = verbose
        )
      }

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

        .plot_MCMC_walks(
          wisp.results   = results,
          print.plots    = plotset$print.plots,
          verbose        = verbose
        )

        # Plot normality comparison of MCMC and bootstrap estimates
        if (bootstraps.num != 0) {
          .plot_MCMC_bs_comparison(
            wisp.results = results,
            print.plots  = plotset$print.plots,
            verbose      = verbose
          )
        }

      }

      # Plot effect parameter distribution
      .plot_effect_dist(
        wisp.results     = results,
        print.plots      = plotset$print.plots,
        verbose          = verbose
      )

      # Make rate plots
      .plot_ratecount(
        wisp.results     = results,
        log.scale        = plotset$log.scale,
        print.plots      = plotset$print.plots,
        CI_style         = plotset$CI_style,
        dim.boundaries   = plotset$dim.bounds,
        count.alpha.none = plotset$count.alpha.none,
        count.alpha.ran  = plotset$count.alpha.ran,
        pred.alpha.none  = plotset$pred.alpha.none,
        pred.alpha.ran   = plotset$pred.alpha.ran,
        verbose          = verbose
      )

      # Make timeseries plots
      if (any(timeseries_mask)) {
        .plot_timeseries(
          wisp.results     = results,
          splitting_factor = plotset$splitting_factor,
          log.scale        = plotset$log.scale,
          print.plots      = plotset$print.plots,
          verbose          = verbose
        )
      }

      # Make parameter plots (side-effect only, not stored -- see note above; kept here,
      # unconditionally, even though its return value is discarded, because .plot_parameters()
      # draws from the global RNG stream (see R/wspmm.R) to downsample points for its violin
      # plots, so skipping this call would shift the RNG stream state at the point wisp()
      # returns relative to prior releases, silently changing any RNG-sensitive computation a
      # caller runs afterward on the returned model)
      if (verbose) .snk_report_progress("Making parameter plots")
      invisible(
        lapply(
          results$grouping.variables$species.lvls,
          function(sps) {
            .plot_parameters(
              wisp.results = results,
              species      = sps,
              verbose      = FALSE
            )
          }
        )
      )

      # Print summary plots
      if (plotset$print.plots) {
        .plot_species_summary(
          wisp.results = results,
          contexts     = c(),
          species      = c(),
          verbose      = verbose
        )
      }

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

# Plotting methods #####################################################################################################
#
# plot.wisp(), immediately below, is the real, exported S3 method for plotting wisp() results. It dispatches on the
# "wisp" class via a `type` argument, replacing the old per-plot dotted names that only *looked* like S3 methods
# but never were, since wisp() used to return a plain, unclassed list (see vignettes/articles/release_notes.Rmd
# for the full old-name to type mapping). The functions after it are now internal helpers (leading dot, @noRd)
# that plot.wisp() forwards to; they are not part of the public API and should not be called directly by users.

#' Plot a fitted wisp model
#'
#' S3 method for plotting the results returned by \code{\link{wisp}}. This is the single public entry point for all
#' wisp plotting: pick which plot to make with \code{type}, and pass that plot's own extra arguments through
#' \code{...}. (This replaces the pre-2.6.0 API, where each plot had its own dotted, \code{plot.*}-named function
#' that looked like an S3 method but never was, since \code{wisp()} results used to be plain, unclassed lists; see
#' \code{vignette("release_notes", package = "wispack")} for the old-name to \code{type} mapping.)
#'
#' For \code{type \%in\% c("ratecount", "timeseries")}, several of that type's own arguments (see the sections
#' below) default to the \code{plot.settings} the model was originally fit with (\code{object$plot.settings}; see
#' the \code{plot.settings} argument of \code{\link{wisp}}) rather than to a fixed value, so re-plotting a model
#' reuses its own settings unless overridden here via \code{...}. This matches how \code{type = "species.summary"}
#' already rebuilds its rate-count plot, and how every plot's cosmetic sizing/color settings (\code{label_size},
#' \code{title_size}, \code{axis_size}, \code{legend_size}, \code{count_size}, \code{count_jitter}, and
#' \code{splitting_factor_colors}) are always read live from \code{object$plot.settings}, for every \code{type}.
#' \code{plot.settings$print.plots} is the one exception: per its own documentation, it only controls the live
#' preview plots printed during the original \code{wisp()} fit, not this function's own \code{print.plots}
#' argument (below), which defaults to \code{TRUE} regardless.
#'
#' @param x List, output of the \code{\link{wisp}} function (an object of class \code{"wisp"}).
#' @param type Character string, which plot to make. Defaults to \code{"ratecount"}. One of: \itemize{
#'    \item \code{"ratecount"}: plot the fitted model and observed data (counts) together for visual comparison, optionally with independent block boundaries. Set \code{decompose = TRUE} to instead plot the individual pieces of this plot, for a single species, separately. See the "ratecount" section below for its extra arguments.
#'    \item \code{"timeseries"}: plot timeseries effects, separated by a splitting factor (e.g., hemisphere). See the "timeseries" section below.
#'    \item \code{"parameters"}: violin (or bar) plots of the fitted wisp parameters, including confidence intervals if available. See the "parameters" section below.
#'    \item \code{"effect.dist"}: histograms of the fitted parameters. See the "effect.dist" section below.
#'    \item \code{"species.summary"}: rate-count, residual, and parameter plots for one species level, combined on one plot. See the "species.summary" section below.
#'    \item \code{"MCMC.walks"}: sampling of random walks and negative log likelihood from MCMC simulations. See the "MCMC.walks" section below.
#'    \item \code{"MCMC.bs.comparison"}: visually compare normality and autocorrelation of bootstrap and MCMC parameter estimates. See the "MCMC.bs.comparison" section below.
#' }
#' @param print.plots Logical, defaults to TRUE. If TRUE, prints the plot(s) to the current graphics device as they are built; if FALSE, only returns them (without printing). Forwarded to every \code{type} except \code{"species.summary"}, which has no print-control of its own and always prints its combined plot (see the "species.summary" section below).
#' @param verbose Logical, defaults to TRUE. If TRUE, prints updates about the plotting process. Forwarded to every \code{type}.
#' @param species Character vector, or the string \code{"all"} (the default), giving which species level(s) to include. \code{"all"} is translated internally to \code{c()}, this package's own "no filter, include everything" convention. Only forwarded to \code{type \%in\% c("ratecount", "timeseries", "parameters", "species.summary")}, since only those underlying plotting functions have a \code{species} argument; passing a non-default \code{species} for any other \code{type} raises a warning and is otherwise ignored. When \code{decompose = TRUE}, \code{species} must resolve to exactly one species level (i.e. not \code{"all"}, and not a multi-element vector), or a clear error is raised.
#' @param decompose Logical, defaults to FALSE. Only meaningful when \code{type = "ratecount"}; if TRUE, plots the individual pieces of the rate-count plot (data points only, fit lines only, and data points plus fit lines for individual random levels) for a single species separately, instead of the ordinary combined rate-count plot. This replaces the pre-2.6.0 \code{type = "decomposition"} (see \code{vignette("release_notes", package = "wispack")}). Setting \code{decompose = TRUE} for any other \code{type} is an error.
#' @param ... Additional arguments passed on to the plotting function selected by \code{type}; see the sections below for each type's own arguments.
#' @return The return value depends on \code{type}; see the sections below. Most types return a list of ggplot objects, except \code{type = "species.summary"}, which returns nothing (plots are printed to the current graphics device) and \code{type = "MCMC.walks"}, which returns \code{NULL} early if the model has no MCMC sampling.
#'
#' @section ratecount:
#' Takes wisp model results (a fitted line) and observed data (counts) and plots them together for visual comparison. Can also include independent block boundaries for comparison if provided. With \code{decompose = TRUE}, instead returns the individual pieces of this plot (data points only, fit lines only, and data points plus fit lines for individual random levels) for a single species, plotted separately; \code{species} must then resolve to exactly one species level, or a clear error is raised.
#' \itemize{
#'    \item \code{log.scale} Logical, if TRUE, plots rates and counts on a log scale; if FALSE, plots raw rates and counts. Defaults to the model's \code{plot.settings$log.scale} (see \code{\link{wisp}}).
#'    \item \code{CI_style} Logical, if TRUE, plots predicted lines with confidence interval style shading; if FALSE, plots predicted lines as solid lines with random levels and data points. Defaults to the model's \code{plot.settings$CI_style}. Ignored when \code{decompose = TRUE}.
#'    \item \code{dim.boundaries} Numeric vector, independent block boundaries to plot for comparison. Defaults to the model's \code{plot.settings$dim.bounds}. If empty, the argument is ignored.
#'    \item \code{y.lim} Numeric vector of length 2, limits for the y-axis of the plots. If NA (plain ratecount) or NULL (\code{decompose = TRUE}), defaults to automatic limits.
#'    \item \code{count.alpha.none} Numeric, transparency for count points when random level is "none". Defaults to the model's \code{plot.settings$count.alpha.none}; if that is NA, falls back to 0.25. Ignored when \code{decompose = TRUE}.
#'    \item \code{count.alpha.ran} Numeric, transparency for count points when random level is not "none". Defaults to the model's \code{plot.settings$count.alpha.ran}; if that is NA, falls back to 0.25. Ignored when \code{decompose = TRUE}.
#'    \item \code{pred.alpha.none} Numeric, transparency for predicted lines when random level is "none". Defaults to the model's \code{plot.settings$pred.alpha.none}; if that is NA, falls back to 1.0. Ignored when \code{decompose = TRUE}.
#'    \item \code{pred.alpha.ran} Numeric, transparency for predicted lines when random level is not "none". Defaults to the model's \code{plot.settings$pred.alpha.ran}; if that is NA, falls back to 0.9. Ignored when \code{decompose = TRUE}.
#'    \item \code{rans.to.print} Character vector, list of random levels to include on each species plot. If c(), all random levels are included. Ignored when \code{decompose = TRUE}.
#' }
#' Returns a list of ggplot objects for rate-count plots (or, with \code{decompose = TRUE}, for the decomposed rate-count plots).
#'
#' @section timeseries:
#' Plots timeseries effects from wisp results, separated by a splitting factor (e.g., hemisphere).
#' \itemize{
#'    \item \code{splitting_factor} Character string, the name of the fixed effect by which to split the timeseries. Defaults to the model's \code{plot.settings$splitting_factor}. If empty, c(), the first non-timeseries fixed effect is used. If "none", will not split.
#'    \item \code{tertiary_effects} Character vector, or NULL (default). Any fixed effects besides \code{timeseries} and the splitting factor are pruned down to a single level before rates are reconstructed (otherwise treatments belonging to different levels of those extra fixed effects would be mixed together). If NULL, each such fixed effect is pruned down to its reference level. Otherwise, for each additional fixed effect, if one of the levels named in \code{tertiary_effects} matches one of its levels, that level is used instead of the reference level.
#'    \item \code{log.scale} Logical, if TRUE, plots rates and counts on a log scale; if FALSE, plots raw rates and counts. Defaults to the model's \code{plot.settings$log.scale}.
#' }
#' Returns a list of ggplot objects for timeseries plots.
#'
#' @section parameters:
#' Makes nicely formatted violin (or bar) plots of the fitted wisp parameters, including confidence intervals if stat information is available.
#' \itemize{
#'    \item \code{violin} Logical, if TRUE, plots violin plots for each parameter; if FALSE, uses bar plots.
#'    \item \code{species.classes} List, a list of character vectors specifying which species levels to include together in plots. If NULL, all species levels are plotted separately.
#'    \item \code{mc_type} Character string, type of model component to plot ("rate", "tpoint", "tslope"). If NULL, all model components are plotted.
#' }
#' Returns a list of ggplot objects for parameter plots.
#'
#' @section effect.dist:
#' Makes nicely formatted histograms of fitted parameters from wisp results. Has no \code{species} argument; \code{species} is ignored (with a warning) if set to a non-default value for this type.
#' Returns a list of ggplot objects containing histograms of fitted parameters.
#'
#' @section species.summary:
#' Summarizes all important information (rate-count, residual, and parameter plots) for one or more individual species levels, each on one combined plot. Note that \code{wisp()} does not store built plot objects on its return value, so this always rebuilds the rate-count, residual, and parameter plots it needs fresh from \code{x} rather than reading them back from a stored \code{$plots} field. Unlike every other \code{type}, this one has no \code{print.plots} argument of its own and always prints its combined plots to the current graphics device; the dispatcher's \code{print.plots} argument has no effect here.
#' \itemize{
#'    \item \code{contexts} Character vector, optional, specifies which context levels to summarize. Defaults to all.
#' }
#' Returns nothing; plots are printed to the current graphics device.
#'
#' @section MCMC.walks:
#' Makes nicely formatted plots of the random walks and (normalized) negative log likelihood sampled during MCMC simulation. Returns \code{NULL} early if the model has no MCMC sampling (i.e. \code{x$sample.params.MCMC} is empty/NULL). Has no \code{species} argument; \code{species} is ignored (with a warning) if set to a non-default value for this type.
#' \itemize{
#'    \item \code{low_samples} Integer, number of low-value parameters to plot. Defaults to 10.
#' }
#' Returns a list of ggplot objects containing plots of walks for low-value parameters, high-value parameters, and normalized negative log likelihood (or \code{NULL}, see above).
#'
#' @section MCMC.bs.comparison:
#' Allows for visual comparison of the parameter estimates from bootstrapping vs MCMC simulation. Shows density for ten representative parameters from bootstrapping and MCMC walk, the distributions of Shapiro-Wilk p-values for bootstrapping vs MCMC walks, and the density of autocorrelation results for bootstrapping vs MCMC walks. Has no \code{species} argument; \code{species} is ignored (with a warning) if set to a non-default value for this type.
#' \itemize{
#'    \item \code{ran.seed} Integer, random seed for reproducibility. Defaults to 1234. If NULL, no seed set.
#' }
#' Returns a list of ggplot objects containing plots of representative parameter distributions, Shapiro-Wilk normality test results, and autocorrelation plots for bootstrap and MCMC parameter estimates.
#'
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
#' rc <- plot(model, type = "ratecount", print.plots = FALSE, verbose = FALSE)
#' names(rc)
#' @method plot wisp
#' @export
plot.wisp <- function(x, type = "ratecount", print.plots = TRUE, verbose = TRUE, species = "all", decompose = FALSE, ...) {

  type <- match.arg(
    type,
    choices = c(
      "ratecount", "timeseries", "parameters", "effect.dist",
      "species.summary", "MCMC.walks", "MCMC.bs.comparison"
    ),
    several.ok = FALSE
  )

  if (decompose && type != "ratecount") {
    stop("decompose = TRUE is only valid when type = \"ratecount\"")
  }

  # Translate the "all" sentinel to this package's own c()-means-everything convention.
  species.resolved <- species
  if (identical(species, "all")) species.resolved <- c()

  # species is only accepted by a subset of the underlying plotting functions; warn (rather than
  # error) if the caller asked for a non-default species on a type that has no species argument.
  species.aware.types <- c("ratecount", "timeseries", "parameters", "species.summary")
  if (!identical(species, "all") && !(type %in% species.aware.types)) {
    warning(
      "species was set to a non-default value, but type = \"", type, "\" has no species argument of its own; ",
      "species is being ignored for this plot."
    )
  }

  switch(
    type,
    ratecount = if (decompose) {
      if (length(species.resolved) != 1) {
        stop(
          "plot(model, type = \"ratecount\", decompose = TRUE) requires species to resolve to exactly one ",
          "species level (got ", length(species.resolved), "). Pass a single species name, not \"all\" and ",
          "not a multi-element vector."
        )
      }
      # Default log.scale/dim.boundaries to the plot.settings recorded on the model at fit time (see the
      # wisp() plot.settings argument), overridable here via ...; matches what .plot_species_summary already
      # does when it rebuilds a (non-decomposed) rate-count plot.
      args <- utils::modifyList(
        list(log.scale = x$plot.settings$log.scale, dim.boundaries = x$plot.settings$dim.bounds),
        list(...)
      )
      do.call(
        .plot_ratecount_decomposed,
        c(list(wisp.results = x, species = species.resolved, print.plots = print.plots, verbose = verbose), args)
      )
    } else {
      args <- utils::modifyList(
        list(
          log.scale        = x$plot.settings$log.scale,
          CI_style         = x$plot.settings$CI_style,
          dim.boundaries   = x$plot.settings$dim.bounds,
          count.alpha.none = x$plot.settings$count.alpha.none,
          count.alpha.ran  = x$plot.settings$count.alpha.ran,
          pred.alpha.none  = x$plot.settings$pred.alpha.none,
          pred.alpha.ran   = x$plot.settings$pred.alpha.ran
        ),
        list(...)
      )
      do.call(
        .plot_ratecount,
        c(list(wisp.results = x, species = species.resolved, print.plots = print.plots, verbose = verbose), args)
      )
    },
    timeseries = {
      # Default splitting_factor/log.scale to the model's own plot.settings, overridable via ...
      args <- utils::modifyList(
        list(splitting_factor = x$plot.settings$splitting_factor, log.scale = x$plot.settings$log.scale),
        list(...)
      )
      do.call(
        .plot_timeseries,
        c(list(wisp.results = x, species = species.resolved, print.plots = print.plots, verbose = verbose), args)
      )
    },
    parameters = .plot_parameters(
      wisp.results = x, species = species.resolved, print.plots = print.plots, verbose = verbose, ...
    ),
    effect.dist = .plot_effect_dist(
      wisp.results = x, print.plots = print.plots, verbose = verbose, ...
    ),
    species.summary = .plot_species_summary(
      wisp.results = x, species = species.resolved, verbose = verbose, ...
    ),
    MCMC.walks = .plot_MCMC_walks(
      wisp.results = x, print.plots = print.plots, verbose = verbose, ...
    ),
    MCMC.bs.comparison = .plot_MCMC_bs_comparison(
      wisp.results = x, print.plots = print.plots, verbose = verbose, ...
    )
  )

}

#' @param wisp.results List, output of the wisp function.
#' @param log.scale Logical, if TRUE, plots rates and counts on a log scale; if FALSE, plots raw rates and counts.
#' @param CI_style Logical, if TRUE, plots predicted lines with confidence interval style shading; if FALSE, plots predicted lines as solid lines with random levels and data points
#' @param dim.boundaries Numeric vector, independent block boundaries to plot for comparison. If empty, the argument is ignored.
#' @param print.plots Logical, if TRUE, prints plots; if FALSE, only returns plots in list without printing any.
#' @param y.lim Numeric vector of length 2, limits for the y-axis of the plots. If NA, defaults to automatic limits.
#' @param count.alpha.none Numeric, transparency for count points when random level is "none". If left NA, defaults to 0.25.
#' @param count.alpha.ran Numeric, transparency for count points when random level is not "none". If left NA, defaults to 0.25.
#' @param pred.alpha.none Numeric, transparency for predicted lines when random level is "none". If left NA, defaults to 1.0.
#' @param pred.alpha.ran Numeric, transparency for predicted lines when random level is not "none". If left NA, defaults to 0.9.
#' @param rans.to.print Character vector, list of random levels to include on each species plot. If c(), all random levels are included.
#' @param species Character vector, list of species levels to plot. If c(), all species levels are plotted.
#' @param verbose Logical, if TRUE, prints updates about the plotting process.
#' @return List of ggplot objects for rate-count plots.
#' @noRd
.plot_ratecount <- function(
    wisp.results,
    log.scale        = FALSE,
    CI_style         = TRUE,
    dim.boundaries   = c(),
    print.plots      = FALSE,
    y.lim            = NA,
    count.alpha.none = NA, 
    count.alpha.ran  = NA,
    pred.alpha.none  = NA,
    pred.alpha.ran   = NA,
    rans.to.print    = c(),
    species          = c(),
    verbose          = TRUE
  ) {
    
    if (verbose) .snk_report_progress("Making rate-count plots")
    
    # Set y-axis scale 
    pred.type    <- "pred"
    count.type   <- "count"
    if (log.scale) {
      pred.type  <- "pred.log"
      count.type <- "count.log"
    }
    
    # Grab data and run checks 
    df           <- wisp.results$count.data.summed 
    df$treatment <- as.factor(df$treatment)
    df$treatment <- relevel(df$treatment, ref = "ref")
    y_lab <- "Rate"
    if (pred.type == "pred.log") {
      y_lab      <- "Rate (log scale)"
    }
    if (sum(colnames(df) == pred.type)  == 0) stop("pred.type not found in count.data.summed")
    if (sum(colnames(df) == count.type) == 0) stop("count.type not found in count.data.summed")
    
    # Convert CI, if needed
    if (all(c("pred.low", "pred.high") %in% colnames(df))) {
      if (pred.type != "pred.log") {
        df[,"pred.low"]  <- exp(df[,"pred.low"]) - 1
        df[,"pred.high"] <- exp(df[,"pred.high"]) - 1
      }
    }
    
    # aes (aesthetics) settings 
    make_context_ref                              <- FALSE
    if (is.na(count.alpha.ran)) count.alpha.ran   <- 0.25
    if (is.na(count.alpha.none)) count.alpha.none <- 0.25
    if (is.na(pred.alpha.ran)) pred.alpha.ran     <- 0.9
    if (is.na(pred.alpha.none)) pred.alpha.none   <- 1.0
    if (length(rans.to.print) == 0) rans.to.print <- unique(df[,"ran"])
    if (length(species) == 0) {
      make_context_ref <- TRUE
      species          <- wisp.results$grouping.variables$species.lvls
    } 
    if (sum(df[,"ran"] == "none") == 0) {
      make_context_ref <- FALSE
    }
    count_size         <- wisp.results$plot.settings$count_size
    count_jitter       <- wisp.results$plot.settings$count_jitter
    ran_size           <- 0.75
    ran_linetype       <- "longdash"
    col_fixEff_ref     <- "black"
    boundary_linewidth <- 1
    boundary_linetype  <- "dotdash"
    boundary_color     <- "darkgray"
    tpoint_linewidth   <- 1
    tpoint_linetype    <- "dashed"
    
    # Make color palettes for species
    n_colors       <- length(wisp.results$grouping.variables$species.lvls)
    colors_hues    <- seq(0,360,length.out = n_colors + 1)[2:n_colors]
    species_colors <- colorspace::qualitative_hcl(
      n        = n_colors,
      h        = c(colors_hues[1], colors_hues[n_colors]),
      c        = 80,
      l        = 60,
      fixup    = TRUE,
      alpha    = 1,
      palette  = NULL,
      rev      = FALSE,
      register = ""
    )
    
    # Make color palettes for treatments
    n_fe                 <- length(wisp.results$fix$names)
    treatment_levels     <- wisp.results$treatment$names
    treatment_components <- wisp.results$treatment$components
    n_trt                <- length(treatment_components)
    treatment_components[[1]] <- wisp.results$fix$ref.lvl
    if (n_trt > 1) {
      for (trt in c(2:n_trt)) {
        for (rfi in seq_along(wisp.results$fix$ref.lvl)) {
          trt_refs_mask <- wisp.results$fix$treat.lvl[[rfi]] %in% wisp.results$treatment$components[[trt]]
          if (!any(trt_refs_mask)) {
            treatment_components[[trt]] <- c(treatment_components[[trt]], wisp.results$fix$ref.lvl[rfi])
          }
        }
        
      }
    }
    fe_lengths <- unlist(lapply(wisp.results$fix$lvls, length))
    if (length(fe_lengths) > 0) {
      non_ts <- wisp.results$fix$names[fe_lengths <= min(fe_lengths) & wisp.results$fix$names != "timeseries"]
      if (length(non_ts) > 1) {
        non_ts <- non_ts[1]
      }
      if (length(non_ts) > 0) {
        fix_lvls_ordered <- wisp.results$fix$lvls[c(non_ts, wisp.results$fix$names[wisp.results$fix$names != non_ts])]
        for (trt in c(1:n_trt)) {
          this_trt <- c()
          for (lvl in seq_along(fix_lvls_ordered)) {
            this_trt_mask <- fix_lvls_ordered[[lvl]] %in% treatment_components[[trt]]
            this_trt      <- c(this_trt, fix_lvls_ordered[[lvl]][this_trt_mask])
          }
          treatment_components[[trt]] <- this_trt
        }
      }
    }
    treatment_colors <- "black"
    # ... if > 2 fixed effects, use an unstructured color range
    if (n_fe > 2 || n_fe == 1) {
      n_hues      <- length(treatment_levels)
      n_colors    <- n_hues
      colors_hues <- seq(0,360,length.out = n_hues + 2)[2:(n_hues+1)]
      treatment_colors <- colorspace::qualitative_hcl(
        n        = n_colors,
        h        = c(colors_hues[1], colors_hues[n_colors]),
        c        = 80,
        l        = 60,
        fixup    = TRUE,
        alpha    = 1,
        palette  = NULL,
        rev      = FALSE,
        register = ""
      )
      names(treatment_colors)     <- treatment_levels
      names(treatment_components) <- treatment_levels
    } else if (n_fe > 0) {
      # ... structure colors by fixed effects
      if (sum(fe_lengths > 2) > 1) {
        stop("Error: More than one fixed effect has > 2 levels, cannot structure treatment colors by fixed effects")
      }
      n_base <- 1
      if (!is.null(fe_lengths)) {
        n_base <- max(fe_lengths)
      }
      fe1_colors <- colorspace::sequential_hcl(
        n        = n_base,
        h        = wisp.results$plot.settings$splitting_factor_colors[1],       # scale of 0:360
        c        = c(25, 75), # scale of 0:100
        l        = c(75, 40), # scale of 0:100
        fixup    = TRUE,
        alpha    = 1,
        palette  = NULL,
        rev      = FALSE,
        register = ""
      )
      fe2_colors <- colorspace::sequential_hcl(
        n        = n_base,
        h        = wisp.results$plot.settings$splitting_factor_colors[2],       # scale of 0:360
        c        = c(25, 75), # scale of 0:100
        l        = c(75, 40), # scale of 0:100
        fixup    = TRUE,
        alpha    = 1,
        palette  = NULL,
        rev      = FALSE,
        register = ""
      )
      treatment_colors <- c(
        c(fe1_colors[1], fe2_colors[1]),
        fe1_colors[2:n_base], fe2_colors[2:n_base]
      )
      names(treatment_colors)     <- treatment_levels
      names(treatment_components) <- treatment_levels
      new_order                   <- c(1, c(3:(n_base + 1)), 2, c((n_base + 2):(2 * n_base)))
      treatment_colors            <- treatment_colors[new_order]
      treatment_components        <- treatment_components[new_order]
      treatment_levels            <- treatment_levels[new_order]
    }
    
    # Create function for plotting reference and random effects
    plot_context_ref <- function(df, cxt) {
      
      # Reference-level filtering 
      ref_idx_cxt <- df[,"treatment"] == "ref" & df[,"context"] == cxt
      
      # Initial ggplot with jittered points from df
      plot <- ggplot() +
        geom_jitter(
          data = df[ref_idx_cxt & df[,"ran"] == "none", ], 
          aes(x = bin, y = .data[[count.type]], color = species), 
          width = count_jitter, height = 0, alpha = count.alpha.none, size = count_size, na.rm = TRUE
        ) +  
        geom_line(
          data = df[ref_idx_cxt & df[,"ran"] == "none", ],  
          aes(x = bin, y = .data[[pred.type]], color = species),
          linewidth = 2, alpha = pred.alpha.none, na.rm = TRUE
        ) +  
        labs(y = y_lab, x = "Bin", color = "species") +
        scale_colour_manual(values = species_colors ) +  
        theme_minimal() +
        theme(
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        ) +
        ggtitle(paste0("Reference level, ", cxt))
      
      # Add lines for random effects from df
      for (rl in seq_along(unique(df[,"ran"]))) {
        plot <- plot + 
          geom_jitter(
            data = df[ ref_idx_cxt & df[,"ran"] == rl, ], 
            aes(x = bin, y = .data[[count.type]], color = species), 
            width = count_jitter, height = 0, alpha = count.alpha.ran, size = count_size, na.rm = TRUE
          ) + 
          geom_line(
            data = df[ ref_idx_cxt & df[,"ran"] == rl, ],                
            aes(x = bin, y = .data[[pred.type]], color = species), 
            linetype = ran_linetype, linewidth = ran_size, alpha = pred.alpha.ran, na.rm = TRUE
          )  
      }
      
      if (length(dim.boundaries) > 0) {
        plot <- plot + geom_vline(
          xintercept = dim.boundaries, 
          color      = boundary_color, 
          linetype   = boundary_linetype, 
          linewidth  = boundary_linewidth, 
          na.rm      = TRUE
        )
        if (!is.null(names(dim.boundaries))) {
          plot <- plot + 
            geom_label(
              data = data.frame(
                x     = dim.boundaries,
                label = names(dim.boundaries)
              ),
              aes(x = x, y = Inf, label = label),
              vjust       = 1,
              hjust       = -0.2,
              color       = "gray30",
              fill        = "gray90",
              linewidth   = 0,
              size        = 0.4 * wisp.results$plot.settings$axis_size,
              inherit.aes = FALSE,
              fontface    = "bold"
            ) + 
            coord_cartesian(clip = "off") 
        }
      }
      
      plot <- plot +
        theme(
          plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        )
      
      return(plot)
      
    }
    
    # Create function for plotting fixed effects
    plot_context_fixEff <- function(df, cxt = c(), sps = c()) {
      
      # Grab index mask for this context-species level combination
      if (length(cxt) == 0 && length(sps) == 0) {
        gvf_idx_cxt <- rep(TRUE, nrow(df))
      } else if (length(cxt) == 0) {
        gvf_idx_cxt <- df[,"species"] == sps
      } else if (length(sps) == 0) {
        gvf_idx_cxt <- df[,"context"] == cxt
      } else {
        gvf_idx_cxt <- df[,"species"] == sps & df[,"context"] == cxt
      }
      
      # Grab index mask for case without random effects
      gvf_idx_cxt_noRanEff <- gvf_idx_cxt
      if (any(df[,"ran"] == "none")) {
        gvf_idx_cxt_noRanEff <- gvf_idx_cxt_noRanEff & df[,"ran"] == "none"
      }
      
      # Plot fixed effects for each treatment case / interaction, including baseline
      plot <- ggplot() 
      for (fe in seq_along(treatment_levels)) {
        
        # Grab this fixed-effect level
        fe_name <- treatment_levels[fe]
        
        # plot effect without random effects or points
        plot <- plot + 
          geom_line(
            data = df[gvf_idx_cxt_noRanEff & df[,"treatment"] == fe_name, ], 
            aes(x = bin, y = .data[[pred.type]], color = treatment), 
            linetype = "solid", linewidth = 1.5, alpha = pred.alpha.none, na.rm = TRUE
          ) +  
          labs(y = y_lab, x = "Bin") +
          theme_minimal() + 
          theme(
            panel.background = element_rect(fill = "white", colour = NA),
            plot.background  = element_rect(fill = "white", colour = NA)
          )
        
        if (!CI_style) {
          
          # plot effect with points
          plot <- plot + 
            geom_jitter(
              data = df[gvf_idx_cxt_noRanEff & df[,"treatment"] == fe_name, ], 
              aes(x = bin, y = .data[[count.type]], color = treatment), 
              width = count_jitter, height = 0, alpha = count.alpha.none, size = count_size, na.rm = TRUE
            ) +  
            labs(y = y_lab, x = "Bin") +
            theme_minimal() +
            theme(
              panel.background = element_rect(fill = "white", colour = NA),
              plot.background  = element_rect(fill = "white", colour = NA)
            )
          
          # plot effect with random effects 
          for (rl in rans.to.print) {
            if (!is.na(rl)) {
              plot <- plot + 
                geom_jitter(
                  data = df[gvf_idx_cxt & df[,"ran"] == rl & df[,"treatment"] == fe_name, ], 
                  aes(x = bin, y = .data[[count.type]], color = treatment), 
                  width = count_jitter, height = 0, alpha = count.alpha.ran, size = count_size, na.rm = TRUE
                ) + 
                geom_line(
                  data = df[ gvf_idx_cxt & df[,"ran"] == rl & df[,"treatment"] == fe_name, ],                
                  aes(x = bin, y = .data[[pred.type]], color = treatment), 
                  linetype = ran_linetype, linewidth = ran_size, alpha = pred.alpha.ran, na.rm = TRUE
                ) +
                theme(
                  panel.background = element_rect(fill = "white", colour = NA),
                  plot.background  = element_rect(fill = "white", colour = NA)
                )
            }
          }
          
        } else {
          
          # Add 95% CI shading, if available
          if (all(c("pred.low", "pred.high") %in% colnames(df))) {
            plot <- plot + 
              geom_ribbon(
                data = df[gvf_idx_cxt_noRanEff & df[,"treatment"] == fe_name, ], 
                aes(x = bin, ymin = .data[["pred.low"]], ymax = .data[["pred.high"]], fill = treatment), 
                alpha = 0.2, na.rm = TRUE
              ) 
            
          }
          
        }
        
      }
      
      # Handle coloring
      if (length(treatment_levels) < 2) {
        plot <- plot + theme(legend.position = "none")
        plot <- plot + scale_color_manual(
          values = treatment_colors
        )
      } else {
        plot <- plot + scale_color_manual(
          name   = "factors",
          labels = sapply(treatment_components, function(x) paste(x, collapse = ", ")),
          values = treatment_colors
        )
      }
      if (all(c("pred.low", "pred.high") %in% colnames(df)) && CI_style) {
        if (length(treatment_levels) < 2) {
          plot <- plot + scale_fill_manual(
            values = treatment_colors
          )
        } else {
          plot <- plot + scale_fill_manual(
            name   = "factors",
            labels = sapply(treatment_components, function(x) paste(x, collapse = ", ")),
            values = treatment_colors
          )
        }
      }
      
      # Handle y-lim
      if (length(y.lim) == 2) plot <- plot + ylim(y.lim)
      
      # Plot any ad hoc dimension boundaries (and their names) 
      if (length(dim.boundaries) > 0) {
        plot <- plot + geom_vline(
          xintercept = dim.boundaries, 
          color      = boundary_color, 
          linetype   = boundary_linetype, 
          linewidth  = boundary_linewidth, 
          na.rm      = TRUE
        )
        if (!is.null(names(dim.boundaries))) {
          lab_size <- 0.4
          if (length(cxt) == 0 || length(sps) == 0) lab_size <- lab_size * 0.75
          plot <- plot + 
            geom_label(
              data = data.frame(
                x     = dim.boundaries,
                label = names(dim.boundaries)
              ),
              aes(x = x, y = Inf, label = label),
              vjust       = 1,
              hjust       = -0.2,
              color       = "gray30",
              fill        = "gray90",
              linewidth   = 0,
              size        = lab_size * wisp.results$plot.settings$axis_size,
              inherit.aes = FALSE,
              fontface    = "bold"
            ) + 
            coord_cartesian(clip = "off")
        }
      }
      
      # Handle faceting 
      if (length(cxt) == 0 && length(sps) == 0) {
        plot <- plot + facet_wrap(~ species + context, scales = "free_y")
      } else if (length(cxt) == 0) {
        plot <- plot + facet_wrap(~ context, scales = "free_y")
      } else if (length(sps) == 0) {
        plot <- plot + facet_wrap(~ species, scales = "free_y")
      }
      
      # Add theme controls
      plot <- plot +
        theme(
          plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        )
      
      return(plot)
      
    }
    
    # Start list to hold plots
    plot_list <- list()
    
    # Generate, save, and print the plots
    for (cxt in wisp.results$grouping.variables$context.lvls) {
      
      # Make reference class and random-effects plot
      if (make_context_ref) {
        plot_list[[paste0("plot_",pred.type,"_context_",cxt)]] <- plot_context_ref(df,cxt)
        if (print.plots) {
          print(plot_list[[paste0("plot_",pred.type,"_context_",cxt)]])
        }
      }
      
      # Make fixed effects plot, for each species level
      for (sps in species) {
        # Make the plot
        sps_plot <- plot_context_fixEff(df,cxt,sps)
        if (length(wisp.results$grouping.variables$context.lvls) > 1) {
          if (length(species) > 1) {
            sps_title <- paste0("Predicted rates for ", sps, " within ", cxt)
          } else {
            sps_title <- paste0("Predicted rates for ", cxt)
          }
        } else {
          if (length(species) > 1) {
            sps_title <- paste0("Predicted rates for ", sps)
          } else {
            sps_title <- paste0("Predicted rates")
          }
        }
        sps_plot <- sps_plot + ggtitle(sps_title) 
        plot_list[[paste0("plot_",pred.type,"_context_",cxt,"_fixEff_",sps)]] <- sps_plot
        if (print.plots && !is.null(sps_plot)) {
          print(plot_list[[paste0("plot_",pred.type,"_context_",cxt,"_fixEff_",sps)]])
        }
      }
      
    }
    if (length(species) != 1) {
      plot_list[["plot_all"]] <- plot_context_fixEff(df) + theme(
        strip.text = element_text(size = wisp.results$plot.settings$title_size/1.5)
      )
      if (print.plots) {
        print(plot_list[["plot_all"]])
      }
    }
    
    return(plot_list)
    
  }

#' @param wisp.results List, output of the wisp function.
#' @param splitting_factor Character string, the name of the fixed effect by which to split the timeseries. If empty, c(), the first non-timeseries fixed effect is used. If "none", will not split.
#' @param tertiary_effects Character vector, or NULL (default). Any fixed effects besides \code{timeseries} and the splitting factor are pruned down to a single level before rates are reconstructed (otherwise treatments belonging to different levels of those extra fixed effects would be mixed together). If NULL, each such fixed effect is pruned down to its reference level. Otherwise, for each additional fixed effect, if one of the levels named in \code{tertiary_effects} matches one of its levels, that level is used instead of the reference level.
#' @param log.scale Logical, if TRUE, plots rates and counts on a log scale; if FALSE, plots raw rates and counts.
#' @param print.plots Logical, if TRUE, prints plots; if FALSE, only returns plots in list without printing any.
#' @param species Character vector, list of species levels to plot. If c(), all species levels are plotted.
#' @param verbose Logical, if TRUE, prints updates about the plotting process.
#' @return List of ggplot objects for timeseries plots.
#' @noRd
.plot_timeseries <- function(
    wisp.results, 
    splitting_factor = c(),
    tertiary_effects = NULL,
    log.scale        = FALSE,
    print.plots      = FALSE,
    species          = c(),
    verbose          = TRUE
  ) {
    
    if (verbose) .snk_report_progress("Making time series plots")
    
    # Set y-axis scale 
    pred.type    <- "pred"
    count.type   <- "count"
    if (log.scale) {
      pred.type  <- "pred.log"
      count.type <- "count.log"
    }
    
    # Run checks
    if (!("timeseries" %in% wisp.results[["fix"]][["names"]])) {
      stop("No timeseries found in wisp results")
    } 
    if (length(splitting_factor) == 1) {
      if (!(splitting_factor %in% c(wisp.results[["fix"]][["names"]], "none"))) {
        stop("Splitting factor not found in wisp results")
      }
    } 
    
    # Find splitting effect 
    splitting_lvl  <- NULL
    splitting_name <- ""
    if (length(splitting_factor) != 1 && length(wisp.results[["fix"]][["names"]]) > 1) {
      splitting_idx    <- min(which(wisp.results[["fix"]][["names"]] != "timeseries"))
      splitting_name   <- wisp.results[["fix"]][["names"]][[splitting_idx]]
      splitting_lvl    <- wisp.results[["fix"]][["lvls"]][[splitting_idx]]
      splitting_factor <- wisp.results[["fix"]][["treat.lvl"]][[splitting_idx]]
    } else if (length(splitting_factor) == 1) {
      if (splitting_factor != "none") {
        splitting_name   <- splitting_factor
        splitting_lvl    <- wisp.results[["fix"]][["lvls"]][[splitting_factor]]
        splitting_factor <- wisp.results[["fix"]][["treat.lvl"]][[splitting_factor]]
      }
    } else if (length(splitting_factor) != 1 || isTRUE(splitting_factor == "none")) {
      splitting_factor <- "none"
      splitting_name   <- splitting_factor
      splitting_lvl    <- c("all", "all")
      splitting_factor <- c("all")
    }
    
    # Get treatment components and make mask for those with splitting factor
    trt_comps <- wisp.results[["treatment"]][["components"]]
    split_mask <- rep(TRUE, length(trt_comps))
    if (length(splitting_factor) == 1 && splitting_name != "none") {
      for (t in seq_along(trt_comps)) {
        if (!any(trt_comps[[t]] == splitting_factor)) {
          split_mask[t] <- FALSE
        }
      }
    }
    trt_names   <- wisp.results[["treatment"]][["names"]]
    
    # Any fixed effects besides timeseries and the splitting factor are pruned
    # down to a single level each, so that treatments line up 1:1 with
    # timeseries levels within each side of the split (otherwise, treatments
    # spanning multiple levels of these extra fixed effects would get mixed
    # together when reconstructing rates below).
    other_names   <- setdiff(wisp.results[["fix"]][["names"]], c("timeseries", splitting_name))
    tertiary_mask <- rep(TRUE, length(trt_comps))
    if (length(other_names) > 0) {
      matched_any <- FALSE
      for (nm in other_names) {
        nm_idx      <- which(wisp.results[["fix"]][["names"]] == nm)
        nm_treatlvl <- wisp.results[["fix"]][["treat.lvl"]][[nm]]
        nm_lvls     <- wisp.results[["fix"]][["lvls"]][[nm]]
        nm_reflvl   <- wisp.results[["fix"]][["ref.lvl"]][nm_idx]
        
        target_lvl <- nm_reflvl
        if (length(tertiary_effects) > 0) {
          matched <- intersect(tertiary_effects, nm_lvls)
          if (length(matched) > 1) {
            stop(paste0(
              "tertiary_effects contains more than one level of fixed effect '", nm, "'"
            ))
          }
          if (length(matched) == 1) {
            target_lvl  <- matched
            matched_any <- TRUE
          }
        }
        
        for (t in seq_along(trt_comps)) {
          if (target_lvl == nm_reflvl) {
            # Reference level: keep treatments that do NOT contain any
            # non-reference level of this fixed effect
            if (any(nm_treatlvl %in% trt_comps[[t]])) tertiary_mask[t] <- FALSE
          } else {
            # Non-reference level: keep only treatments containing it
            if (!(target_lvl %in% trt_comps[[t]])) tertiary_mask[t] <- FALSE
          }
        }
      }
      if (length(tertiary_effects) > 0 && !matched_any) {
        warning(
          "None of the levels in tertiary_effects matched a fixed effect ",
          "besides timeseries/splitting_factor; using reference levels instead"
        )
      }
    }
    
    split_names <- trt_names[split_mask & tertiary_mask]
    ref_names   <- trt_names[!split_mask & tertiary_mask]
    
    # Get timeseries levels 
    ts <- wisp.results[["fix"]][["lvls"]][["timeseries"]]
    # For each timeseries level, get treatments which include it
    ts_treatments <- list()
    for (tsi in seq_along(ts)) {
      tsl      <- ts[tsi]
      trt_mask <- rep(TRUE, length(trt_comps))
      for (t in seq_along(trt_comps)) {
        if (!any(trt_comps[[t]] == tsl)) {
          trt_mask[t] <- FALSE
        }
        if (tsi == 1 && !any(ts %in% trt_comps[[t]])) {
          trt_mask[t] <- TRUE
        }
      }
      ts_treatments[[tsl]] <- trt_names[trt_mask]
    }
    
    # Get weight matrix to reconstruct rates
    wm <- wisp.results$weight.matrix # row i gives weights needed to compute treatment i
    n_trt <- nrow(wm)
    
    # Get tpoint and rate effects indices
    beta_tpoint_idx <- wisp.results[["param.idx0"]][["beta"]][[3]]
    beta_rate_idx   <- wisp.results[["param.idx0"]][["beta"]][[1]]
    
    df_count            <- wisp.results$count.data.summed 
    df_count_split_mask <- df_count$treatment %in% split_names
    df_count_ref_mask   <- df_count$treatment %in% ref_names
    df_count_ran        <- unique(df_count$ran)
    max_bin             <- max(df_count$bin, na.rm = TRUE)
    
    # Reconstruct treatment condition rates and tpoints
    df <- data.frame()
    # ... for each context 
    for (cxt in seq_along(wisp.results$grouping.variables$context.lvls)) {
      
      # Get indices for this context
      beta_tpoint_idx_cxt <- beta_tpoint_idx[[cxt]]
      beta_rate_idx_cxt   <- beta_rate_idx[[cxt]]
      
      context_mask <- df_count$context == wisp.results$grouping.variables$context.lvls[cxt]
      
      # ... for each species
      for (sps in seq_along(wisp.results$grouping.variables$species.lvls)) {
        
        # Make effect matrix for this species, rates
        rate_idx <- beta_rate_idx_cxt[[sps]] + 1
        rate_ev  <- wisp.results$fitted.parameters[rate_idx]
        rate_em  <- matrix(rate_ev, nrow = n_trt) # columns as blocks, rows as treatments
        
        # Make effect matrix for this species, tpoints
        tpoint_idx <- beta_tpoint_idx_cxt[[sps]] + 1
        tpoint_ev  <- wisp.results$fitted.parameters[tpoint_idx]
        tpoint_em  <- matrix(tpoint_ev, nrow = n_trt) # columns as blocks, rows as treatments
        
        species_context_mask <- context_mask & df_count$species == wisp.results$grouping.variables$species.lvls[sps]
        
        # Find rates
        rates <- wm %*% rate_em # row i of wm (= trt level) dot column j of em (= block level) gives rate for trt i in block j
        colnames(rates) <- paste0("Block", seq_len(ncol(rates)))
        rownames(rates) <- rownames(wm)
        
        # Find tpoints
        tpoints <- wm %*% tpoint_em # row i of wm (= trt level) dot column j of em (= block level) gives rate for trt i in block j
        multi_block <- TRUE
        if (ncol(tpoints) == 0) multi_block <- FALSE
        if (multi_block) {
          colnames(tpoints) <- paste0("T", seq_len(ncol(tpoints)))
          rownames(tpoints) <- rownames(wm)
        }
        
        split_lvl_ref_rates   <- rates[!split_mask & tertiary_mask,]
        split_lvl_trt_rates   <- rates[split_mask & tertiary_mask,]
        split_lvl_ref_tpoints <- tpoints[!split_mask & tertiary_mask,]
        split_lvl_trt_tpoints <- tpoints[split_mask & tertiary_mask,]
        split_mask_ref        <- species_context_mask & df_count_ref_mask
        split_mask_trt        <- species_context_mask & df_count_split_mask
        
        n_b <- ncol(rates)
        for (tsi in seq_along(ts)) {
          tsl <- ts[tsi]
          ts_trt_mask <- df_count$treatment %in% ts_treatments[[tsi]]
          for (b in c(1:n_b)) {
            if (any(!split_mask & tertiary_mask)) {
              if (n_b > 1) {
                these_rates <- split_lvl_ref_rates[tsi, b]
              } else {
                these_rates <- split_lvl_ref_rates[tsi]
              }
              if (multi_block) {
                if (b == 1) {
                  if (length(dim(split_lvl_ref_tpoints)) > 0) {tp <- split_lvl_ref_tpoints[tsi, b]} 
                  else {tp <- split_lvl_ref_tpoints[tsi]}
                  these_bins <- seq(1, floor(tp))
                } else if (b == n_b) {
                  if (n_b == 2) {these_bins <- seq(ceiling(split_lvl_trt_tpoints[tsi]), max_bin)}
                  else {these_bins <- seq(ceiling(split_lvl_trt_tpoints[tsi, b-1]), max_bin)}
                } else {
                  these_bins <- seq(ceiling(split_lvl_ref_tpoints[tsi, b-1]), floor(split_lvl_ref_tpoints[tsi, b]))
                } 
              } else {
                these_bins <- df_count$bin
              }
              bin_mask_ref <- df_count$bin %in% these_bins & split_mask_ref & ts_trt_mask
              for (rl in df_count_ran) {
                bin_mask_ref_ran <- bin_mask_ref & df_count$ran == rl
                if (any(bin_mask_ref_ran)) {
                  df <- rbind(
                    df,
                    data.frame(
                      timeseries       = tsl,
                      rate             = these_rates,
                      count            = mean(df_count[bin_mask_ref_ran, count.type], na.rm = TRUE),
                      block            = b,
                      ran              = rl,
                      splitting_factor = splitting_lvl[1],
                      context          = wisp.results$grouping.variables$context.lvls[cxt],
                      species          = wisp.results$grouping.variables$species.lvls[sps]
                    )
                  )
                }
              }
              
            }
            if (any(split_mask & tertiary_mask)) {
              if (n_b > 1) {
                these_rates <- split_lvl_trt_rates[tsi, b]
              } else {
                these_rates <- split_lvl_trt_rates[tsi]
              }
              if (multi_block) {
                if (b == 1) {
                  if (length(dim(split_lvl_trt_tpoints)) > 0) {tp <- split_lvl_trt_tpoints[tsi, b]} 
                  else {tp <- split_lvl_trt_tpoints[tsi]}
                  these_bins <- seq(1, floor(tp))
                } else if (b == n_b) {
                  if (n_b == 2) {these_bins <- seq(ceiling(split_lvl_trt_tpoints[tsi]), max_bin)}
                  else {these_bins <- seq(ceiling(split_lvl_trt_tpoints[tsi, b-1]), max_bin)}
                } else {
                  these_bins <- seq(ceiling(split_lvl_trt_tpoints[tsi, b-1]), floor(split_lvl_trt_tpoints[tsi, b]))
                } 
              } else {
                these_bins <- df_count$bin
              }
              bin_mask_trt <- df_count$bin %in% these_bins & split_mask_trt & ts_trt_mask
              for (rl in df_count_ran) {
                bin_mask_trt_ran <- bin_mask_trt & df_count$ran == rl
                if (any(bin_mask_trt_ran)) {
                  df <- rbind(
                    df,
                    data.frame(
                      timeseries       = tsl,
                      rate             = these_rates,
                      count            = mean(df_count[bin_mask_trt_ran, count.type], na.rm = TRUE),
                      block            = b,
                      ran              = rl,
                      splitting_factor = splitting_lvl[2],
                      context          = wisp.results$grouping.variables$context.lvls[cxt],
                      species          = wisp.results$grouping.variables$species.lvls[sps]
                    )
                  )
                }
              }
              
            }
          }
        }
        
      }
      
    }
    
    df <- na.omit(df)
    
    if (pred.type == "pred") df$rate <- exp(df$rate) - 1
    df$timeseries <- as.numeric(df$timeseries)
    rownames(df)  <- NULL
    df$block      <- paste0("Block ", df$block)
    df$block      <- factor(df$block, levels = rev(sort(unique(df$block))))
    y_lab         <- "Rate"
    if (pred.type == "pred.log") {
      y_lab <- "Rate (log scale)"
    }
    
    # Check species 
    use_all_species <- length(species) == 0
    
    out <- list()
    for (cxt in unique(df$context)) {
      
      dfc <- df[df$context == cxt,]
      if (use_all_species) species <- unique(dfc$species)
      
      for (sps in species) {
        
        # Make plot title
        if (length(unique(df$context)) > 1) {
          sps_title <- paste0("Predicted rates for ", sps, " within ", cxt)
        } else {
          sps_title <- paste0("Predicted rates for ", sps)
        }
        
        # Make colors
        
        # ... with splitting factor
        if (splitting_name != "none") {
          
          blks       <- sort(unique(dfc[dfc$species == sps, "block"]))
          InterX     <- expand.grid(blks, splitting_lvl, stringsAsFactors = FALSE)
          color_name <- paste0("block by ", splitting_name)
          color_lvl  <- paste0(InterX[[1]], ", ", InterX[[2]])
          n_base     <- length(blks)
          splt1_colors <- colorspace::sequential_hcl(
            n        = n_base,
            h        = wisp.results$plot.settings$splitting_factor_colors[1],       # scale of 0:360
            c        = c(25, 75), # scale of 0:100
            l        = c(75, 40), # scale of 0:100
            fixup    = TRUE,
            alpha    = 1,
            palette  = NULL,
            rev      = FALSE,
            register = ""
          )
          splt2_colors <- colorspace::sequential_hcl(
            n        = n_base,
            h        = wisp.results$plot.settings$splitting_factor_colors[2],       # scale of 0:360
            c        = c(25, 75), # scale of 0:100
            l        = c(75, 40), # scale of 0:100
            fixup    = TRUE,
            alpha    = 1,
            palette  = NULL,
            rev      = FALSE,
            register = ""
          )
          color_values <- c(splt1_colors, splt2_colors)
          names(color_values) <- color_lvl
          
        } else {
          
          # ... no splitting factor
          color_name   <- "spatial region"
          blks         <- sort(unique(dfc[dfc$species == sps, "block"]))
          color_lvl    <- blks
          n_hues       <- length(color_lvl)
          n_colors     <- n_hues
          colors_hues  <- seq(0,360,length.out = n_hues + 2)[2:(n_hues+1)]
          color_values <- colorspace::qualitative_hcl(
            n        = n_colors,
            h        = c(colors_hues[1], colors_hues[n_colors]),
            c        = 80,
            l        = 60,
            fixup    = TRUE,
            alpha    = 1,
            palette  = NULL,
            rev      = FALSE,
            register = ""
          )
          names(color_values) <- color_lvl
          
        }
        
        # Make plot
        if (splitting_name != "none") {
          plt <- ggplot(
            dfc[dfc$species == sps,], 
            aes(x = timeseries, y = rate, color = interaction(block, splitting_factor, sep = ", "))
          ) 
        } else {
          plt <- ggplot(
            dfc[dfc$species == sps,], 
            aes(x = timeseries, y = rate, color = block)
          ) 
        }
        plt <- plt  + 
          geom_line(linewidth = 1.5) +
          geom_point(aes(y = count), position = position_jitter(width = 0.2)) +
          theme_minimal() +
          theme(
            plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
            axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
            axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
            legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
            legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
            panel.background = element_rect(fill = "white", colour = NA),
            plot.background  = element_rect(fill = "white", colour = NA)
          ) +
          labs(y = y_lab, x = "Time point", color = color_name) +
          ggtitle(sps_title) + 
          scale_color_manual(
            labels = color_lvl,
            values = color_values
          ) + 
          scale_x_continuous(
            labels = ts,
            breaks = as.numeric(ts)
          )
        
        out[[paste0("plot_",pred.type,"_context_",cxt,"_timeseries_",sps)]] <- plt
        if (print.plots) print(plt)
      }
    }
    
    # Make faceted plot of all
    if (length(species) != 1) {
      if (splitting_name != "none") {
        plt <- ggplot(
          df, 
          aes(x = timeseries, y = rate, color = interaction(block, splitting_factor, sep = ", "))
        ) 
      } else {
        plt <- ggplot(
          df, 
          aes(x = timeseries, y = rate, color = block)
        ) 
      }
      plt <- plt  + 
        geom_line(linewidth = 1.5) +
        geom_point(aes(y = count), position = position_jitter(width = 0.2)) +
        facet_wrap(~ species + context, scales = "free_y") +
        theme_minimal() +
        theme(
          plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA),
          strip.text       = element_text(size = wisp.results$plot.settings$title_size/1.5)
        ) +
        labs(y = y_lab, x = "Time point", color = color_name) +
        scale_color_manual(
          labels = color_lvl,
          values = color_values
        ) + 
        scale_x_continuous(
          labels = ts,
          breaks = as.numeric(ts)
        )
      out[["plot_all"]] <- plt
      if (print.plots) print(plt)
    }
    
    return(out)
    
  }

#' @param wisp.results List, output of the wisp function.
#' @param species Character string, the species level to be plotted. If c(), all species levels are plotted.
#' @param violin Logical, if TRUE, plots violin plots for each parameter; if FALSE, uses bar plots.
#' @param print.plots Logical, if TRUE, prints the plots to the console; if FALSE, only returns a list of plots without printing.
#' @param species.classes List, a list of character vectors specifying which species levels to include together in plots. If NULL, all species levels are plotted separately.
#' @param mc_type Character string, type of model component to plot ("rate", "tpoint", "tslope"). If NULL, all model components are plotted.
#' @param verbose Logical, if TRUE, prints updates about the plotting process.
#' @return List of ggplot objects for parameter plots.
#' @noRd
.plot_parameters <- function(
    wisp.results,
    species         = c(),
    violin          = TRUE,
    print.plots     = FALSE,
    species.classes = NULL,
    mc_type         = NULL,
    verbose         = TRUE
  ) {
    
    # aes (aesthetics) settings
    star_gap_factor <- 0.25
    expand_factor   <- 0.1
    vscale          <- "area"       # default is "area", can also try "width"
    mean_dash_size  <- 8
    sig_marks_unit  <- "mm" # default is "mm", can try "pt"
    sig_marks_size  <- 8
    
    # Checks
    print_stats <- TRUE
    sample.params <- wisp.results[[paste0("sample.params.", wisp.results$sample.params.type)]]
    if (length(sample.params) == 0) {
      print_stats <- FALSE
      if (violin) {
        violin <- FALSE
        if (verbose) .snk_report_progress("sample.params not found, setting violin = FALSE and not printing stats")
      } 
    } else {
      downsample_size <- min(1e2, nrow(sample.params))
    }
    
    if (verbose) .snk_report_progress("Making parameter plots")
    
    # Grab fitted parameters 
    fitted_params <- wisp.results$fitted.parameters
    
    # Grab masks and set legend position
    param_names <- wisp.results$param.names
    point_mask  <- grepl("tpoint",        param_names)
    rate_mask   <- grepl("Rt",            param_names)
    slope_mask  <- grepl("tslope",        param_names)
    pointR_mask <- grepl("wfactor_point", param_names)  # for random effect on point
    rateR_mask  <- grepl("wfactor_rate",  param_names)  # for random effect on rate
    slopeR_mask <- grepl("wfactor_slope", param_names)  # for random effect on slope
    legpos      <- "none"
    
    # Format parameter names for nice printing
    param_names_saved <- param_names
    for (cxt_lvl in as.character(wisp.results$grouping.variables$context.lvls)) {
      param_names <- gsub(paste0("baseline_", cxt_lvl, "_"), "", param_names)
      param_names <- gsub(paste0("_", cxt_lvl), "", param_names)
    }
    for (sps_lvl in as.character(wisp.results$grouping.variables$species.lvls)) {
      param_names <- gsub(paste0("_", sps_lvl, "_"), "_", param_names)
    }
    param_names         <- gsub(paste0("wfactor_point_"), "level_", param_names)
    param_names         <- gsub(paste0("wfactor_rate_"), "level_",  param_names)
    param_names         <- gsub(paste0("wfactor_slope_"), "level_", param_names)
    param_names         <- gsub(paste0("_X"), "",         param_names)
    param_names         <- gsub(paste0("beta_"), "",      param_names)
    param_names         <- gsub(paste0("Tns/Blk"), "T/B", param_names)
    treatment_names_rev <- as.character(wisp.results$treatment$names)
    treatment_names_rev <- treatment_names_rev[length(treatment_names_rev):1]
    for (treatment_name in treatment_names_rev) {
      param_names <- gsub(paste0(gsub("\\*", "\\\\*", treatment_name), "_"), "", param_names)
    }
    
    # Rename fitted_params vector with nice names
    names(fitted_params) <- param_names
    if (print_stats) {
      sample_ci <- rbind(wisp.results$stats$parameters$CI.low, wisp.results$stats$parameters$CI.high)
      sig_marks <- wisp.results$stats$parameters$significance
    }
    
    # Check species.classes
    if (length(species.classes) != 0) {
      if (!inherits(species.classes, "list")) stop("species.classes must be a list")
      for (cc in 1:length(species.classes)) {
        if (length(species.classes[[cc]]) == 0) stop("species.classes must have at least one element")
        if (!inherits(species.classes[[cc]], "character")) stop("species.classes must be a list of character vectors")
        if (!all(species.classes[[cc]] %in% as.character(wisp.results$grouping.variables$species.lvls))) {
          stop("species.classes must be a list of character vectors containing only levels of the species grouping variable")
          }
      }
    }
    if (length(species.classes) == 0 || length(species) != 0) {
      # If classes not provided, plot all species together
      # If a single species is provided for plotting, disregard any classes provided
      species.classes <- list(all = as.character(wisp.results$grouping.variables$species.lvls))
      }
    species_class_names <- names(species.classes)
    
    parameter_comparison_plots <- list()
    
    for (cxt_lvl in as.character(wisp.results$grouping.variables$context.lvls)) {
      
      for (cc in seq_along(species.classes)) {
        
        baseline_df <- data.frame() 
        ranEff_df   <- data.frame() 
        
        # Make baseline and ranEff data frames ####
        
        for (sps_lvl in species.classes[[cc]]) {
          
          if (length(species) != 0 && sps_lvl != species) next
          
          # Make data frame for baseline plot
          baseline_mask <- grepl(cxt_lvl, param_names_saved) & grepl(sps_lvl, param_names_saved) & grepl("baseline", param_names_saved) 
          
          # Baseline tpoint parameters
          if (violin) {
            baseline_fitted_tpoint <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), baseline_mask & point_mask]))
            params <- rep(param_names[baseline_mask & point_mask],   each = downsample_size)
            means  <- rep(fitted_params[baseline_mask & point_mask], each = downsample_size)
          } else {
            baseline_fitted_tpoint <- fitted_params[baseline_mask & point_mask]
            params <- param_names[baseline_mask   & point_mask]
            means  <- fitted_params[baseline_mask & point_mask]
          }
          baseline_fitted_tpoint_df <- data.frame(
            means     = means,
            value     = baseline_fitted_tpoint, 
            parameter = params,
            type      = rep("tpoint", length(baseline_fitted_tpoint)),
            species   = rep(sps_lvl, length(baseline_fitted_tpoint))
          )
          if (print_stats) {
            if (violin) {
              baseline_fitted_tpoint_df$value_low  <- rep(sample_ci[1,baseline_mask & point_mask], each = downsample_size)
              baseline_fitted_tpoint_df$value_high <- rep(sample_ci[2,baseline_mask & point_mask], each = downsample_size)
              baseline_fitted_tpoint_df$sig_marks  <- rep(sig_marks[baseline_mask   & point_mask], each = downsample_size)
            } else {
              baseline_fitted_tpoint_df$value_low  <- sample_ci[1,baseline_mask & point_mask]
              baseline_fitted_tpoint_df$value_high <- sample_ci[2,baseline_mask & point_mask] 
              baseline_fitted_tpoint_df$sig_marks  <- sig_marks[baseline_mask   & point_mask]
            }
          }
          baseline_df <- rbind(baseline_df, baseline_fitted_tpoint_df) 
          
          # Baseline rate parameters
          if (violin) {
            baseline_fitted_rate <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), baseline_mask & rate_mask]))
            params               <- rep(param_names[baseline_mask & rate_mask],   each = downsample_size)
            means                <- rep(fitted_params[baseline_mask & rate_mask], each = downsample_size)
          } else {
            baseline_fitted_rate <- fitted_params[baseline_mask & rate_mask]
            params               <- param_names[baseline_mask   & rate_mask]
            means                <- fitted_params[baseline_mask & rate_mask]
          }
          baseline_fitted_rate_df <- data.frame(
            means     = means, 
            value     = baseline_fitted_rate, 
            parameter = params,
            type      = rep("rate",  length(baseline_fitted_rate)),
            species   = rep(sps_lvl, length(baseline_fitted_rate))
          )
          if (print_stats) {
            if (violin) {
              baseline_fitted_rate_df$value_low  <- rep(sample_ci[1,baseline_mask & rate_mask], each = downsample_size)
              baseline_fitted_rate_df$value_high <- rep(sample_ci[2,baseline_mask & rate_mask], each = downsample_size)
              baseline_fitted_rate_df$sig_marks  <- rep(sig_marks[baseline_mask   & rate_mask], each = downsample_size)
            } else {
              baseline_fitted_rate_df$value_low  <- sample_ci[1,baseline_mask & rate_mask]
              baseline_fitted_rate_df$value_high <- sample_ci[2,baseline_mask & rate_mask]
              baseline_fitted_rate_df$sig_marks  <- sig_marks[baseline_mask   & rate_mask]
            }
          }
          baseline_df <- rbind(baseline_df, baseline_fitted_rate_df) 
          
          # Baseline tslope parameters 
          if (violin) {
            baseline_fitted_slope <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), baseline_mask & slope_mask]))
            params <- rep(param_names[baseline_mask   & slope_mask], each = downsample_size)
            means  <- rep(fitted_params[baseline_mask & slope_mask], each = downsample_size)
          } else {
            baseline_fitted_slope <- fitted_params[baseline_mask & slope_mask]
            params <- param_names[baseline_mask   & slope_mask]
            means  <- fitted_params[baseline_mask & slope_mask]
          }
          baseline_fitted_slope_df <- data.frame(
            means     = means, 
            value     = baseline_fitted_slope, 
            parameter = params,
            type      = rep("tslope", length(baseline_fitted_slope)),
            species   = rep(sps_lvl, length(baseline_fitted_slope))
          )
          if (print_stats) {
            if (violin) {
              baseline_fitted_slope_df$value_low  <- rep(sample_ci[1,baseline_mask & slope_mask], each = downsample_size)
              baseline_fitted_slope_df$value_high <- rep(sample_ci[2,baseline_mask & slope_mask], each = downsample_size)
              baseline_fitted_slope_df$sig_marks  <- rep(sig_marks[baseline_mask   & slope_mask], each = downsample_size)
            } else {
              baseline_fitted_slope_df$value_low  <- sample_ci[1,baseline_mask & slope_mask]
              baseline_fitted_slope_df$value_high <- sample_ci[2,baseline_mask & slope_mask]
              baseline_fitted_slope_df$sig_marks  <- sig_marks[baseline_mask   & slope_mask]
            }
          }
          baseline_df <- rbind(baseline_df, baseline_fitted_slope_df) 
          
          # Make data frame for ranEff plot
          ranEff_mask <- grepl(sps_lvl, param_names_saved) & grepl("wfactor", param_names_saved) 
          
          # Random effects on tpoints
          if (violin) {
            ranEff_fitted_point <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), ranEff_mask & pointR_mask]))
            params <- rep(param_names[ranEff_mask & pointR_mask],   each = downsample_size)
            means  <- rep(fitted_params[ranEff_mask & pointR_mask], each = downsample_size)
          } else {
            ranEff_fitted_point <- fitted_params[ranEff_mask & pointR_mask]
            params <- param_names[ranEff_mask   & pointR_mask]
            means  <- fitted_params[ranEff_mask & pointR_mask]
          }
          if (sum(ranEff_fitted_point, na.rm = TRUE) != 0) {
            # If zero, this was a degree-zero species, and we don't want to plot it
            ranEff_fitted_point_df <- data.frame(
              means     = means, 
              value     = ranEff_fitted_point, 
              parameter = params, 
              type      = rep("point", length(ranEff_fitted_point)),
              species   = rep(sps_lvl, length(ranEff_fitted_point))
            )
            if (print_stats) {
              if (violin) {
                ranEff_fitted_point_df$value_low  <- rep(sample_ci[1,ranEff_mask & pointR_mask], each = downsample_size)
                ranEff_fitted_point_df$value_high <- rep(sample_ci[2,ranEff_mask & pointR_mask], each = downsample_size)
                ranEff_fitted_point_df$sig_marks  <- rep(sig_marks[ranEff_mask   & pointR_mask], each = downsample_size)
              } else {
                ranEff_fitted_point_df$value_low  <- sample_ci[1,ranEff_mask & pointR_mask]
                ranEff_fitted_point_df$value_high <- sample_ci[2,ranEff_mask & pointR_mask]
                ranEff_fitted_point_df$sig_marks  <- sig_marks[ranEff_mask   & pointR_mask]
              }
            }
            ranEff_df <- rbind(ranEff_df, ranEff_fitted_point_df) 
          }
          
          # Random effects on rates
          if (violin) {
            ranEff_fitted_rate <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), ranEff_mask & rateR_mask]))
            params             <- rep(param_names[ranEff_mask   & rateR_mask], each = downsample_size)
            means              <- rep(fitted_params[ranEff_mask & rateR_mask], each = downsample_size)
          } else {
            ranEff_fitted_rate <- fitted_params[ranEff_mask & rateR_mask]
            params             <- param_names[ranEff_mask   & rateR_mask]
            means              <- fitted_params[ranEff_mask & rateR_mask]
          }
          ranEff_fitted_rate_df <- data.frame(
            means     = means, 
            value     = ranEff_fitted_rate, 
            parameter = params, 
            type      = rep("rate", length(ranEff_fitted_rate)),
            species   = rep(sps_lvl, length(ranEff_fitted_rate))
          )
          if (print_stats) {
            if (violin) {
              ranEff_fitted_rate_df$value_low  <- rep(sample_ci[1,ranEff_mask & rateR_mask], each = downsample_size)
              ranEff_fitted_rate_df$value_high <- rep(sample_ci[2,ranEff_mask & rateR_mask], each = downsample_size)
              ranEff_fitted_rate_df$sig_marks  <- rep(sig_marks[ranEff_mask   & rateR_mask], each = downsample_size)
            } else {
              ranEff_fitted_rate_df$value_low  <- sample_ci[1,ranEff_mask & rateR_mask]
              ranEff_fitted_rate_df$value_high <- sample_ci[2,ranEff_mask & rateR_mask]
              ranEff_fitted_rate_df$sig_marks  <- sig_marks[ranEff_mask   & rateR_mask]
            }
          }
          ranEff_df <- rbind(ranEff_df, ranEff_fitted_rate_df) 
          
          # Random effects on slopes
          if (violin) {
            ranEff_fitted_slope <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), ranEff_mask & slopeR_mask]))
            params <- rep(param_names[ranEff_mask   & slopeR_mask], each = downsample_size)
            means  <- rep(fitted_params[ranEff_mask & slopeR_mask], each = downsample_size)
          } else {
            ranEff_fitted_slope <- fitted_params[ranEff_mask & slopeR_mask]
            params <- param_names[ranEff_mask   & slopeR_mask]
            means  <- fitted_params[ranEff_mask & slopeR_mask]
          }
          ranEff_fitted_slope_df <- data.frame(
            means     = means, 
            value     = ranEff_fitted_slope, 
            parameter = params, 
            type      = rep("slope", length(ranEff_fitted_slope)),
            species   = rep(sps_lvl, length(ranEff_fitted_slope))
          )
          if (print_stats) {
            if (violin) {
              ranEff_fitted_slope_df$value_low  <- rep(sample_ci[1,ranEff_mask & slopeR_mask], each = downsample_size)
              ranEff_fitted_slope_df$value_high <- rep(sample_ci[2,ranEff_mask & slopeR_mask], each = downsample_size)
              ranEff_fitted_slope_df$sig_marks  <- rep(sig_marks[ranEff_mask   & slopeR_mask], each = downsample_size)
            } else {
              ranEff_fitted_slope_df$value_low  <- sample_ci[1,ranEff_mask & slopeR_mask]
              ranEff_fitted_slope_df$value_high <- sample_ci[2,ranEff_mask & slopeR_mask]
              ranEff_fitted_slope_df$sig_marks  <- sig_marks[ranEff_mask   & slopeR_mask]
            }
          }
          ranEff_df <- rbind(ranEff_df, ranEff_fitted_slope_df)
          
        }
        
        # Make character columns into factors
        baseline_df$species   <- as.factor(baseline_df$species)
        baseline_df$parameter <- as.factor(baseline_df$parameter)
        baseline_df$type      <- as.factor(baseline_df$type)
        ranEff_df$species     <- as.factor(ranEff_df$species)
        ranEff_df$parameter   <- as.factor(ranEff_df$parameter)
        ranEff_df$type        <- as.factor(ranEff_df$type)
        
        # Make baseline plots ####
        
        title_bl  <- paste0("Baseline parameters, fitted (", cxt_lvl, ")")
        plot_name <- paste0("plot_baseline_", cxt_lvl, "_", species_class_names[cc])
        if (length(species) != 0) {
          title_bl  <- paste0("Baseline parameters, fitted (", cxt_lvl, ", ", species, ")")
          plot_name <- paste0("plot_baseline_", cxt_lvl, "_", species)
        }
        
        if (!is.null(mc_type)) {
          baseline_df <- baseline_df[baseline_df$type == mc_type, ]
        }
        
        parameter_comparison_plots[[plot_name]] <- ggplot(baseline_df, aes(x = parameter, y = value, fill = type)) 
        if (violin) {
          parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] +
            geom_violin(aes(y = value), scale = vscale, na.rm = TRUE) +
            geom_point(aes(y = means), shape = 95, size = mean_dash_size, na.rm = TRUE) 
        } else {
          parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] +
            geom_bar(aes(y = value), stat = "identity", na.rm = TRUE)
        }
        
        parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] +
          facet_wrap(~ interaction(species,type), scales = "free") +
          theme_minimal() +
          labs(title = title_bl) +
          theme(
            plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
            axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
            axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
            legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
            legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
            axis.text.x      = element_text(angle = 90, hjust = 1),
            legend.position  = legpos,
            panel.background = element_rect(fill = "white", colour = NA),
            plot.background  = element_rect(fill = "white", colour = NA)
            )
        
        if (print_stats) {
          parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] + 
            geom_errorbar(
              aes(ymin = value_low, ymax = value_high), 
              width = 0.2, na.rm = TRUE) +
            geom_text(
              aes(x     = parameter, 
                  y     = value_high + star_gap_factor * (exp(-(value_high - value_low)) + (value_high - value_low)),
                  label = sig_marks,
                  size  = sig_marks_size),
              size.unit = sig_marks_unit, 
              na.rm = TRUE
            ) 
        }
        
        # Make ranEff plots ####
        
        title_ran  <- paste0("RanEff parameters, fitted (", cxt_lvl, ")")
        plot_name  <- paste0("plot_ranEff_", cxt_lvl, "_", species_class_names[cc])
        if (length(species) != 0) {
          title_ran <- paste0("RanEff parameters, fitted (", cxt_lvl, ", ", species, ")")
          plot_name <- paste0("plot_ranEff_", cxt_lvl, "_", species)
        }
        
        if (!is.null(mc_type)) {
          ranEff_df <- ranEff_df[ranEff_df$type == mc_type, ]
        }
        
        parameter_comparison_plots[[plot_name]] <- ggplot(ranEff_df, aes(x = parameter, y = value, fill = type)) 
        if (violin) {
          parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] + 
            geom_violin(scale = vscale, na.rm = TRUE) + 
            geom_point(aes(y = means), shape = 95, size = mean_dash_size, na.rm = TRUE)
        } else {
          parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] + 
            geom_bar(stat = "identity", na.rm = TRUE)
        }
        
        parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] +
          facet_wrap(~ interaction(species, type), scales = "free") +
          theme_minimal() +
          labs(title = title_ran) +
          theme(
            plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
            axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
            axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
            legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
            legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
            axis.text.x      = element_text(angle = 90, hjust = 1),
            legend.position  = legpos,
            panel.background = element_rect(fill = "white", colour = NA),
            plot.background  = element_rect(fill = "white", colour = NA)
          ) +
          scale_fill_manual(values = c("point" = "#c356ea", "rate" = "#ffc100", "slope" = "#00a99d")) 
        
        if (print_stats) {
          parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] + 
            geom_errorbar(
              aes(ymin = value_low, ymax = value_high),
              width = 0.2, na.rm = TRUE) +
            geom_text(
              aes(x     = parameter, 
                  y     = value_high + star_gap_factor*(value_high-value_low),
                  label = sig_marks,
                  size  = sig_marks_size),
              size.unit = sig_marks_unit, 
              na.rm = TRUE
            ) +
            scale_y_continuous(
              expand = expansion(mult = c(0, expand_factor))
            )
        }
        
        # Make treatment data frames and plots ####
        
        treatment_dfL <- list() 
        for (treatment in as.character(wisp.results$treatment$names)) { 
          if (treatment == "ref") next # ... covered in baseline plots above
          
          # Make treatment data frames ####
          treatment_dfL[[treatment]] <- data.frame()
          for (sps_lvl in species.classes[[cc]]) {
            
            # If only printing one species level, skip the rest
            if (length(species) != 0 && sps_lvl != species) next
            
            # Grab index masks
            treatment_mask <- grepl(cxt_lvl, param_names_saved) & 
              grepl(sps_lvl, param_names_saved)                 & 
              grepl("beta", param_names_saved)                  & 
              !grepl("beta_shape", param_names_saved)           &
              grepl(gsub("\\*", "\\\\*", paste0("_",treatment,"_")), param_names_saved)
            
            # Add rows for rate effects
            if (violin) {
              treatment_fitted <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), treatment_mask & rate_mask]))
              params           <- rep(param_names[treatment_mask   & rate_mask], each = downsample_size)
              means            <- rep(fitted_params[treatment_mask & rate_mask], each = downsample_size)
            } else {
              treatment_fitted <- fitted_params[treatment_mask & rate_mask]
              params           <- param_names[treatment_mask   & rate_mask]
              means            <- fitted_params[treatment_mask & rate_mask]
            }
            treatment_fitted_df <- data.frame(
              means     = means,
              value     = treatment_fitted, 
              parameter = params, 
              type      = rep("rate", length(treatment_fitted)),
              species   = rep(sps_lvl, length(treatment_fitted))
            )
            if (print_stats) {
              if (violin) {
                treatment_fitted_df$value_low  <- rep(sample_ci[1,treatment_mask & rate_mask], each = downsample_size)
                treatment_fitted_df$value_high <- rep(sample_ci[2,treatment_mask & rate_mask], each = downsample_size)
                treatment_fitted_df$sig_marks  <- rep(sig_marks[treatment_mask   & rate_mask], each = downsample_size)
              } else {
                treatment_fitted_df$value_low  <- sample_ci[1,treatment_mask & rate_mask]
                treatment_fitted_df$value_high <- sample_ci[2,treatment_mask & rate_mask]
                treatment_fitted_df$sig_marks  <- sig_marks[treatment_mask   & rate_mask]
              }
            }
            treatment_dfL[[treatment]] <- rbind(treatment_dfL[[treatment]], treatment_fitted_df) 
            
            # Add rows for slope effects
            if (violin) {
              treatment_fitted <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), treatment_mask & slope_mask]))
              params           <- rep(param_names[treatment_mask   & slope_mask], each = downsample_size)
              means            <- rep(fitted_params[treatment_mask & slope_mask], each = downsample_size)
            } else {
              treatment_fitted <- fitted_params[treatment_mask & slope_mask]
              params           <- param_names[treatment_mask   & slope_mask]
              means            <- fitted_params[treatment_mask & slope_mask]
            }
            treatment_fitted_df <- data.frame(
              means     = means, 
              value     = treatment_fitted, 
              parameter = params, 
              type      = rep("tslope", length(treatment_fitted)),
              species   = rep(sps_lvl,  length(treatment_fitted))
            )
            if (print_stats) {
              if (violin) {
                treatment_fitted_df$value_low  <- rep(sample_ci[1,treatment_mask & slope_mask], each = downsample_size)
                treatment_fitted_df$value_high <- rep(sample_ci[2,treatment_mask & slope_mask], each = downsample_size)
                treatment_fitted_df$sig_marks  <- rep(sig_marks[treatment_mask   & slope_mask], each = downsample_size)
              } else {
                treatment_fitted_df$value_low  <- sample_ci[1,treatment_mask & slope_mask]
                treatment_fitted_df$value_high <- sample_ci[2,treatment_mask & slope_mask]
                treatment_fitted_df$sig_marks  <- sig_marks[treatment_mask   & slope_mask]
              }
            }
            treatment_dfL[[treatment]] <- rbind(treatment_dfL[[treatment]], treatment_fitted_df) 
            
            # Add rows for point effects
            if (violin) {
              treatment_fitted <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), treatment_mask & point_mask]))
              params           <- rep(param_names[treatment_mask   & point_mask], each = downsample_size)
              means            <- rep(fitted_params[treatment_mask & point_mask], each = downsample_size)
            } else {
              treatment_fitted <- fitted_params[treatment_mask & point_mask]
              params           <- param_names[treatment_mask   & point_mask]
              means            <- fitted_params[treatment_mask & point_mask]
            }
            treatment_fitted_df <- data.frame(
              means     = means, 
              value     = treatment_fitted, 
              parameter = params, 
              type      = rep("tpoint", length(treatment_fitted)),
              species   = rep(sps_lvl,  length(treatment_fitted))
            )
            if (print_stats) {
              if (violin) {
                treatment_fitted_df$value_low  <- rep(sample_ci[1,treatment_mask & point_mask], each = downsample_size)
                treatment_fitted_df$value_high <- rep(sample_ci[2,treatment_mask & point_mask], each = downsample_size)
                treatment_fitted_df$sig_marks  <- rep(sig_marks[treatment_mask   & point_mask], each = downsample_size)
              } else {
                treatment_fitted_df$value_low  <- sample_ci[1,treatment_mask & point_mask]
                treatment_fitted_df$value_high <- sample_ci[2,treatment_mask & point_mask]
                treatment_fitted_df$sig_marks  <- sig_marks[treatment_mask   & point_mask]
              }
            }
            treatment_dfL[[treatment]] <- rbind(treatment_dfL[[treatment]], treatment_fitted_df) 
            
          }
          
          # Make treatment plots ####
          title_fe   <- paste0("Treatment parameters (", cxt_lvl, ", ", treatment, ")")
          plot_name  <- paste0("plot_treatment_", treatment, "_", cxt_lvl, "_", species_class_names[cc])
          if (length(species) != 0) {
            title_fe  <- paste0("Treatment parameters (", cxt_lvl, ", ", species, ", ", treatment, ")")
            plot_name <- paste0("plot_treatment_", treatment, "_" , cxt_lvl, "_", species)
          }
          
          if (!is.null(mc_type)) {
            treatment_dfL[[treatment]] <- treatment_dfL[[treatment]][treatment_dfL[[treatment]]$type == mc_type, ]
          }
          
          treatment_dfL[[treatment]]$species   <- as.factor(treatment_dfL[[treatment]]$species)
          treatment_dfL[[treatment]]$parameter <- as.factor(treatment_dfL[[treatment]]$parameter)
          treatment_dfL[[treatment]]$type      <- as.factor(treatment_dfL[[treatment]]$type)
          
          parameter_comparison_plots[[plot_name]] <- ggplot(treatment_dfL[[treatment]], aes(x = parameter, y = value, fill = type)) 
          if (violin) {
            parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] + 
              geom_violin(scale = vscale, na.rm = TRUE) + 
              geom_point(aes(y = means), shape = 95, size = mean_dash_size, na.rm = TRUE)
          } else {
            parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] + 
              geom_bar(stat = "identity", na.rm = TRUE)
          }
          
          parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] +
            facet_wrap(~ interaction(species,type), scales = "free") +
            theme_minimal() +
            labs(title = title_fe) +
            theme(
              plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
              axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
              axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
              legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
              legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
              axis.text.x      = element_text(angle = 90, hjust = 1),
              legend.position  = legpos,
              panel.background = element_rect(fill = "white", colour = NA),
              plot.background  = element_rect(fill = "white", colour = NA)
            )
          
          if (print_stats) {
            parameter_comparison_plots[[plot_name]] <- parameter_comparison_plots[[plot_name]] +
              geom_errorbar(
                aes(ymin = value_low, ymax = value_high),
                width = 0.2, na.rm = TRUE) +
              geom_text(
                aes(x     = parameter, 
                    y     = value_high + star_gap_factor*(value_high-value_low),
                    label = sig_marks,
                    size  = sig_marks_size),
                size.unit = sig_marks_unit, 
                na.rm = TRUE
              )  +
              scale_y_continuous(
                expand = expansion(mult = c(0, expand_factor))
              )
          }
          
        }
        
      }
      
    }
    
    # Print and return raw plots ####
    
    if (print.plots) {
      for (i in seq_along(parameter_comparison_plots)) {
        print(parameter_comparison_plots[[i]])
      }
    }
    
    return(parameter_comparison_plots)
    
  }

#' @param wisp.results List, output of the wisp function.
#' @param print.plots Logical, if TRUE, prints the plots to the current device.
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @return List of ggplot objects containing histograms of fitted parameters.
#' @noRd
.plot_effect_dist <- function(
    wisp.results,
    print.plots = FALSE,
    verbose     = TRUE 
  ) {
    
    if (verbose) .snk_report_progress("Making effect parameter distribution plots")
    
    plots.effects_dist <- list()
    fitted_params <- wisp.results[[paste0("sample.params.", wisp.results$sample.params.type)]]
    
    # Warping factor distributions
    
    # ... for point
    wfactors_point_mask <- grepl("wfactor_point", wisp.results$param.names)
    wfactors_point <- c(fitted_params[,wfactors_point_mask])
    plot_wfactor_point_effects_dist <- ggplot() +
      geom_histogram(
        data = data.frame(vals = wfactors_point), aes(x = vals, y = after_stat(ndensity)),
        bins = 75, fill = "skyblue", alpha = 0.5, na.rm = TRUE) +
      labs(title = "Distribution of random point effects (warping factors)", x = "Warping factor, point", y = "Count") +
      theme_minimal() +
      theme(
        plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
        axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
        axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
        legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
        legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    # ... for rate
    wfactors_rate_mask <- grepl("wfactor_rate", wisp.results$param.names)
    wfactors_rate <- c(fitted_params[,wfactors_rate_mask])
    plot_wfactor_rate_effects_dist <- ggplot() +
      geom_histogram(
        data = data.frame(vals = wfactors_rate), aes(x = vals, y = after_stat(ndensity)),
        bins = 75, fill = "skyblue", alpha = 0.5, na.rm = TRUE) +
      labs(title = "Distribution of random rate effects (warping factors)", x = "Warping factor, rate", y = "Count") +
      theme_minimal() +
      theme(
        plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
        axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
        axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
        legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
        legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    # ... for slope 
    wfactors_slope_mask <- grepl("wfactor_slope", wisp.results$param.names)
    wfactors_slope <- c(fitted_params[,wfactors_slope_mask])
    plot_wfactor_slope_effects_dist <- ggplot() +
      geom_histogram(
        data = data.frame(vals = wfactors_slope), aes(x = vals, y = after_stat(ndensity)),
        bins = 75, fill = "skyblue", alpha = 0.5, na.rm = TRUE) +
      labs(title = "Distribution of random slope effects (warping factors)", x = "Warping factor, slope", y = "Count") +
      theme_minimal() +
      theme(
        plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
        axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
        axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
        legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
        legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    if (print.plots) print(plot_wfactor_point_effects_dist)
    plots.effects_dist[["plot_wfactor_point_effects_dist"]] <- plot_wfactor_point_effects_dist
    if (print.plots) print(plot_wfactor_rate_effects_dist)
    plots.effects_dist[["plot_wfactor_rate_effects_dist"]] <- plot_wfactor_rate_effects_dist
    if (print.plots) print(plot_wfactor_slope_effects_dist)
    plots.effects_dist[["plot_wfactor_slope_effects_dist"]] <- plot_wfactor_slope_effects_dist
    
    # Rate effects distribution
    rate_effs_mask <- grepl("Rt", wisp.results$param.names) & grepl("beta", wisp.results$param.names)
    rate_effects <- c(fitted_params[,rate_effs_mask])
    plot_rate_effects_effects_dist <- ggplot() +
      geom_histogram(
        data = data.frame(vals = rate_effects), aes(x = vals, y = after_stat(ndensity)),
        bins = 75, fill = "skyblue", alpha = 0.5, na.rm = TRUE) +
      xlim(min(rate_effects), max(rate_effects)) +
      labs(title = "Distribution of fixed rate effects", x = "Rate effect", y = "Count") +
      theme_minimal() +
      theme(
        plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
        axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
        axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
        legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
        legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    if (print.plots) print(plot_rate_effects_effects_dist)
    plots.effects_dist[["plot_rate_effects_effects_dist"]] <- plot_rate_effects_effects_dist
    
    # Slope effects distribution
    tslope_effs_mask <- grepl("tslope", wisp.results$param.names) & grepl("beta", wisp.results$param.names)
    if (any(tslope_effs_mask)) {
      
      tslope_effects <- c(fitted_params[,tslope_effs_mask])
      plot_slope_effects_effects_dist <- ggplot() +
        geom_histogram(
          data = data.frame(vals = tslope_effects), aes(x = vals, y = after_stat(ndensity)),
          bins = 75, fill = "skyblue", alpha = 0.5, na.rm = TRUE) +
        xlim(min(tslope_effects), max(tslope_effects)) +
        labs(title = "Distribution of fixed slope effects", x = "t-slope effect", y = "Count") +
        theme_minimal() +
        theme(
          plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        )
      
      if (print.plots) print(plot_slope_effects_effects_dist)
      plots.effects_dist[["plot_slope_effects_effects_dist"]] <- plot_slope_effects_effects_dist
      
    }
    
    # Point effects distribution
    tpoint_effs_mask <- grepl("tpoint", wisp.results$param.names) & grepl("beta", wisp.results$param.names)
    if (any(tpoint_effs_mask)) {
      
      tpoint_effects <- c(fitted_params[,tpoint_effs_mask])
      plot_tpoint_effects_effects_dist <- ggplot() +
        geom_histogram(
          data = data.frame(vals = tpoint_effects), aes(x = vals, y = after_stat(ndensity)),
          bins = 75, fill = "skyblue", alpha = 0.5, na.rm = TRUE) +
        labs(title = "Distribution of fixed t-point effects", x = "t-point effect", y = "Count") +
        theme_minimal() +
        theme(
          plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        )
      
      if (print.plots) print(plot_tpoint_effects_effects_dist)
      plots.effects_dist[["plot_tpoint_effects_effects_dist"]] <- plot_tpoint_effects_effects_dist
      
    }
    
    return(plots.effects_dist)
    
  }

#' @param wisp.results List, output of the wisp function.
#' @param contexts Character vector, optional, specifies which context levels to summarize. Defaults to all.
#' @param species Character vector, optional, specifies which species levels to summarize. Defaults to all.
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @return Nothing, plots are printed to the current graphics device.
#' @note \code{wisp()} does not store built plot objects on its return value, so this function always rebuilds the rate-count, residual, and parameter plots it needs fresh from \code{wisp.results} (via \code{.plot_ratecount()}, \code{analyze_residuals()}, and \code{.plot_parameters()}) rather than reading them back from a stored \code{$plots} field.
#' @noRd
.plot_species_summary <- function(
    wisp.results,
    contexts = c(),
    species  = c(),
    verbose  = TRUE
  ) {

    # Build the rate-count and residual plots fresh; these don't depend on which species
    # level is being summarized, so build them once up front and reuse across the loop below.
    # Rate-count plots use the same settings wisp() used to build them during the fit.
    p1 <- .plot_ratecount(
      wisp.results     = wisp.results,
      log.scale        = wisp.results$plot.settings$log.scale,
      print.plots      = FALSE,
      CI_style         = wisp.results$plot.settings$CI_style,
      dim.boundaries   = wisp.results$plot.settings$dim.bounds,
      count.alpha.none = wisp.results$plot.settings$count.alpha.none,
      count.alpha.ran  = wisp.results$plot.settings$count.alpha.ran,
      pred.alpha.none  = wisp.results$plot.settings$pred.alpha.none,
      pred.alpha.ran   = wisp.results$plot.settings$pred.alpha.ran,
      verbose          = FALSE
    )
    p3 <- analyze_residuals(
      wisp.results = wisp.results,
      verbose      = FALSE
    )$plots

    # Check for needed plots
    if (length(p1) == 0 || length(p3) == 0) {
      stop("Unable to build rate or residual plots from wisp.results")
    }

    # Specify context and species levels to summarize
    cxt_lvls <- as.character(wisp.results$grouping.variables$context.lvls)
    if (length(contexts) != 0) cxt_lvls <- cxt_lvls[cxt_lvls %in% contexts]
    sps_lvls <- as.character(wisp.results$grouping.variables$species.lvls)
    if (length(species) != 0) sps_lvls <- sps_lvls[sps_lvls %in% species]

    for (cxt_lvl in cxt_lvls) {

      if (verbose) .snk_report(paste0("Printing species summary plots for ", cxt_lvl, ": "))
      first_print <- TRUE

      for (sps_lvl in sps_lvls) {

        if (verbose && first_print) {
          cat(sps_lvl)
          first_print <- FALSE
        } else if (verbose) {
          cat(",", sps_lvl)
        }

        # Rebuild parameter plots fresh for this species level
        p2 <- .plot_parameters(
          wisp.results = wisp.results,
          species      = sps_lvl,
          print.plots  = FALSE,
          verbose      = FALSE
        )

        # Find plots for this context
        p_mask1 <- grepl(cxt_lvl, names(p1))
        p_mask2 <- grepl(cxt_lvl, names(p2))
        p_mask3 <- grepl(cxt_lvl, names(p3))
        
        # Find plots for this species
        c_mask1 <- grepl(sps_lvl, names(p1))
        c_mask2 <- grepl(sps_lvl, names(p2)) 
        c_mask3 <- grepl(sps_lvl, names(p3))
        
        # Find residual hist and qq plots 
        histqq  <- grepl("hist|qq", names(p3))
        
        # Find treatment plots
        iX_mask <- grepl("treatment", names(p2))
        
        # Subset
        p_rates       <- p1[p_mask1 & c_mask1]
        p_treatment   <- p2[p_mask2 & c_mask2 & iX_mask]
        p_otherparams <- p2[p_mask2 & c_mask2 & !iX_mask]
        p_residuals   <- p3[p_mask3 & c_mask3 & histqq]
        
        # Combine and print
        if (
          length(p_rates)       > 0 && 
          length(p_treatment)   > 0 &&
          length(p_otherparams) > 0 &&
          length(p_residuals)   > 0
        ) {
          resids              <- do.call(arrangeGrob, c(p_residuals,            ncol = length(p_residuals)))
          rates_and_residuals <- arrangeGrob(ggplotGrob(p_rates[[1]]), resids,  ncol = 1)
          treatments          <- do.call(arrangeGrob, c(as.list(p_treatment),   ncol = length(p_treatment)))
          other_params        <- do.call(arrangeGrob, c(as.list(p_otherparams), ncol = length(p_otherparams)))
          params              <- arrangeGrob(treatments, other_params,          ncol = 1)
          p                   <- arrangeGrob(rates_and_residuals, params,       ncol = 2, widths = c(0.4,0.6))
          grid.arrange(p)
        }
        
      }
      
    }
    
  }

#' @param wisp.results List, output of the wisp function.
#' @param print.plots Logical, if TRUE, prints the plots to the current device.
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @param low_samples Integer, number of low-value parameters to plot. Defaults to 10.
#' @return List of ggplot objects containing plots of walks for low-value parameters, high-value parameters, and normalized negative log likelihood.
#' @noRd
.plot_MCMC_walks <- function(
    wisp.results,
    print.plots = FALSE,
    verbose     = TRUE,
    low_samples = 10
  ) {
    
    # Grab sampled parameters
    sampled_params <- wisp.results$sample.params.MCMC
    if (length(sampled_params) == 0 || is.null(sampled_params)) return(NULL)
    if (verbose) .snk_report_progress("Making MCMC walks plots")
    sampled_params <- sampled_params[-c(nrow(sampled_params)), , drop = FALSE]  # Remove last row, which contains L-BFGS values
    
    # Find high-value parameters
    high_val <- 20 < colMeans(sampled_params)
    
    # Down-sample 
    if (nrow(sampled_params) <= 1000) {
      these_rows <- 1:nrow(sampled_params)
    } else {
      these_rows <- as.integer(seq(1, nrow(sampled_params), length.out = 1000))
    }
    
    # Make colors 
    getPalette <- colorRampPalette(RColorBrewer::brewer.pal(9, "Set1"))  # Set1 has max 9 colors
    
    if (any(high_val)) {
      
      # Subset data
      sampled_params_high <- sampled_params[these_rows, high_val, drop = FALSE]
      
      # Make long-format data frame
      walks_high <- data.frame(
        value = c(sampled_params_high),
        param = as.factor(rep(1:ncol(sampled_params_high), each = nrow(sampled_params_high))),
        step  = rep(these_rows, ncol(sampled_params_high))
      )
      
      # Get colors 
      colors_high <- getPalette(ncol(sampled_params_high))
      
      # Make plot 
      plot.walks.parameters_high <- ggplot(
          data = walks_high, 
          aes(x = step, y = value, group = param, color = param)
        ) + 
        geom_line() + 
        ggtitle("Parameter Walks from MCMC Estimation, High-Values") +
        scale_color_manual(values = colors_high) +
        theme_minimal() + 
        theme(
          plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          legend.position  = "none",
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        )
      
    } else {
      plot.walks.parameters_high <- NULL
    }
    
    if (any(!high_val)) {
      
      # Subset data
      sampled_params_low <- sampled_params[these_rows, !high_val, drop = FALSE]
      if (length(low_samples) > 1) these_cols <- low_samples
      else these_cols <- sample(1:ncol(sampled_params_low), min(low_samples, ncol(sampled_params_low)), replace = FALSE)
      sampled_params_low <- sampled_params_low[, these_cols, drop = FALSE]
      sampled_params_low <- sampled_params_low[, order(colMeans(abs(sampled_params_low)), decreasing = TRUE), drop = FALSE]
      
      # Make long-format data frame
      walks_low <- data.frame(
        value = c(sampled_params_low),
        param = as.factor(rep(1:ncol(sampled_params_low), each = nrow(sampled_params_low))),
        step  = rep(these_rows, ncol(sampled_params_low))
      )
      
      # Get colors 
      colors_low <- getPalette(ncol(sampled_params_low))
      
      # Make plot
      plot.walks.parameters_low <- ggplot(
          data = walks_low, 
          aes(x = step, y = value, group = param, color = param)
        ) + 
        geom_line() + 
        ggtitle("Parameter Walks from MCMC Estimation, Low-Values") +
        scale_color_manual(values = colors_low) +
        theme_minimal() + 
        theme(
          plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
          axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
          axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
          legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
          legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
          legend.position  = "none",
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background  = element_rect(fill = "white", colour = NA)
        )
      
    } else {
      plot.walks.parameters_low <- NULL
    }
    
    # Grab trace of negloglik and normalize relative to L-BFGS value
    nll  <- unlist(wisp.results[["diagnostics.MCMC"]][["neg.loglik"]])
    pnll <- unlist(wisp.results[["diagnostics.MCMC"]][["pen.neg.value"]])
    nll  <- nll  / nll[length(nll)]
    pnll <- pnll / pnll[length(pnll)]
    nll  <- nll[-c(length(nll))]    # Remove last value, which is the L-BFGS value
    pnll <- pnll[-c(length(pnll))]  # Remove last value, which is the L-BFGS value
    ymin <- min(c(nll, pnll))
    ymax <- max(c(nll, pnll))
    
    # Manually create long-format data frame
    df_long <- data.frame(
      iteration = c(seq_along(nll), seq_along(pnll)),
      value     = c(nll, pnll),
      type      = c(rep("neg.loglik", length(nll)), rep("penalized", length(pnll)))
    )
    
    # Plot
    plot.walks.nll <- ggplot(df_long, aes(x = iteration, y = value, color = type)) +
      geom_line() +
      scale_color_manual(values = c("neg.loglik" = "blue", "penalized" = "red")) +
      coord_cartesian(ylim = c(ymin, ymax)) +  
      theme_minimal() +
      labs(
        x     = "MCMC step number", 
        y     = "Normalized Value", 
        title = "Negative log likelihood over MCMC random walk", 
        color = "Type"
      ) + 
      theme(
        plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
        axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
        axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
        legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
        legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    if (print.plots && !is.null(plot.walks.parameters_low) && !is.null(plot.walks.parameters_high)) {
      grid.arrange(
        plot.walks.parameters_low, 
        plot.walks.parameters_high, 
        plot.walks.nll,
        ncol = 1)
    } else if (print.plots && !is.null(plot.walks.parameters_low)) {
      grid.arrange(
        plot.walks.parameters_low, 
        plot.walks.nll,
        ncol = 1)
    } else if (print.plots && !is.null(plot.walks.parameters_high)) {
      grid.arrange(
        plot.walks.parameters_high, 
        plot.walks.nll,
        ncol = 1)
    } else if (print.plots) {
      print(plot.walks.nll)
    }
    
    return(
      list(
        plot.walks.parameters_low  = plot.walks.parameters_low,
        plot.walks.parameters_high = plot.walks.parameters_high,
        plot.walks.nll             = plot.walks.nll
      )
    )
    
  }

#' @param wisp.results List, output of the wisp function.
#' @param species Character string, the species level to plot. Must be provided, and only one at a time.
#' @param log.scale Logical, if TRUE, plots on a log scale. Defaults to FALSE.
#' @param dim.boundaries Numeric vector, independent block boundaries to plot for comparison. If empty, the argument is ignored.
#' @param y.lim Numeric vector of length 2, limits for the y-axis of the plots. If NA, defaults to automatic limits.
#' @param print.plots Logical, if TRUE, prints the plots to the current device; if FALSE, only returns them.
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @return List of ggplot objects containing the decomposed rate-count plots.
#' @noRd
.plot_ratecount_decomposed <- function(
    wisp.results,
    species,
    log.scale      = FALSE,
    dim.boundaries = c(),
    y.lim          = NULL,
    print.plots    = FALSE,
    verbose        = TRUE
  ) {

    # Check length of species and get number of contexts
    if (length(species) != 1) stop("plot(model, type = \"ratecount\", decompose = TRUE) can only be given one species at a time.")
    if (verbose) .snk_report_progress("Making decomposed rate-count plots")
    n_contexts <- length(wisp.results$grouping.variables$context.lvls)
    
    # Set y limits
    if (is.null(y.lim)) {
      ymax <- max(
        wisp.results$count.data.summed[wisp.results$count.data.summed$species == species, c("count", "pred")],
        na.rm = TRUE
      ) * 1.05
      if (log.scale) {
        ymax <- max(
          wisp.results$count.data.summed[wisp.results$count.data.summed$species == species, c("count.log", "pred.log")],
          na.rm = TRUE
        ) * 1.05
      }
      y.lim <- c(0, ymax)
    }
    
    # Get random levels 
    ran_lvls <- wisp.results$grouping.variables$ran.lvls
    ran_lvls <- ran_lvls[ran_lvls != "none"]
    
    # Change font sizes 
    wisp.results$plot.settings$title_size  <- wisp.results$plot.settings$title_size  * 0.75
    wisp.results$plot.settings$axis_size   <- wisp.results$plot.settings$axis_size   * 0.9
    wisp.results$plot.settings$legend_size <- wisp.results$plot.settings$legend_size * 0.9
    
    # Set alpha levels
    input_rows <- 6 + length(ran_lvls)
    input <- data.frame(
      count.alpha.none = as.numeric(rep(NA,   input_rows)),
      count.alpha.ran  = as.numeric(rep(NA,   input_rows)),
      pred.alpha.none  = as.numeric(rep(NA,   input_rows)),
      pred.alpha.ran   = as.numeric(rep(NA,   input_rows)),
      rans.to.print    = as.character(rep(NA, input_rows)),
      stringsAsFactors = FALSE
    )
    rownames(input) <- c(
      "full rate-count plot", 
      "observed counts", 
      "extrapolated counts", 
      "observed predictions", 
      "extrapolated predictions", 
      "extrapolated counts and predictions", 
      paste0("sample ", as.character(ran_lvls))
    )
    for (r in 1:input_rows) {
      if (r == 2) {
        # observed counts
        input[r,1:4] <- as.numeric(c(0,1,0,0))
      } else if (r == 3) {
        # extrapolated counts
        input[r,1:4] <- as.numeric(c(1,0,0,0))
        input[r,5] <- "none"
      } else if (r == 4) {
        # observed predictions
        input[r,1:4] <- as.numeric(c(0,0,0,1))
      } else if (r == 5) {
        # extrapolated predictions
        input[r,1:4] <- as.numeric(c(0,0,1,0))
        input[r,5] <- "none"
      } else if (r == 6) {
        # extrapolated counts and predictions
        input[r,1:4] <- as.numeric(c(1,0,1,0))
        input[r,5] <- "none"
      } else if (r > 5) {
        # random levels
        input[r,1:4] <- as.numeric(c(0,1,0,1))
        input[r,5] <- ran_lvls[r - 6]
      }
    }
    
    plots.decomp         <- list()
    length(plots.decomp) <- input_rows * n_contexts
    name_vec             <- c()
    for (c in c(1:n_contexts)) {
      name_vec <- c(name_vec, paste0(rownames(input), "_", wisp.results$grouping.variables$context.lvls[c]))
    }
    names(plots.decomp) <- name_vec
    for (r in 1:input_rows) {
      
      rans.to.print <- input$rans.to.print[r]
      if (r == 1 | r == 2 | r == 4) rans.to.print <- ran_lvls
      plots.all <- .plot_ratecount(
        wisp.results     = wisp.results,
        log.scale        = log.scale,
        CI_style         = FALSE,
        dim.boundaries   = dim.boundaries,
        y.lim            = y.lim,
        count.alpha.none = input$count.alpha.none[r],
        count.alpha.ran  = input$count.alpha.ran[r],
        pred.alpha.none  = input$pred.alpha.none[r],
        pred.alpha.ran   = input$pred.alpha.ran[r],
        rans.to.print    = rans.to.print,
        species          = c(species),
        verbose          = FALSE
      )
      for (c in c(1:n_contexts)) {
        c_name     <- wisp.results$grouping.variables$context.lvls[c]
        r_name     <- rownames(input)[r]
        plot_title <- r_name 
        if (n_contexts > 1) plot_title <- paste0(r_name, ", ", c_name)
        plots.decomp[[paste0(r_name, "_", c_name)]] <- plots.all[[c]] + 
          ggtitle(plot_title) + 
          theme(legend.position = "bottom")
      }
      
    }

    if (print.plots) {
      for (i in seq_along(plots.decomp)) {
        print(plots.decomp[[i]])
      }
    }

    return(plots.decomp)

  }

#' @param wisp.results List, output of the wisp function.
#' @param print.plots Logical, if TRUE, prints the plots to the current graphics device.
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @param ran.seed Integer, random seed for reproducibility. Defaults to 1234. If NULL, no seed set.
#' @return List of ggplot objects containing plots of representative parameter distributions, Shapiro-Wilk normality test results, and autocorrelation plots for bootstrap and MCMC parameter estimates.
#' @noRd
.plot_MCMC_bs_comparison <- function(
    wisp.results,
    print.plots = FALSE,
    verbose     = TRUE,
    ran.seed    = 1234
  ) {
    
    # For each parameter in the model, both bootstrapping (bs) and the MCMC simulation will 
    # produce a distribution of parameter estimates. We expect that distribution to be normal,
    # which suggests that the estimates are stable. For each parameter and each method (bs and MCMC), 
    # we can quantify "how normal" the estimate distribution is by computing the Shapiro-Wilk normality 
    # p-value on small resamples of the estimate. Higher p-values mean more like a normal distribution, 
    # lower p-values mean less like a normal distribution. We get a single p-value for each parameter 
    # by taking the mean of the resamples, then, for each of bs and MCMC, we'll have a distribution of p-values, 
    # one p-value per parameter. We can then compare the distributions of p-values for bs and MCMC by 
    # looking at their density plots to see if one systematically produces more normal distributions than the other.
    
    # Ensure reproducibility (sampling via Shapiro test not very stable)
    if (!is.null(ran.seed)) set.seed(ran.seed)
    
    # Grab data
    param_mcmc <- wisp.results[["sample.params.MCMC"]]
    param_bs   <- wisp.results[["sample.params.bs"]]
    if (is.null(param_bs) || is.null(param_mcmc) || length(param_bs) == 0 || length(param_mcmc) == 0) {
      return(NULL)
    }
    
    if (verbose) .snk_report_progress("Making MCMC vs bootstrap parameter distribution comparison plots")
    
    # Find mean "normality" (p-value of shaprio test) for each parameter, on each method
    dens_list <- lapply(
      1:ncol(param_mcmc), 
      function(pnum) {
        mcmc_vals    <- param_mcmc[, pnum]
        bs_vals      <- param_bs[,   pnum]
        n_resamples  <- 100
        mcmc_sw_stat <- rep(NA, n_resamples)
        bs_sw_stat   <- rep(NA, n_resamples)
        
        sample_size            <- 35
        throw_bs_warning       <- FALSE
        throw_MCMC_warning     <- FALSE
        for (i in 1:n_resamples) {
          mcmc_vals_sample     <- sample(mcmc_vals, sample_size, replace = TRUE)
          bs_vals_sample       <- sample(bs_vals,   sample_size, replace = TRUE)
          if (length(unique(mcmc_vals_sample)) > 1) {
            mcmc_sw_stat[i]    <- shapiro.test(mcmc_vals_sample)$p.value
          } else {
            mcmc_sw_stat[i]    <- NA
            throw_MCMC_warning <- TRUE
          }
          if (length(unique(bs_vals_sample)) > 1) {
            bs_sw_stat[i]      <- shapiro.test(bs_vals_sample)$p.value
          } else {
            bs_sw_stat[i]      <- NA
            throw_bs_warning   <- TRUE
          }
        }
        if (throw_bs_warning) {
          warning("Some parameters had only one unique bootstrap resample value, Shapiro test not computed for them.")
        }
        if (throw_MCMC_warning) {
          warning("Some parameters had only one unique MCMC resample value, Shapiro test not computed for them.")
        }
        
        return(
          data.frame(
            sw_stat = c(mean(mcmc_sw_stat), mean(bs_sw_stat)),
            method = as.factor(c("MCMC", "Bootstrap"))
          )
        )
      }
    )
    
    df_dens <- do.call(rbind, dens_list)
    
    # Plot
    plot_comparison_Shapiro <- ggplot(df_dens, aes(x = sw_stat, color = method)) +
      geom_density(linewidth = 1.2) +
      theme_minimal() +
      labs(
        title = "Shapiro-Wilk Normality Test on Resampled Parameters", 
        x     = "Shapiro-Wilk Normality Test p-value", 
        y     = "Density"
      ) +
      theme(
        plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
        axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
        axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
        legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
        legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    # For each method, order parameters by "normality" (p-value of shaprio test)
    mcmc_pvals <- rep(NA, ncol(param_mcmc))
    bs_pvals   <- rep(NA, ncol(param_bs))
    for (p in 1:ncol(param_mcmc)) {
      mcmc_vals    <- param_mcmc[, p]
      bs_vals      <- param_bs[, p]
      n_resamples  <- 100
      mcmc_sw_stat <- rep(NA, n_resamples)
      bs_sw_stat   <- rep(NA, n_resamples)
      
      sample_size <- 35
      for (i in 1:n_resamples) {
        mcmc_vals_sample <- sample(mcmc_vals, sample_size, replace = TRUE)
        bs_vals_sample   <- sample(bs_vals, sample_size, replace = TRUE)
        mcmc_sw_stat[i]  <- shapiro.test(mcmc_vals_sample)$p.value
        bs_sw_stat[i]    <- shapiro.test(bs_vals_sample)$p.value
      }
      mcmc_pvals[p] <- mean(mcmc_sw_stat)
      bs_pvals[p]   <- mean(bs_sw_stat)
    }
    mcmc_pvals_order <- order(mcmc_pvals)
    bs_pvals_order   <- order(bs_pvals)
    
    # Take 10 equally spaced parameteres from the ordered list
    take             <- 10
    mcmc_pvals_order <- mcmc_pvals_order[as.integer(seq(1,length(mcmc_pvals_order), length.out = take))]
    bs_pvals_order   <- bs_pvals_order[as.integer(seq(1,length(bs_pvals_order), length.out = take))]
    
    # Precompute density estimates for each param and group
    dens_list <- lapply(
      1:take, 
      function(pnum) {
        mcmc_vals <- param_mcmc[, mcmc_pvals_order[pnum]]
        bs_vals   <- param_bs[, bs_pvals_order[pnum]]
        
        # Density and centering
        d_mcmc    <- density(mcmc_vals)
        d_bs      <- density(bs_vals)
        mcmc_peak <- d_mcmc$x[which.max(d_mcmc$y)]
        bs_peak   <- d_bs$x[which.max(d_bs$y)]
        
        # Return centered density curves
        return(
          data.frame(
            x = c(d_mcmc$x - mcmc_peak, d_bs$x - bs_peak),
            y = c(d_mcmc$y, d_bs$y),
            method = rep(c("MCMC", "Bootstrap"), each = length(d_mcmc$x)),
            param = factor(pnum)
          )
        )
      }
    )
    
    df_dens   <- do.call(rbind, dens_list)
    df_dens$y <- log(df_dens$y+1)
    
    # Plot precomputed densities
    plot_comparison_density <- ggplot(df_dens, aes(x = x, y = y, color = method, method = interaction(method, param))) +
      geom_line(linewidth = 1) +
      theme_minimal() +
      labs(
        title = "Resampled Parameter Distribution Comparison",
        x     = "Parameter Value Centered with Peak Density at Zero", 
        y     = "Log Density + 1"
      ) +
      theme(
        plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
        axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
        axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
        legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
        legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    # Grab sample results
    sample_results_MCMC <- wisp.results$sample.params.MCMC
    sample_results_bs   <- wisp.results$sample.params.bs
    
    # Compute correlations
    n_params <- ncol(sample_results_MCMC)
    if (n_params != ncol(sample_results_bs)) {
      stop("Sample results from MCMC and bootstrap have different number of parameters")
    }
    # ... for MCMC random walk steps
    cor_MCMC       <- rep(NA, n_params)
    n_samples_MCMC <- nrow(sample_results_MCMC)
    for (i in seq_len(n_params)) {
      cor_MCMC[i] <- cor(
        x      = sample_results_MCMC[c(1:(n_samples_MCMC-1)),i], 
        y      = sample_results_MCMC[c(2:n_samples_MCMC),i],
        method = "pearson"
      )
    }
    # ... for bootstraps (control, expect no correlation) 
    cor_bs       <- rep(NA, n_params)
    n_samples_bs <- nrow(sample_results_bs)
    for (i in seq_len(n_params)) {
      cor_bs[i] <- cor(
        x      = sample_results_bs[c(1:(n_samples_bs-1)),i], 
        y      = sample_results_bs[c(2:n_samples_bs),i],
        method = "pearson"
      )
    }
    
    # Make summary table
    den_MCMC            <- density(cor_MCMC)
    den_bs              <- density(cor_bs)
    sample_correlations <- data.frame(
      density  = log(c(den_MCMC$y, den_bs$y) + 1),
      auto_cor = c(den_MCMC$x, den_bs$x),
      method   = c(rep("MCMC", length(den_MCMC$x)), rep("Bootstrap", length(den_bs$x)))
    )
    
    # Make summary density plot 
    plot_sample_correlations <- ggplot(sample_correlations, aes(x = auto_cor, y = density, color = method)) +
      geom_line(linewidth = 1.2) +
      theme_minimal() +
      labs(
        title = "Next-step Autocorrelation Between Parameter Resamples", 
        x     = "Autocorrelation", 
        y     = "Log Density + 1"
      ) +
      theme(
        plot.title       = element_text(size = wisp.results$plot.settings$title_size, hjust = 0.5),
        axis.title       = element_text(size = wisp.results$plot.settings$axis_size),
        axis.text        = element_text(size = wisp.results$plot.settings$axis_size),
        legend.title     = element_text(size = wisp.results$plot.settings$legend_size),
        legend.text      = element_text(size = wisp.results$plot.settings$legend_size),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA)
      )
    
    if (print.plots) {
      grid.arrange(
        plot_comparison_density,
        plot_comparison_Shapiro,
        plot_sample_correlations,
        ncol = 1
      )
    }
    
    return(
      list(
        plot_sample_correlations = plot_sample_correlations,
        plot_comparison_Shapiro  = plot_comparison_Shapiro,
        plot_comparison_density  = plot_comparison_density
      )
    )
    
  }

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
