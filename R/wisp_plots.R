
# Plotting methods #####################################################################################################
#
# plot.wisp() is the one exported entry point; wisp() itself makes its live preview plots through the same internal
# dispatcher, .wisp_plot(). Each plot type has one function that prepares the data (.wisp_plot_<type>) and hands it to
# small top-level "builder" functions (.rc_*, .ts_*, .param_plot, ...) that make the ggplot objects.
#
# The builders are deliberately top-level functions that receive only the data they draw: a ggplot object keeps the
# environment it was built in, so a plot built inside a function that also holds the fitted model drags a copy of
# the whole model along whenever it is saved, cached or sent to another process.

# Appearance settings ##################################################################################################

#' Appearance settings shared by \code{wisp()}'s \code{plot.settings} and \code{plot.wisp()}.
#'
#' The names here are the single source of truth: every one of them is accepted both as an element of
#' \code{plot.settings} and as an argument of \code{plot()}, under the same name.
#' @noRd
.wisp_plot_defaults <- function() {
  list(
    print.plots             = TRUE,
    dim.boundaries          = NULL,
    log.scale               = FALSE,
    splitting_factor        = NULL,
    CI_style                = TRUE,
    splitting_factor_colors = c(120, 240),
    colors                  = NULL,
    plot_title              = NULL,
    x_label                 = NULL,
    y_label                 = NULL,
    y.lim                   = NULL,
    label_size              = NA_real_,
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
}

#' Rename \code{dim.bounds}, the name \code{plot.settings} used for \code{dim.boundaries} before 2.7.1, and
#' give \code{label_size = NA} its numeric type.
#' @noRd
.wisp_alias_settings <- function(settings) {
  if (!is.list(settings)) return(settings)  # left for the caller's own checks to report
  if ("dim.bounds" %in% names(settings)) {
    if ("dim.boundaries" %in% names(settings)) {
      stop("Give only one of dim.boundaries and dim.bounds (its name before version 2.7.1)")
    }
    names(settings)[names(settings) == "dim.bounds"] <- "dim.boundaries"
  }
  # A plain NA is logical; label_size is numeric
  if (length(settings[["label_size"]]) == 1 && is.na(settings[["label_size"]])) settings[["label_size"]] <- NA_real_
  settings
}

#' Put \code{new} settings over \code{base}, keeping elements that are set to NULL.
#' @noRd
.wisp_merge_settings <- function(base, new) {
  for (s in names(new)) base[s] <- new[s]
  base
}

#' The settings a plot is made with: built-in defaults, then the model's own \code{plot.settings}, then whatever
#' was given in the \code{plot()} call.
#' @noRd
.wisp_plot_opts <- function(x, given = list()) {
  opts   <- .wisp_plot_defaults()
  stored <- x$plot.settings
  if (is.null(stored)) stored <- list()
  new_names <- c("dim.boundaries", "colors", "plot_title", "x_label", "y_label", "y.lim")
  if (!any(new_names %in% names(stored))) {
    # A model fitted before 2.7.1: boundaries are under their old name, and label_size was stored but never used
    stored["dim.boundaries"] <- list(stored[["dim.bounds"]])
    stored[["label_size"]]   <- NA_real_
  }
  keep       <- intersect(names(stored), names(opts))
  opts[keep] <- stored[keep]
  .wisp_merge_settings(opts, .wisp_alias_settings(given))
}

#' Which plot types each type-specific setting affects (settings not listed here affect every type).
#' @noRd
.wisp_setting_types <- list(
  log.scale               = c("ratecount", "timeseries", "species.summary"),
  CI_style                = c("ratecount", "species.summary"),
  dim.boundaries          = c("ratecount", "species.summary"),
  y.lim                   = c("ratecount", "species.summary"),
  label_size              = c("ratecount", "species.summary"),
  count_size              = c("ratecount", "species.summary"),
  count_jitter            = c("ratecount", "species.summary"),
  count.alpha.ran         = c("ratecount", "species.summary"),
  count.alpha.none        = c("ratecount", "species.summary"),
  pred.alpha.ran          = c("ratecount", "species.summary"),
  pred.alpha.none         = c("ratecount", "species.summary"),
  splitting_factor        = c("timeseries"),
  splitting_factor_colors = c("ratecount", "timeseries", "species.summary"),
  plot_title              = c("ratecount", "timeseries", "parameters", "effect.dist", "MCMC.walks", "MCMC.bs.comparison"),
  x_label                 = c("ratecount", "timeseries", "parameters", "effect.dist", "MCMC.walks", "MCMC.bs.comparison"),
  y_label                 = c("ratecount", "timeseries", "parameters", "effect.dist", "MCMC.walks", "MCMC.bs.comparison")
)

#' Arguments that only one plot type takes.
#' @noRd
.wisp_type_args <- list(
  ratecount          = "rans.to.print",
  timeseries         = "tertiary_effects",
  parameters         = c("violin", "species.classes", "mc_type"),
  effect.dist        = character(),
  species.summary    = "contexts",
  MCMC.walks         = "low_samples",
  MCMC.bs.comparison = "ran.seed"
)

# Shared pieces ########################################################################################################

#' Text sizes and the white background every wisp plot uses; \code{...} adds further theme elements.
#' @noRd
.wisp_theme <- function(st, ...) {
  theme(
    plot.title       = element_text(size = st$title_size, hjust = 0.5),
    axis.title       = element_text(size = st$axis_size),
    axis.text        = element_text(size = st$axis_size),
    legend.title     = element_text(size = st$legend_size),
    legend.text      = element_text(size = st$legend_size),
    ...,
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
}

#' @noRd
.wisp_white <- function() {
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background  = element_rect(fill = "white", colour = NA)
  )
}

#' Evenly spaced hues at fixed chroma and luminance.
#' @noRd
.wisp_qualitative <- function(n, h) {
  colorspace::qualitative_hcl(
    n = n, h = h, c = 80, l = 60, fixup = TRUE, alpha = 1, palette = NULL, rev = FALSE, register = ""
  )
}

#' One hue, from light to dark.
#' @noRd
.wisp_sequential <- function(n, h) {
  colorspace::sequential_hcl(
    n = n, h = h, c = c(25, 75), l = c(75, 40), fixup = TRUE, alpha = 1, palette = NULL, rev = FALSE, register = ""
  )
}

#' ggplot2's default discrete colors, used to fill in levels the user did not give a color for.
#' @noRd
.wisp_hue <- function(n) {
  grDevices::hcl(h = seq(15, 375, length.out = n + 1)[seq_len(n)], c = 100, l = 65)
}

#' What can be colored, as the names of a \code{colors} list.
#' @noRd
.wisp_color_keys <- c("treatment", "species", "block", "parameter", "method", "walks", "nll", "histogram", "boundary")

#' Stop if the colors were given in this \code{plot()} call; otherwise (they came from \code{plot.settings}, which
#' every plot type reads) warn and return \code{fallback}, so that a fit is never lost to a color setting.
#' @noRd
.wisp_color_problem <- function(opts, msg, fallback) {
  if ("colors" %in% opts$.explicit) stop(msg, call. = FALSE)
  warning(msg, "; using the default colors", call. = FALSE)
  fallback
}

#' The colors the user gave for \code{key}, or NULL. A plain vector applies to the plot type's main color group.
#' @noRd
.wisp_user_colors <- function(opts, key) {
  cl <- opts$colors
  if (is.null(cl)) return(NULL)
  if (is.list(cl)) {
    bad <- setdiff(names(cl), .wisp_color_keys)
    if (is.null(names(cl)) || any(names(cl) == "") || length(bad) > 0) {
      return(.wisp_color_problem(
        opts,
        paste0("colors must be a character vector, or a list with names from: ", paste(.wisp_color_keys, collapse = ", ")),
        NULL
      ))
    }
    return(cl[[key]])
  }
  if (identical(key, opts$.color_key)) cl else NULL
}

#' The colors to use for \code{key}: \code{defaults}, with the user's colors put over them.
#'
#' \code{defaults} is one color per level, named by level where the levels have names. The user's colors are matched
#' by name if they are named, and otherwise taken in the order of \code{defaults}, in which case there must be one
#' per level.
#' @noRd
.wisp_colors <- function(opts, key, defaults) {
  user <- .wisp_user_colors(opts, key)
  if (is.null(user)) return(defaults)
  lv    <- names(defaults)
  intro <- paste0("colors for \"", key, "\" ")
  lvls  <- if (is.null(lv)) "" else paste0(" (", paste(lv, collapse = ", "), ")")
  if (!is.character(user)) {
    return(.wisp_color_problem(opts, paste0(intro, "must be a character vector"), defaults))
  }
  if (is.null(names(user)) || is.null(lv)) {
    if (length(user) != length(defaults)) {
      return(.wisp_color_problem(
        opts, paste0(intro, "need ", length(defaults), " color(s)", lvls, ", but ", length(user), " were given"), defaults
      ))
    }
    return(stats::setNames(unname(user), lv))
  }
  bad <- setdiff(names(user), lv)
  if (length(bad) > 0) {
    return(.wisp_color_problem(
      opts, paste0(intro, "are named for unknown level(s): ", paste(bad, collapse = ", "), "; the levels are", lvls), defaults
    ))
  }
  defaults[names(user)] <- user
  defaults
}

#' Size of the text labelling dimension boundaries.
#' @noRd
.wisp_boundary_label_size <- function(st, scale = 1) {
  if (is.na(st$label_size)) 0.4 * scale * st$axis_size else scale * st$label_size
}

#' Vertical lines at the dimension boundaries, labelled if the boundaries are named.
#' @noRd
.wisp_boundary_layers <- function(st, label_size) {
  bounds <- st$dim.boundaries
  layers <- list(
    geom_vline(xintercept = bounds, color = st$boundary_color, linetype = "dotdash", linewidth = 1, na.rm = TRUE)
  )
  if (!is.null(names(bounds))) {
    layers <- c(layers, list(
      geom_label(
        data        = data.frame(x = bounds, label = names(bounds)),
        aes(x = x, y = Inf, label = label),
        vjust       = 1,
        hjust       = -0.2,
        color       = "gray30",
        fill        = "gray90",
        linewidth   = 0,
        size        = label_size,
        inherit.aes = FALSE,
        fontface    = "bold"
      ),
      coord_cartesian(clip = "off")
    ))
  }
  rm(bounds)
  layers
}

#' Replace titles and axis labels with the user's. A single string goes on every plot; a vector named by plot
#' (the names of the returned list) goes on the plots it names.
#' @noRd
.wisp_apply_labels <- function(plots, opts) {
  lab_arg <- c(plot_title = "title", x_label = "x", y_label = "y")
  for (what in names(lab_arg)) {
    v <- opts[[what]]
    if (is.null(v)) next
    explicit <- what %in% opts$.explicit
    problem  <- NULL
    if (!is.character(v)) {
      problem <- paste0(what, " must be a character string, or a character vector named by plot")
    } else if (is.null(names(v))) {
      if (length(v) == 1) {
        v <- stats::setNames(rep(v, length(plots)), names(plots))
      } else {
        problem <- paste0(
          what, " must be a single string, or a vector named by plot; the plots are: ", paste(names(plots), collapse = ", ")
        )
      }
    } else if (explicit && length(setdiff(names(v), names(plots))) > 0) {
      problem <- paste0(
        what, " names unknown plot(s): ", paste(setdiff(names(v), names(plots)), collapse = ", "),
        "; the plots are: ", paste(names(plots), collapse = ", ")
      )
    }
    if (!is.null(problem)) {
      if (explicit) stop(problem, call. = FALSE)
      warning(problem, "; ", what, " ignored", call. = FALSE)
      next
    }
    for (nm in intersect(names(v), names(plots))) {
      if (inherits(plots[[nm]], "ggplot")) {
        plots[[nm]] <- plots[[nm]] + do.call(labs, stats::setNames(list(v[[nm]]), lab_arg[[what]]))
      }
    }
  }
  plots
}

#' Print the plots of one \code{plot()} call to the current graphics device.
#' @noRd
.wisp_print_plots <- function(plots, type) {
  if (type == "MCMC.walks") {
    shown <- plots[!vapply(plots, is.null, logical(1))]
    if (length(shown) > 1) {
      do.call(grid.arrange, c(unname(shown), list(ncol = 1)))
    } else {
      print(shown[[1]])
    }
  } else if (type == "MCMC.bs.comparison") {
    grid.arrange(
      plots$plot_comparison_density,
      plots$plot_comparison_Shapiro,
      plots$plot_sample_correlations,
      ncol = 1
    )
  } else {
    for (p in plots) if (!is.null(p)) print(p)
  }
  invisible(NULL)
}

# Dispatch #############################################################################################################

#' Make the plots of one type with fully resolved settings. Used by \code{plot.wisp()} and by \code{wisp()} itself.
#'
#' @param x List, output of the wisp function (classed or not).
#' @param opts List, settings as returned by \code{.wisp_plot_opts()}.
#' @param species Character vector of species levels, c() for all.
#' @param extra List, arguments specific to \code{type}.
#' @param explicit Character vector, names of the settings given in the \code{plot()} call itself; problems with
#'   those are errors, while problems with settings read from \code{plot.settings} are warnings.
#' @noRd
.wisp_plot <- function(
    x,
    type,
    opts,
    print.plots = FALSE,
    verbose     = TRUE,
    species     = c(),
    decompose   = FALSE,
    extra       = list(),
    explicit    = character()
  ) {

    opts$.explicit  <- explicit
    opts$.color_key <- c(
      ratecount = "treatment", timeseries = "block", parameters = "parameter", effect.dist = "histogram",
      species.summary = "treatment", MCMC.walks = "walks", MCMC.bs.comparison = "method"
    )[[type]]

    if (type == "species.summary") {
      do.call(.wisp_plot_species_summary, c(list(x = x, opts = opts, species = species, verbose = verbose), extra))
      return(invisible(NULL))
    }

    common <- list(x = x, opts = opts, verbose = verbose)
    plots  <- switch(
      type,
      ratecount = if (decompose) {
        .wisp_plot_ratecount_decomposed(x = x, opts = opts, species = species, verbose = verbose)
      } else {
        do.call(.wisp_plot_ratecount, c(common, list(species = species), extra))
      },
      timeseries         = do.call(.wisp_plot_timeseries, c(common, list(species = species), extra)),
      parameters         = do.call(.wisp_plot_parameters, c(common, list(species = species), extra)),
      effect.dist        = do.call(.wisp_plot_effect_dist, c(common, extra)),
      MCMC.walks         = do.call(.wisp_plot_MCMC_walks, c(common, extra)),
      MCMC.bs.comparison = do.call(.wisp_plot_MCMC_bs_comparison, c(common, extra))
    )
    if (is.null(plots)) return(NULL)

    plots <- .wisp_apply_labels(plots, opts)
    if (print.plots) .wisp_print_plots(plots, type)
    plots

  }

#' Plot a fitted wisp model
#'
#' S3 method for \code{\link[graphics]{plot}} on objects returned by \code{\link{wisp}} (class \code{"wisp"}). Pick
#' which plot to make with \code{type}. (This replaces the pre-2.6.0 API, where each plot had its own dotted,
#' \code{plot.*}-named function; see \code{vignette("release_notes", package = "wispack")} for the old-name to
#' \code{type} mapping.)
#'
#' @section Appearance settings:
#' The arguments after \code{...} control how plots look. Each has the same name as an element of the
#' \code{plot.settings} argument of \code{\link{wisp}}, and each defaults to the value the model was fitted with
#' (\code{x$plot.settings}), so re-plotting a model reuses its own settings unless they are overridden here. Every
#' element of \code{plot.settings} can be given here, and every appearance argument here can be set in
#' \code{plot.settings}. Because they come after \code{...}, they must be named in full.
#'
#' The one exception is \code{print.plots}: \code{plot.settings$print.plots} only controls the preview plots printed
#' during the fit, while this function's own \code{print.plots} defaults to \code{TRUE} regardless.
#'
#' A setting that a given \code{type} does not use is ignored, with a warning if it was given in the call.
#' Models fitted before version 2.7.1 store \code{dim.boundaries} under its older name, \code{dim.bounds}; both
#' names are still accepted, here and in \code{plot.settings}.
#'
#' @section Titles and axis labels:
#' \code{plot_title}, \code{x_label} and \code{y_label} replace the built-in text. A call usually returns several
#' plots. A single string is put on every plot of the call; a character vector named by plot (the names of the
#' returned list) sets them one by one, leaving the plots it does not name as they are:
#' \preformatted{
#' p <- plot(model, type = "ratecount", print.plots = FALSE)
#' names(p)
#' plot(model, type = "ratecount", plot_title = c(plot_all = "All genes"), x_label = "Cortical depth (bin)")
#' }
#'
#' @section Colors:
#' \code{colors} sets the colors of the plotted data (lines, points, ribbons and bars), not of the plot background or
#' text. It is a named list saying what to color, with one color per level of that thing:
#' \itemize{
#'    \item \code{treatment}: the treatment levels of rate-count plots (\code{x$treatment$names}), one color each.
#'    \item \code{species}: the species levels, in the reference-level rate-count plot.
#'    \item \code{block}: the lines of time-series plots, which are blocks, or blocks within each level of the splitting factor (named as in the plot's legend, e.g. \code{"Block 1, left"}).
#'    \item \code{parameter}: parameter plots, by kind of parameter: \code{rate}, \code{point} (transition points) and \code{slope}.
#'    \item \code{method}: \code{MCMC} and \code{Bootstrap}, in the MCMC-bootstrap comparison plots.
#'    \item \code{walks}: colors to interpolate between for the parameter walks of the MCMC walk plots (any number).
#'    \item \code{nll}: \code{neg.loglik} and \code{penalized}, in the MCMC negative-log-likelihood plot.
#'    \item \code{histogram}: the single fill color of the effect-distribution histograms.
#'    \item \code{boundary}: the single color of the dimension-boundary lines.
#' }
#' Each element is a character vector of colors. If it is named, the names are matched to the levels and the levels
#' it leaves out keep their default colors; if it is unnamed, it must give one color per level, in order. For example,
#' \code{colors = list(treatment = c(ref = "black", right = "firebrick"), boundary = "gray50")}. As a shorthand, a
#' plain character vector is taken as the colors of the main group of the plot being made: \code{treatment} for
#' rate-count plots, \code{block} for time series, \code{parameter} for parameter plots, \code{histogram} for effect
#' distributions, \code{walks} for MCMC walks and \code{method} for the MCMC-bootstrap comparison. In
#' \code{plot.settings}, where the colors are read by every plot type, use the list form. The hues of the default
#' treatment and block colors can also be moved with \code{splitting_factor_colors}.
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
#' @param print.plots Logical, defaults to TRUE. If TRUE, prints the plot(s) to the current graphics device; if FALSE, only returns them (without printing). Has no effect for \code{type = "species.summary"}, which always prints its combined plot (see the "species.summary" section below).
#' @param verbose Logical, defaults to TRUE. If TRUE, prints updates about the plotting process.
#' @param species Character vector, or the string \code{"all"} (the default), giving which species level(s) to include. Only used by \code{type \%in\% c("ratecount", "timeseries", "parameters", "species.summary")}; passing a non-default \code{species} for any other \code{type} raises a warning and is otherwise ignored. When \code{decompose = TRUE}, \code{species} must be exactly one species level (i.e. not \code{"all"}, and not a multi-element vector), or a clear error is raised.
#' @param decompose Logical, defaults to FALSE. Only meaningful when \code{type = "ratecount"}; if TRUE, plots the individual pieces of the rate-count plot (data points only, fit lines only, and data points plus fit lines for individual random levels) for a single species separately, instead of the ordinary combined rate-count plot. This replaces the pre-2.6.0 \code{type = "decomposition"} (see \code{vignette("release_notes", package = "wispack")}). Setting \code{decompose = TRUE} for any other \code{type} is an error.
#' @param ... Arguments specific to the plot selected by \code{type}; see the sections below. An argument the selected \code{type} does not take is an error.
#' @param plot_title,x_label,y_label Character, text to use in place of the built-in plot title and axis labels: a single string, or a vector named by plot. See the "Titles and axis labels" section. Not used by \code{type = "species.summary"}.
#' @param colors Named list of character vectors (or, as a shorthand, one character vector) giving the colors of the plotted data. See the "Colors" section.
#' @param title_size,axis_size,legend_size Numeric, text sizes (in points) of the plot title, of the axis titles and tick labels, and of the legend.
#' @param label_size Numeric, size of the text labelling dimension boundaries, in the millimeter units of \code{\link[ggplot2]{geom_label}}. If NA, it follows \code{axis_size}.
#' @param count_size,count_jitter Numeric, size of the points showing observed counts in rate-count plots, and the width of the horizontal jitter applied to them.
#' @param log.scale Logical, if TRUE, plots rates and counts on a log scale; if FALSE, plots raw rates and counts. Used by rate-count and time-series plots.
#' @param CI_style Logical, if TRUE, rate-count plots show predicted lines with confidence-interval shading; if FALSE, predicted lines for each random level together with the observed counts. Has no effect when \code{decompose = TRUE}.
#' @param dim.boundaries Numeric vector, independent block boundaries to mark on rate-count plots with vertical lines; if it is named, the names label the lines. NULL for none.
#' @param y.lim Numeric vector of length 2, limits for the y-axis of rate-count plots. If NULL, the limits are automatic.
#' @param splitting_factor Character string, the name of the fixed effect by which to split time-series plots. If NULL, the first non-timeseries fixed effect is used. If "none", will not split.
#' @param splitting_factor_colors Numeric vector of two hues (0 to 360), one for each level of the splitting factor, from which the default treatment and block colors are made.
#' @param count.alpha.none,count.alpha.ran Numeric, transparency of the count points of rate-count plots, for the random level "none" and for the other random levels. Have no effect when \code{decompose = TRUE}.
#' @param pred.alpha.none,pred.alpha.ran Numeric, transparency of the predicted lines of rate-count plots, for the random level "none" and for the other random levels. Have no effect when \code{decompose = TRUE}.
#' @return The return value depends on \code{type}; see the sections below. Most types return a named list of ggplot objects, except \code{type = "species.summary"}, which returns nothing (plots are printed to the current graphics device) and \code{type = "MCMC.walks"} and \code{type = "MCMC.bs.comparison"}, which return \code{NULL} if the model lacks the samples they need.
#'
#' @section ratecount:
#' Takes wisp model results (a fitted line) and observed data (counts) and plots them together for visual comparison. Can also include independent block boundaries for comparison if provided. With \code{decompose = TRUE}, instead returns the individual pieces of this plot (data points only, fit lines only, and data points plus fit lines for individual random levels) for a single species, plotted separately.
#' \itemize{
#'    \item \code{rans.to.print} Character vector, list of random levels to include on each species plot. If c(), all random levels are included. Not accepted when \code{decompose = TRUE}.
#' }
#' Returns a list of ggplot objects for rate-count plots (or, with \code{decompose = TRUE}, for the decomposed rate-count plots).
#'
#' @section timeseries:
#' Plots timeseries effects from wisp results, separated by a splitting factor (e.g., hemisphere).
#' \itemize{
#'    \item \code{tertiary_effects} Character vector, or NULL (default). Any fixed effects besides \code{timeseries} and the splitting factor are pruned down to a single level before rates are reconstructed (otherwise treatments belonging to different levels of those extra fixed effects would be mixed together). If NULL, each such fixed effect is pruned down to its reference level. Otherwise, for each additional fixed effect, if one of the levels named in \code{tertiary_effects} matches one of its levels, that level is used instead of the reference level.
#' }
#' Returns a list of ggplot objects for timeseries plots.
#'
#' @section parameters:
#' Makes nicely formatted violin (or bar) plots of the fitted wisp parameters, including confidence intervals if stat information is available.
#' \itemize{
#'    \item \code{violin} Logical, if TRUE (default), plots violin plots for each parameter; if FALSE, uses bar plots.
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
#' Summarizes all important information (rate-count, residual, and parameter plots) for one or more individual species levels, each on one combined plot. Note that \code{wisp()} does not store built plot objects on its return value, so this always rebuilds the rate-count, residual, and parameter plots it needs fresh from \code{x}. Unlike every other \code{type}, this one always prints its combined plots to the current graphics device; \code{print.plots} has no effect here, and neither do \code{plot_title}, \code{x_label} and \code{y_label}.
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
#'
#' # Change the text and its size, and the color of the fitted line
#' rc <- plot(
#'   model,
#'   type        = "ratecount",
#'   plot_title  = "Simulated counts",
#'   x_label     = "Position (bin)",
#'   y_label     = "Counts per bin",
#'   title_size  = 14,
#'   colors      = list(treatment = "steelblue"),
#'   print.plots = FALSE,
#'   verbose     = FALSE
#' )
#' @method plot wisp
#' @export
plot.wisp <- function(
    x,
    type                    = "ratecount",
    print.plots             = TRUE,
    verbose                 = TRUE,
    species                 = "all",
    decompose               = FALSE,
    ...,
    plot_title              = NULL,
    x_label                 = NULL,
    y_label                 = NULL,
    colors                  = NULL,
    title_size              = NULL,
    axis_size               = NULL,
    legend_size             = NULL,
    label_size              = NULL,
    count_size              = NULL,
    count_jitter            = NULL,
    log.scale               = NULL,
    CI_style                = NULL,
    dim.boundaries          = NULL,
    y.lim                   = NULL,
    splitting_factor        = NULL,
    splitting_factor_colors = NULL,
    count.alpha.none        = NULL,
    count.alpha.ran         = NULL,
    pred.alpha.none         = NULL,
    pred.alpha.ran          = NULL
  ) {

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

    # species is only accepted by a subset of the plot types; warn (rather than error) if the caller asked for a
    # non-default species on a type that has no species argument.
    species.aware.types <- c("ratecount", "timeseries", "parameters", "species.summary")
    if (!identical(species, "all") && !(type %in% species.aware.types)) {
      warning(
        "species was set to a non-default value, but type = \"", type, "\" has no species argument of its own; ",
        "species is being ignored for this plot."
      )
    }

    if (type == "ratecount" && decompose && length(species.resolved) != 1) {
      stop(
        "plot(model, type = \"ratecount\", decompose = TRUE) requires species to resolve to exactly one ",
        "species level (got ", length(species.resolved), "). Pass a single species name, not \"all\" and ",
        "not a multi-element vector."
      )
    }

    # Appearance settings given in this call (the rest come from the model's own plot.settings)
    given <- list()
    for (nm in setdiff(names(.wisp_plot_defaults()), "print.plots")) {
      if (!eval(call("missing", as.name(nm)))) given[nm] <- list(get(nm))
    }

    # Arguments specific to the plot type
    extra <- list(...)
    if (length(extra) > 0 && (is.null(names(extra)) || any(names(extra) == ""))) {
      stop("Arguments passed to plot() after the first two must be named")
    }
    if ("dim.bounds" %in% names(extra)) {
      if ("dim.boundaries" %in% names(given)) {
        stop("Give only one of dim.boundaries and dim.bounds (its name before version 2.7.1)")
      }
      given["dim.boundaries"] <- extra["dim.bounds"]
      extra[["dim.bounds"]]   <- NULL
    }
    allowed <- .wisp_type_args[[type]]
    if (type == "ratecount" && decompose) allowed <- character()
    unknown <- setdiff(names(extra), allowed)
    if (length(unknown) > 0) {
      stop(
        "unused argument(s) for plot(model, type = \"", type, "\"", if (decompose) ", decompose = TRUE", "): ",
        paste(unknown, collapse = ", ")
      )
    }

    # Warn about settings this plot type does not use
    unused <- names(given)[vapply(
      names(given),
      function(nm) !is.null(.wisp_setting_types[[nm]]) && !(type %in% .wisp_setting_types[[nm]]),
      logical(1)
    )]
    if (decompose) {
      unused <- c(unused, intersect(
        names(given), c("CI_style", "count.alpha.none", "count.alpha.ran", "pred.alpha.none", "pred.alpha.ran")
      ))
    }
    if (length(unused) > 0) {
      warning(
        "These settings have no effect for type = \"", type, "\"", if (decompose) " with decompose = TRUE", ": ",
        paste(unused, collapse = ", ")
      )
    }

    .wisp_plot(
      x           = x,
      type        = type,
      opts        = .wisp_plot_opts(x, given),
      print.plots = print.plots,
      verbose     = verbose,
      species     = species.resolved,
      decompose   = decompose,
      extra       = extra,
      explicit    = names(given)
    )

  }

# Rate-count plots #####################################################################################################

#' Everything the rate-count builders need that is the same for every plot of a model: the data, and a small list of
#' settings and colors.
#' @noRd
.rc_prep <- function(x, opts) {

  # Set y-axis scale
  pred.type    <- "pred"
  count.type   <- "count"
  if (opts$log.scale) {
    pred.type  <- "pred.log"
    count.type <- "count.log"
  }

  # Grab data and run checks
  df           <- x$count.data.summed
  df$treatment <- as.factor(df$treatment)
  df$treatment <- relevel(df$treatment, ref = "ref")
  y_lab <- "Rate"
  if (pred.type == "pred.log") {
    y_lab      <- "Rate (log scale)"
  }
  if (sum(colnames(df) == pred.type)  == 0) stop("pred.type not found in count.data.summed")
  if (sum(colnames(df) == count.type) == 0) stop("count.type not found in count.data.summed")

  # Convert CI, if needed
  has_ci <- all(c("pred.low", "pred.high") %in% colnames(df))
  if (has_ci && pred.type != "pred.log") {
    df[,"pred.low"]  <- exp(df[,"pred.low"]) - 1
    df[,"pred.high"] <- exp(df[,"pred.high"]) - 1
  }

  # Make color palette for species
  n_colors       <- length(x$grouping.variables$species.lvls)
  colors_hues    <- seq(0, 360, length.out = n_colors + 1)[2:n_colors]
  species_colors <- .wisp_qualitative(n_colors, c(colors_hues[1], colors_hues[n_colors]))
  if (!is.null(.wisp_user_colors(opts, "species"))) {
    species_colors <- .wisp_colors(
      opts, "species", stats::setNames(species_colors, as.character(x$grouping.variables$species.lvls))
    )
  }

  # Make color palette for treatments
  n_fe                 <- length(x$fix$names)
  treatment_levels     <- x$treatment$names
  treatment_components <- x$treatment$components
  n_trt                <- length(treatment_components)
  treatment_components[[1]] <- x$fix$ref.lvl
  if (n_trt > 1) {
    for (trt in c(2:n_trt)) {
      for (rfi in seq_along(x$fix$ref.lvl)) {
        trt_refs_mask <- x$fix$treat.lvl[[rfi]] %in% x$treatment$components[[trt]]
        if (!any(trt_refs_mask)) {
          treatment_components[[trt]] <- c(treatment_components[[trt]], x$fix$ref.lvl[rfi])
        }
      }
    }
  }
  fe_lengths <- unlist(lapply(x$fix$lvls, length))
  if (length(fe_lengths) > 0) {
    non_ts <- x$fix$names[fe_lengths <= min(fe_lengths) & x$fix$names != "timeseries"]
    if (length(non_ts) > 1) {
      non_ts <- non_ts[1]
    }
    if (length(non_ts) > 0) {
      fix_lvls_ordered <- x$fix$lvls[c(non_ts, x$fix$names[x$fix$names != non_ts])]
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
  if (n_fe > 2 || n_fe == 1) {
    # ... if > 2 fixed effects, use an unstructured color range
    n_hues      <- length(treatment_levels)
    colors_hues <- seq(0, 360, length.out = n_hues + 2)[2:(n_hues + 1)]
    treatment_colors            <- .wisp_qualitative(n_hues, c(colors_hues[1], colors_hues[n_hues]))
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
    fe1_colors <- .wisp_sequential(n_base, opts$splitting_factor_colors[1])
    fe2_colors <- .wisp_sequential(n_base, opts$splitting_factor_colors[2])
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
  treatment_colors <- .wisp_colors(opts, "treatment", treatment_colors)

  st <- list(
    pred.type        = pred.type,
    count.type       = count.type,
    y_lab            = y_lab,
    has_ci           = has_ci,
    has_none         = any(df[,"ran"] == "none"),
    all_rans         = unique(df[,"ran"]),
    species_colors   = species_colors,
    treatment_levels = treatment_levels,
    treatment_colors = treatment_colors,
    treatment_labels = sapply(treatment_components, function(x) paste(x, collapse = ", ")),
    boundary_color   = .wisp_colors(opts, "boundary", "darkgray"),
    CI_style         = opts$CI_style,
    dim.boundaries   = opts$dim.boundaries,
    y.lim            = opts$y.lim,
    count.alpha.none = opts$count.alpha.none,
    count.alpha.ran  = opts$count.alpha.ran,
    pred.alpha.none  = opts$pred.alpha.none,
    pred.alpha.ran   = opts$pred.alpha.ran,
    count_size       = opts$count_size,
    count_jitter     = opts$count_jitter,
    title_size       = opts$title_size,
    axis_size        = opts$axis_size,
    legend_size      = opts$legend_size,
    label_size       = opts$label_size
  )

  list(df = df, st = st)

}

#' Rate-count plot of the reference level of every species in one context, with its random levels.
#' @param d Data frame, the reference-treatment rows of one context.
#' @noRd
.rc_ref_plot <- function(d, st, title) {

  force(st); force(title)
  pred.type  <- st$pred.type
  count.type <- st$count.type
  none       <- d[d[,"ran"] == "none", ]

  p <- ggplot() +
    geom_jitter(
      data = none,
      aes(x = bin, y = .data[[count.type]], color = species),
      width = st$count_jitter, height = 0, alpha = st$count.alpha.none, size = st$count_size, na.rm = TRUE
    ) +
    geom_line(
      data = none,
      aes(x = bin, y = .data[[pred.type]], color = species),
      linewidth = 2, alpha = st$pred.alpha.none, na.rm = TRUE
    ) +
    labs(y = st$y_lab, x = "Bin", color = "species") +
    scale_colour_manual(values = st$species_colors) +
    theme_minimal() +
    .wisp_white() +
    ggtitle(title)

  # Add points and lines for each random level
  for (rl in st$all_rans[st$all_rans != "none"]) {
    this_ran <- d[d[,"ran"] == rl, ]
    p <- p +
      geom_jitter(
        data = this_ran,
        aes(x = bin, y = .data[[count.type]], color = species),
        width = st$count_jitter, height = 0, alpha = st$count.alpha.ran, size = st$count_size, na.rm = TRUE
      ) +
      geom_line(
        data = this_ran,
        aes(x = bin, y = .data[[pred.type]], color = species),
        linetype = "longdash", linewidth = 0.75, alpha = st$pred.alpha.ran, na.rm = TRUE
      )
  }

  if (length(st$dim.boundaries) > 0) p <- p + .wisp_boundary_layers(st, .wisp_boundary_label_size(st))
  p <- p + .wisp_theme(st)

  rm(list = intersect(c("d", "none", "this_ran"), ls()))
  p

}

#' Rate-count plot of every treatment: of one species in one context, or (\code{facet = TRUE}) of all of them, faceted.
#' @param d Data frame, the rows to plot.
#' @noRd
.rc_fix_plot <- function(d, st, facet = FALSE) {

  force(st)
  pred.type  <- st$pred.type
  count.type <- st$count.type
  show_ci    <- st$has_ci && st$CI_style

  # Rows without random effects
  none <- d
  if (st$has_none) none <- d[d[,"ran"] == "none", ]

  p <- ggplot() + labs(y = st$y_lab, x = "Bin") + theme_minimal() + .wisp_white()

  # Plot each treatment case / interaction, including baseline
  for (fe_name in st$treatment_levels) {

    none_fe <- none[none[,"treatment"] == fe_name, ]
    p <- p +
      geom_line(
        data = none_fe,
        aes(x = bin, y = .data[[pred.type]], color = treatment),
        linetype = "solid", linewidth = 1.5, alpha = st$pred.alpha.none, na.rm = TRUE
      )

    if (!st$CI_style) {

      # ... observed counts
      p <- p +
        geom_jitter(
          data = none_fe,
          aes(x = bin, y = .data[[count.type]], color = treatment),
          width = st$count_jitter, height = 0, alpha = st$count.alpha.none, size = st$count_size, na.rm = TRUE
        )

      # ... counts and predictions for each random level
      for (rl in st$rans.to.print) {
        if (!is.na(rl)) {
          ran_fe <- d[d[,"ran"] == rl & d[,"treatment"] == fe_name, ]
          p <- p +
            geom_jitter(
              data = ran_fe,
              aes(x = bin, y = .data[[count.type]], color = treatment),
              width = st$count_jitter, height = 0, alpha = st$count.alpha.ran, size = st$count_size, na.rm = TRUE
            ) +
            geom_line(
              data = ran_fe,
              aes(x = bin, y = .data[[pred.type]], color = treatment),
              linetype = "longdash", linewidth = 0.75, alpha = st$pred.alpha.ran, na.rm = TRUE
            )
        }
      }

    } else if (st$has_ci) {

      # ... 95% CI shading
      p <- p +
        geom_ribbon(
          data = none_fe,
          aes(x = bin, ymin = .data[["pred.low"]], ymax = .data[["pred.high"]], fill = treatment),
          alpha = 0.2, na.rm = TRUE
        )

    }

  }

  # Handle coloring
  if (length(st$treatment_levels) < 2) {
    p <- p + theme(legend.position = "none") + scale_color_manual(values = st$treatment_colors)
    if (show_ci) p <- p + scale_fill_manual(values = st$treatment_colors)
  } else {
    p <- p + scale_color_manual(name = "factors", labels = st$treatment_labels, values = st$treatment_colors)
    if (show_ci) {
      p <- p + scale_fill_manual(name = "factors", labels = st$treatment_labels, values = st$treatment_colors)
    }
  }

  # Handle y-lim
  if (length(st$y.lim) == 2) p <- p + ylim(st$y.lim)

  # Plot any ad hoc dimension boundaries (and their names)
  if (length(st$dim.boundaries) > 0) {
    p <- p + .wisp_boundary_layers(st, .wisp_boundary_label_size(st, if (facet) 0.75 else 1))
  }

  if (facet) p <- p + facet_wrap(~ species + context, scales = "free_y")
  p <- p + .wisp_theme(st)

  rm(list = intersect(c("d", "none", "none_fe", "ran_fe"), ls()))
  p

}

#' All rate-count plots of a model, from the output of \code{.rc_prep()}.
#' @noRd
.rc_plots <- function(df, st, species, rans.to.print, context.lvls, species.lvls) {

  if (length(rans.to.print) == 0) rans.to.print <- st$all_rans
  st$rans.to.print <- rans.to.print

  # The reference-level plot is only made when all species are plotted and there are rows free of random effects
  make_context_ref <- length(species) == 0 && st$has_none
  if (length(species) == 0) species <- species.lvls

  plot_list <- list()
  for (cxt in context.lvls) {

    # Make reference class and random-effects plot
    if (make_context_ref) {
      plot_list[[paste0("plot_", st$pred.type, "_context_", cxt)]] <- .rc_ref_plot(
        df[df[,"treatment"] == "ref" & df[,"context"] == cxt, ], st, paste0("Reference level, ", cxt)
      )
    }

    # Make fixed effects plot, for each species level
    for (sps in species) {
      if (length(context.lvls) > 1) {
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
      plot_list[[paste0("plot_", st$pred.type, "_context_", cxt, "_fixEff_", sps)]] <- .rc_fix_plot(
        df[df[,"species"] == sps & df[,"context"] == cxt, ], st
      ) + ggtitle(sps_title)
    }

  }
  if (length(species) != 1) {
    plot_list[["plot_all"]] <- .rc_fix_plot(df, st, facet = TRUE) +
      theme(strip.text = element_text(size = st$title_size / 1.5))
  }

  plot_list

}

#' @param x List, output of the wisp function.
#' @param opts List, plot settings (see \code{.wisp_plot_opts()}).
#' @param species Character vector, list of species levels to plot. If c(), all species levels are plotted.
#' @param rans.to.print Character vector, list of random levels to include on each species plot. If c(), all random levels are included.
#' @param verbose Logical, if TRUE, prints updates about the plotting process.
#' @return List of ggplot objects for rate-count plots.
#' @noRd
.wisp_plot_ratecount <- function(x, opts, species = c(), rans.to.print = c(), verbose = TRUE) {
  if (verbose) .snk_report_progress("Making rate-count plots")
  prep <- .rc_prep(x, opts)
  .rc_plots(
    prep$df, prep$st, species, rans.to.print,
    x$grouping.variables$context.lvls, x$grouping.variables$species.lvls
  )
}

#' @param x List, output of the wisp function.
#' @param opts List, plot settings (see \code{.wisp_plot_opts()}).
#' @param species Character string, the species level to plot. Must be provided, and only one at a time.
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @return List of ggplot objects containing the decomposed rate-count plots.
#' @noRd
.wisp_plot_ratecount_decomposed <- function(x, opts, species, verbose = TRUE) {

  # Check length of species
  if (length(species) != 1) stop("plot(model, type = \"ratecount\", decompose = TRUE) can only be given one species at a time.")
  if (verbose) .snk_report_progress("Making decomposed rate-count plots")
  context.lvls <- x$grouping.variables$context.lvls

  # Set y limits
  y.lim <- opts$y.lim
  if (is.null(y.lim)) {
    cols  <- if (opts$log.scale) c("count.log", "pred.log") else c("count", "pred")
    y.lim <- c(0, max(x$count.data.summed[x$count.data.summed$species == species, cols], na.rm = TRUE) * 1.05)
  }

  # Get random levels
  ran_lvls <- x$grouping.variables$ran.lvls
  ran_lvls <- ran_lvls[ran_lvls != "none"]

  # Change font sizes
  opts$title_size  <- opts$title_size  * 0.75
  opts$axis_size   <- opts$axis_size   * 0.9
  opts$legend_size <- opts$legend_size * 0.9

  # The pieces: transparency of the counts and of the predictions, for the random level "none" (extrapolated) and
  # for the other random levels (observed), and which random levels to draw
  piece <- function(alphas, rans) list(alphas = alphas, rans = rans)
  pieces <- c(
    list(
      "full rate-count plot"                = piece(c(0.25, 0.25, 1.0, 0.9), ran_lvls),
      "observed counts"                     = piece(c(0, 1, 0, 0), ran_lvls),
      "extrapolated counts"                 = piece(c(1, 0, 0, 0), "none"),
      "observed predictions"                = piece(c(0, 0, 0, 1), ran_lvls),
      "extrapolated predictions"            = piece(c(0, 0, 1, 0), "none"),
      "extrapolated counts and predictions" = piece(c(1, 0, 1, 0), "none")
    ),
    stats::setNames(
      lapply(ran_lvls, function(rl) piece(c(0, 1, 0, 1), rl)),
      if (length(ran_lvls) > 0) paste0("sample ", as.character(ran_lvls)) else character()
    )
  )

  prep             <- .rc_prep(x, opts)
  prep$st$CI_style <- FALSE
  prep$st$y.lim    <- y.lim

  # Named context by context, as the plots of each piece come out context by context
  plots.decomp <- stats::setNames(
    vector("list", length(pieces) * length(context.lvls)),
    unlist(lapply(context.lvls, function(cxt) paste0(names(pieces), "_", cxt)))
  )
  for (r_name in names(pieces)) {
    st                  <- prep$st
    st$count.alpha.none <- pieces[[r_name]]$alphas[1]
    st$count.alpha.ran  <- pieces[[r_name]]$alphas[2]
    st$pred.alpha.none  <- pieces[[r_name]]$alphas[3]
    st$pred.alpha.ran   <- pieces[[r_name]]$alphas[4]
    plots.all <- .rc_plots(
      prep$df, st, c(species), pieces[[r_name]]$rans, context.lvls, x$grouping.variables$species.lvls
    )
    for (c in seq_along(context.lvls)) {
      c_name     <- context.lvls[c]
      plot_title <- r_name
      if (length(context.lvls) > 1) plot_title <- paste0(r_name, ", ", c_name)
      plots.decomp[[paste0(r_name, "_", c_name)]] <- plots.all[[c]] +
        ggtitle(plot_title) +
        theme(legend.position = "bottom")
    }
  }

  plots.decomp

}

# Time-series plots ####################################################################################################

#' Colors of a time-series plot: one per block, or per block within each level of the splitting factor.
#' @noRd
.ts_palette <- function(blks, splitting_name, splitting_lvl, opts) {
  if (splitting_name != "none") {
    InterX <- expand.grid(blks, splitting_lvl, stringsAsFactors = FALSE)
    name   <- paste0("block by ", splitting_name)
    lvl    <- paste0(InterX[[1]], ", ", InterX[[2]])
    values <- c(
      .wisp_sequential(length(blks), opts$splitting_factor_colors[1]),
      .wisp_sequential(length(blks), opts$splitting_factor_colors[2])
    )
  } else {
    name        <- "spatial region"
    lvl         <- blks
    n_hues      <- length(lvl)
    colors_hues <- seq(0, 360, length.out = n_hues + 2)[2:(n_hues + 1)]
    values      <- .wisp_qualitative(n_hues, c(colors_hues[1], colors_hues[n_hues]))
  }
  names(values) <- lvl
  list(name = name, lvl = lvl, values = .wisp_colors(opts, "block", values))
}

#' Time-series plot of one species in one context, or (\code{facet = TRUE}) of all of them, faceted.
#' @param d Data frame, the rows to plot.
#' @noRd
.ts_plot <- function(d, pal, st, title = NULL, facet = FALSE) {

  force(pal); force(st); force(title)
  # Used by the color mapping below only if the data has no splitting_factor column
  splitting_factor <- st$splitting
  if (st$split) {
    p <- ggplot(d, aes(x = timeseries, y = rate, color = interaction(block, splitting_factor, sep = ", ")))
  } else {
    p <- ggplot(d, aes(x = timeseries, y = rate, color = block))
  }
  p <- p +
    geom_line(linewidth = 1.5) +
    geom_point(aes(y = count), position = position_jitter(width = 0.2))
  if (facet) {
    p <- p +
      facet_wrap(~ species + context, scales = "free_y") +
      theme_minimal() +
      .wisp_theme(st, strip.text = element_text(size = st$title_size / 1.5))
  } else {
    p <- p + theme_minimal() + .wisp_theme(st)
  }
  p <- p + labs(y = st$y_lab, x = "Time point", color = pal$name)
  if (!facet) p <- p + ggtitle(title)
  p <- p +
    scale_color_manual(labels = pal$lvl, values = pal$values) +
    scale_x_continuous(labels = st$ts, breaks = as.numeric(st$ts))

  rm(d)
  p

}

#' @param x List, output of the wisp function.
#' @param opts List, plot settings (see \code{.wisp_plot_opts()}).
#' @param species Character vector, list of species levels to plot. If c(), all species levels are plotted.
#' @param tertiary_effects Character vector, or NULL (default). Any fixed effects besides \code{timeseries} and the splitting factor are pruned down to a single level before rates are reconstructed (otherwise treatments belonging to different levels of those extra fixed effects would be mixed together). If NULL, each such fixed effect is pruned down to its reference level. Otherwise, for each additional fixed effect, if one of the levels named in \code{tertiary_effects} matches one of its levels, that level is used instead of the reference level.
#' @param verbose Logical, if TRUE, prints updates about the plotting process.
#' @return List of ggplot objects for timeseries plots.
#' @noRd
.wisp_plot_timeseries <- function(x, opts, species = c(), tertiary_effects = NULL, verbose = TRUE) {

  if (verbose) .snk_report_progress("Making time series plots")
  splitting_factor <- opts$splitting_factor

  # Set y-axis scale
  pred.type    <- "pred"
  count.type   <- "count"
  if (opts$log.scale) {
    pred.type  <- "pred.log"
    count.type <- "count.log"
  }

  # Run checks
  fix <- x[["fix"]]
  if (!("timeseries" %in% fix[["names"]])) {
    stop("No timeseries found in wisp results")
  }
  if (length(splitting_factor) == 1) {
    if (!(splitting_factor %in% c(fix[["names"]], "none"))) {
      stop("Splitting factor not found in wisp results")
    }
  }

  # Find splitting effect
  splitting_lvl  <- NULL
  splitting_name <- ""
  if (length(splitting_factor) != 1 && length(fix[["names"]]) > 1) {
    splitting_idx    <- min(which(fix[["names"]] != "timeseries"))
    splitting_name   <- fix[["names"]][[splitting_idx]]
    splitting_lvl    <- fix[["lvls"]][[splitting_idx]]
    splitting_factor <- fix[["treat.lvl"]][[splitting_idx]]
  } else if (length(splitting_factor) == 1) {
    if (splitting_factor != "none") {
      splitting_name   <- splitting_factor
      splitting_lvl    <- fix[["lvls"]][[splitting_factor]]
      splitting_factor <- fix[["treat.lvl"]][[splitting_factor]]
    }
  } else if (length(splitting_factor) != 1 || isTRUE(splitting_factor == "none")) {
    splitting_name   <- "none"
    splitting_lvl    <- c("all", "all")
    splitting_factor <- c("all")
  }

  # Get treatment components and make mask for those with splitting factor
  trt_comps  <- x[["treatment"]][["components"]]
  split_mask <- rep(TRUE, length(trt_comps))
  if (length(splitting_factor) == 1 && splitting_name != "none") {
    for (t in seq_along(trt_comps)) {
      if (!any(trt_comps[[t]] == splitting_factor)) {
        split_mask[t] <- FALSE
      }
    }
  }
  trt_names <- x[["treatment"]][["names"]]

  # Any fixed effects besides timeseries and the splitting factor are pruned
  # down to a single level each, so that treatments line up 1:1 with
  # timeseries levels within each side of the split (otherwise, treatments
  # spanning multiple levels of these extra fixed effects would get mixed
  # together when reconstructing rates below).
  other_names   <- setdiff(fix[["names"]], c("timeseries", splitting_name))
  tertiary_mask <- rep(TRUE, length(trt_comps))
  if (length(other_names) > 0) {
    matched_any <- FALSE
    for (nm in other_names) {
      nm_idx      <- which(fix[["names"]] == nm)
      nm_treatlvl <- fix[["treat.lvl"]][[nm]]
      nm_lvls     <- fix[["lvls"]][[nm]]
      nm_reflvl   <- fix[["ref.lvl"]][nm_idx]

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

  # Get timeseries levels
  ts <- fix[["lvls"]][["timeseries"]]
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
  wm    <- x$weight.matrix # row i gives weights needed to compute treatment i
  n_trt <- nrow(wm)

  # Get tpoint and rate effects indices
  beta_tpoint_idx <- x[["param.idx0"]][["beta"]][[3]]
  beta_rate_idx   <- x[["param.idx0"]][["beta"]][[1]]

  df_count     <- x$count.data.summed
  df_count_ran <- unique(df_count$ran)
  max_bin      <- max(df_count$bin, na.rm = TRUE)
  context.lvls <- x$grouping.variables$context.lvls
  species.lvls <- x$grouping.variables$species.lvls

  # The two sides of the split: the treatments on each side (rows of the weight matrix), the rows of the count
  # data belonging to them, and the level of the splitting factor they stand for
  groups <- list(
    list(
      trt   = !split_mask & tertiary_mask,
      count = df_count$treatment %in% trt_names[!split_mask & tertiary_mask],
      lvl   = splitting_lvl[1]
    ),
    list(
      trt   = split_mask & tertiary_mask,
      count = df_count$treatment %in% trt_names[split_mask & tertiary_mask],
      lvl   = splitting_lvl[2]
    )
  )

  # Reconstruct the rate of each treatment in each block, and the mean count observed over that block's bins
  rows <- list()
  for (cxt in seq_along(context.lvls)) {
    context_mask <- df_count$context == context.lvls[cxt]
    for (sps in seq_along(species.lvls)) {

      # Make effect matrices for this species: columns as blocks, rows as treatments
      rate_em   <- matrix(x$fitted.parameters[beta_rate_idx[[cxt]][[sps]] + 1],   nrow = n_trt)
      tpoint_em <- matrix(x$fitted.parameters[beta_tpoint_idx[[cxt]][[sps]] + 1], nrow = n_trt)

      # Row i of wm (= trt level) dot column j of em (= block level) gives rate (or tpoint) for trt i in block j
      rates   <- wm %*% rate_em
      tpoints <- wm %*% tpoint_em
      multi_block <- ncol(tpoints) != 0
      n_b         <- ncol(rates)

      species_context_mask <- context_mask & df_count$species == species.lvls[sps]

      for (tsi in seq_along(ts)) {
        ts_trt_mask <- df_count$treatment %in% ts_treatments[[tsi]]
        for (b in c(1:n_b)) {
          for (g in groups) {
            if (!any(g$trt)) next
            g_rates   <- rates[g$trt, ]
            g_tpoints <- tpoints[g$trt, ]
            if (n_b > 1) {
              this_rate <- g_rates[tsi, b]
            } else {
              this_rate <- g_rates[tsi]
            }
            if (multi_block) {
              # A block runs from the transition point before it to the one after it
              if (b == 1) {
                if (length(dim(g_tpoints)) > 0) {tp <- g_tpoints[tsi, b]}
                else {tp <- g_tpoints[tsi]}
                these_bins <- seq(1, floor(tp))
              } else if (b == n_b) {
                if (n_b == 2) {these_bins <- seq(ceiling(g_tpoints[tsi]), max_bin)}
                else {these_bins <- seq(ceiling(g_tpoints[tsi, b-1]), max_bin)}
              } else {
                these_bins <- seq(ceiling(g_tpoints[tsi, b-1]), floor(g_tpoints[tsi, b]))
              }
            } else {
              these_bins <- df_count$bin
            }
            bin_mask <- df_count$bin %in% these_bins & species_context_mask & g$count & ts_trt_mask
            for (rl in df_count_ran) {
              bin_mask_ran <- bin_mask & df_count$ran == rl
              if (any(bin_mask_ran)) {
                rows[[length(rows) + 1]] <- data.frame(
                  timeseries       = ts[tsi],
                  rate             = unname(this_rate),
                  count            = mean(df_count[bin_mask_ran, count.type], na.rm = TRUE),
                  block            = b,
                  ran              = rl,
                  splitting_factor = g$lvl,
                  context          = context.lvls[cxt],
                  species          = species.lvls[sps]
                )
              }
            }
          }
        }
      }

    }
  }

  df <- if (length(rows) > 0) do.call(rbind, rows) else data.frame()
  df <- na.omit(df)

  if (pred.type == "pred") df$rate <- exp(df$rate) - 1
  df$timeseries <- as.numeric(df$timeseries)
  rownames(df)  <- NULL
  df$block      <- paste0("Block ", df$block)
  df$block      <- factor(df$block, levels = rev(sort(unique(df$block))))

  st <- list(
    split       = splitting_name != "none",
    splitting   = splitting_factor,
    ts          = ts,
    y_lab       = if (pred.type == "pred.log") "Rate (log scale)" else "Rate",
    title_size  = opts$title_size,
    axis_size   = opts$axis_size,
    legend_size = opts$legend_size
  )

  # Check species
  use_all_species <- length(species) == 0

  out <- list()
  pal <- NULL
  for (cxt in unique(df$context)) {
    dfc <- df[df$context == cxt,]
    if (use_all_species) species <- unique(dfc$species)
    for (sps in species) {
      if (length(unique(df$context)) > 1) {
        sps_title <- paste0("Predicted rates for ", sps, " within ", cxt)
      } else {
        sps_title <- paste0("Predicted rates for ", sps)
      }
      d   <- dfc[dfc$species == sps,]
      pal <- .ts_palette(sort(unique(d[, "block"])), splitting_name, splitting_lvl, opts)
      out[[paste0("plot_", pred.type, "_context_", cxt, "_timeseries_", sps)]] <- .ts_plot(d, pal, st, sps_title)
    }
  }

  # Make faceted plot of all (colored as the last plot above was)
  if (length(species) != 1) {
    out[["plot_all"]] <- .ts_plot(df, pal, st, facet = TRUE)
  }

  out

}

# Parameter plots ######################################################################################################

#' One parameter plot: violins (or bars) of parameter values, faceted by species and kind of parameter.
#' @param d Data frame, one row per plotted value.
#' @param kind "baseline", "ranEff" or "treatment".
#' @noRd
.param_plot <- function(d, title, st, kind) {

  force(title); force(st); force(kind)
  star_gap_factor <- 0.25
  expand_factor   <- 0.1
  sig_marks_size  <- 8

  p <- ggplot(d, aes(x = parameter, y = value, fill = type))
  if (st$violin) {
    p <- p +
      (if (kind == "baseline") geom_violin(aes(y = value), scale = "area", na.rm = TRUE)
       else geom_violin(scale = "area", na.rm = TRUE)) +
      geom_point(aes(y = means), shape = 95, size = 8, na.rm = TRUE)
  } else {
    p <- p +
      (if (kind == "baseline") geom_bar(aes(y = value), stat = "identity", na.rm = TRUE)
       else geom_bar(stat = "identity", na.rm = TRUE))
  }

  p <- p +
    facet_wrap(~ interaction(species, type), scales = "free") +
    theme_minimal() +
    labs(title = title) +
    .wisp_theme(st, axis.text.x = element_text(angle = 90, hjust = 1), legend.position = "none")
  fill <- st$fill[[kind]]
  if (!is.null(fill)) p <- p + scale_fill_manual(values = fill)

  if (st$print_stats) {
    p <- p + geom_errorbar(aes(ymin = value_low, ymax = value_high), width = 0.2, na.rm = TRUE)
    if (kind == "baseline") {
      p <- p +
        geom_text(
          aes(x     = parameter,
              y     = value_high + star_gap_factor * (exp(-(value_high - value_low)) + (value_high - value_low)),
              label = sig_marks,
              size  = sig_marks_size),
          size.unit = "mm",
          na.rm = TRUE
        )
    } else {
      p <- p +
        geom_text(
          aes(x     = parameter,
              y     = value_high + star_gap_factor * (value_high - value_low),
              label = sig_marks,
              size  = sig_marks_size),
          size.unit = "mm",
          na.rm = TRUE
        ) +
        scale_y_continuous(expand = expansion(mult = c(0, expand_factor)))
    }
  }

  rm(d)
  p

}

#' @param x List, output of the wisp function.
#' @param opts List, plot settings (see \code{.wisp_plot_opts()}).
#' @param species Character string, the species level to be plotted. If c(), all species levels are plotted.
#' @param violin Logical, if TRUE, plots violin plots for each parameter; if FALSE, uses bar plots.
#' @param species.classes List, a list of character vectors specifying which species levels to include together in plots. If NULL, all species levels are plotted separately.
#' @param mc_type Character string, type of model component to plot ("rate", "tpoint", "tslope"). If NULL, all model components are plotted.
#' @param verbose Logical, if TRUE, prints updates about the plotting process.
#' @return List of ggplot objects for parameter plots.
#' @noRd
.wisp_plot_parameters <- function(
    x,
    opts,
    species         = c(),
    violin          = TRUE,
    species.classes = NULL,
    mc_type         = NULL,
    verbose         = TRUE
  ) {

    # Checks
    print_stats   <- TRUE
    sample.params <- x[[paste0("sample.params.", x$sample.params.type)]]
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
    fitted_params <- x$fitted.parameters

    # Grab masks
    param_names <- x$param.names
    point_mask  <- grepl("tpoint",        param_names)
    rate_mask   <- grepl("Rt",            param_names)
    slope_mask  <- grepl("tslope",        param_names)
    pointR_mask <- grepl("wfactor_point", param_names)  # for random effect on point
    rateR_mask  <- grepl("wfactor_rate",  param_names)  # for random effect on rate
    slopeR_mask <- grepl("wfactor_slope", param_names)  # for random effect on slope

    # Format parameter names for nice printing
    param_names_saved <- param_names
    for (cxt_lvl in as.character(x$grouping.variables$context.lvls)) {
      param_names <- gsub(paste0("baseline_", cxt_lvl, "_"), "", param_names)
      param_names <- gsub(paste0("_", cxt_lvl), "", param_names)
    }
    for (sps_lvl in as.character(x$grouping.variables$species.lvls)) {
      param_names <- gsub(paste0("_", sps_lvl, "_"), "_", param_names)
    }
    param_names         <- gsub(paste0("wfactor_point_"), "level_", param_names)
    param_names         <- gsub(paste0("wfactor_rate_"), "level_",  param_names)
    param_names         <- gsub(paste0("wfactor_slope_"), "level_", param_names)
    param_names         <- gsub(paste0("_X"), "",         param_names)
    param_names         <- gsub(paste0("beta_"), "",      param_names)
    param_names         <- gsub(paste0("Tns/Blk"), "T/B", param_names)
    treatment_names_rev <- as.character(x$treatment$names)
    treatment_names_rev <- treatment_names_rev[length(treatment_names_rev):1]
    for (treatment_name in treatment_names_rev) {
      param_names <- gsub(paste0(gsub("\\*", "\\\\*", treatment_name), "_"), "", param_names)
    }

    # Rename fitted_params vector with nice names
    names(fitted_params) <- param_names
    if (print_stats) {
      sample_ci <- rbind(x$stats$parameters$CI.low, x$stats$parameters$CI.high)
      sig_marks <- x$stats$parameters$significance
    }

    # Check species.classes
    if (length(species.classes) != 0) {
      if (!inherits(species.classes, "list")) stop("species.classes must be a list")
      for (cc in 1:length(species.classes)) {
        if (length(species.classes[[cc]]) == 0) stop("species.classes must have at least one element")
        if (!inherits(species.classes[[cc]], "character")) stop("species.classes must be a list of character vectors")
        if (!all(species.classes[[cc]] %in% as.character(x$grouping.variables$species.lvls))) {
          stop("species.classes must be a list of character vectors containing only levels of the species grouping variable")
        }
      }
    }
    if (length(species.classes) == 0 || length(species) != 0) {
      # If classes not provided, plot all species together
      # If a single species is provided for plotting, disregard any classes provided
      species.classes <- list(all = as.character(x$grouping.variables$species.lvls))
    }
    species_class_names <- names(species.classes)

    # Fill colors, by kind of parameter. Only the random-effect plots set them unless the user gives colors
    fill <- list(ranEff = c("point" = "#c356ea", "rate" = "#ffc100", "slope" = "#00a99d"))
    user_fill <- .wisp_user_colors(opts, "parameter")
    if (!is.null(user_fill)) {
      # rate, point (transition points) and slope; tpoint and tslope are accepted as names for the last two
      if (!is.null(names(user_fill))) names(user_fill) <- sub("^t(point|slope)$", "\\1", names(user_fill))
      opts$colors    <- list(parameter = user_fill)
      hues           <- .wisp_hue(3)
      fixed_fill     <- .wisp_colors(opts, "parameter", c(rate = hues[1], point = hues[2], slope = hues[3]))
      fill$ranEff    <- .wisp_colors(opts, "parameter", c(rate = "#ffc100", point = "#c356ea", slope = "#00a99d"))
      fill$baseline  <- stats::setNames(fixed_fill, c("rate", "tpoint", "tslope"))
      fill$treatment <- fill$baseline
    }
    st <- list(
      violin      = violin,
      print_stats = print_stats,
      fill        = fill,
      title_size  = opts$title_size,
      axis_size   = opts$axis_size,
      legend_size = opts$legend_size
    )

    # The rows for one kind of parameter of one species: the fitted values, or (for violins) a sample of the
    # resampled values, with confidence intervals and significance marks if available
    block <- function(mask, type, sps_lvl) {
      if (violin) {
        value  <- c(as.matrix(sample.params[sample(1:nrow(sample.params), downsample_size, replace = FALSE), mask]))
        params <- rep(param_names[mask],   each = downsample_size)
        means  <- rep(fitted_params[mask], each = downsample_size)
      } else {
        value  <- fitted_params[mask]
        params <- param_names[mask]
        means  <- fitted_params[mask]
      }
      d <- data.frame(
        means     = means,
        value     = value,
        parameter = params,
        type      = rep(type,    length(value)),
        species   = rep(sps_lvl, length(value))
      )
      if (print_stats) {
        if (violin) {
          d$value_low  <- rep(sample_ci[1, mask], each = downsample_size)
          d$value_high <- rep(sample_ci[2, mask], each = downsample_size)
          d$sig_marks  <- rep(sig_marks[mask],    each = downsample_size)
        } else {
          d$value_low  <- sample_ci[1, mask]
          d$value_high <- sample_ci[2, mask]
          d$sig_marks  <- sig_marks[mask]
        }
      }
      d
    }
    as_factors <- function(d) {
      d$species   <- as.factor(d$species)
      d$parameter <- as.factor(d$parameter)
      d$type      <- as.factor(d$type)
      d
    }

    parameter_comparison_plots <- list()

    for (cxt_lvl in as.character(x$grouping.variables$context.lvls)) {

      for (cc in seq_along(species.classes)) {

        class_species <- species.classes[[cc]]
        name_suffix  <- if (length(species) != 0) species else species_class_names[cc]
        title_suffix <- if (length(species) != 0) paste0(cxt_lvl, ", ", species) else cxt_lvl

        # Make baseline and ranEff data frames ####

        baseline_df <- data.frame()
        ranEff_df   <- data.frame()
        for (sps_lvl in class_species) {

          # If only plotting one species level, skip the rest
          if (length(species) != 0 && sps_lvl != species) next

          baseline_mask <- grepl(cxt_lvl, param_names_saved) & grepl(sps_lvl, param_names_saved) & grepl("baseline", param_names_saved)
          baseline_df   <- rbind(baseline_df, block(baseline_mask & point_mask, "tpoint", sps_lvl))
          baseline_df   <- rbind(baseline_df, block(baseline_mask & rate_mask,  "rate",   sps_lvl))
          baseline_df   <- rbind(baseline_df, block(baseline_mask & slope_mask, "tslope", sps_lvl))

          ranEff_mask  <- grepl(sps_lvl, param_names_saved) & grepl("wfactor", param_names_saved)
          ranEff_point <- block(ranEff_mask & pointR_mask, "point", sps_lvl)
          # If zero, this was a degree-zero species, and we don't want to plot it
          if (sum(ranEff_point$value, na.rm = TRUE) != 0) ranEff_df <- rbind(ranEff_df, ranEff_point)
          ranEff_df    <- rbind(ranEff_df, block(ranEff_mask & rateR_mask,  "rate",  sps_lvl))
          ranEff_df    <- rbind(ranEff_df, block(ranEff_mask & slopeR_mask, "slope", sps_lvl))

        }
        baseline_df <- as_factors(baseline_df)
        ranEff_df   <- as_factors(ranEff_df)

        # Make baseline and ranEff plots ####

        if (!is.null(mc_type)) {
          baseline_df <- baseline_df[baseline_df$type == mc_type, ]
        }
        parameter_comparison_plots[[paste0("plot_baseline_", cxt_lvl, "_", name_suffix)]] <- .param_plot(
          baseline_df, paste0("Baseline parameters, fitted (", title_suffix, ")"), st, "baseline"
        )

        if (!is.null(mc_type)) {
          ranEff_df <- ranEff_df[ranEff_df$type == mc_type, ]
        }
        parameter_comparison_plots[[paste0("plot_ranEff_", cxt_lvl, "_", name_suffix)]] <- .param_plot(
          ranEff_df, paste0("RanEff parameters, fitted (", title_suffix, ")"), st, "ranEff"
        )

        # Make treatment data frames and plots ####

        for (treatment in as.character(x$treatment$names)) {
          if (treatment == "ref") next # ... covered in baseline plots above

          treatment_df <- data.frame()
          for (sps_lvl in class_species) {
            if (length(species) != 0 && sps_lvl != species) next
            treatment_mask <- grepl(cxt_lvl, param_names_saved) &
              grepl(sps_lvl, param_names_saved)                 &
              grepl("beta", param_names_saved)                  &
              !grepl("beta_shape", param_names_saved)           &
              grepl(gsub("\\*", "\\\\*", paste0("_",treatment,"_")), param_names_saved)
            treatment_df <- rbind(treatment_df, block(treatment_mask & rate_mask,  "rate",   sps_lvl))
            treatment_df <- rbind(treatment_df, block(treatment_mask & slope_mask, "tslope", sps_lvl))
            treatment_df <- rbind(treatment_df, block(treatment_mask & point_mask, "tpoint", sps_lvl))
          }
          if (!is.null(mc_type)) {
            treatment_df <- treatment_df[treatment_df$type == mc_type, ]
          }

          parameter_comparison_plots[[paste0("plot_treatment_", treatment, "_", cxt_lvl, "_", name_suffix)]] <- .param_plot(
            as_factors(treatment_df), paste0("Treatment parameters (", title_suffix, ", ", treatment, ")"), st, "treatment"
          )
        }

      }

    }

    parameter_comparison_plots

  }

# Effect-distribution plots ############################################################################################

#' Histogram of one group of resampled parameter values.
#' @noRd
.hist_plot <- function(vals, title, x_lab, st, limits = FALSE) {
  force(title); force(x_lab); force(st)
  p <- ggplot() +
    geom_histogram(
      data = data.frame(vals = vals), aes(x = vals, y = after_stat(ndensity)),
      bins = 75, fill = st$fill, alpha = 0.5, na.rm = TRUE
    )
  if (limits) p <- p + xlim(min(vals), max(vals))
  p <- p + labs(title = title, x = x_lab, y = "Count") + theme_minimal() + .wisp_theme(st)
  rm(vals)
  p
}

#' @param x List, output of the wisp function.
#' @param opts List, plot settings (see \code{.wisp_plot_opts()}).
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @return List of ggplot objects containing histograms of fitted parameters.
#' @noRd
.wisp_plot_effect_dist <- function(x, opts, verbose = TRUE) {

  if (verbose) .snk_report_progress("Making effect parameter distribution plots")

  fitted_params <- x[[paste0("sample.params.", x$sample.params.type)]]
  param.names   <- x$param.names
  is_beta       <- grepl("beta", param.names)
  st <- list(
    fill        = .wisp_colors(opts, "histogram", "skyblue"),
    title_size  = opts$title_size,
    axis_size   = opts$axis_size,
    legend_size = opts$legend_size
  )
  vals <- function(mask) c(fitted_params[, mask])

  # Warping factor distributions
  plots <- list(
    plot_wfactor_point_effects_dist = .hist_plot(
      vals(grepl("wfactor_point", param.names)),
      "Distribution of random point effects (warping factors)", "Warping factor, point", st
    ),
    plot_wfactor_rate_effects_dist = .hist_plot(
      vals(grepl("wfactor_rate", param.names)),
      "Distribution of random rate effects (warping factors)", "Warping factor, rate", st
    ),
    plot_wfactor_slope_effects_dist = .hist_plot(
      vals(grepl("wfactor_slope", param.names)),
      "Distribution of random slope effects (warping factors)", "Warping factor, slope", st
    ),
    # Rate effects distribution
    plot_rate_effects_effects_dist = .hist_plot(
      vals(grepl("Rt", param.names) & is_beta), "Distribution of fixed rate effects", "Rate effect", st, limits = TRUE
    )
  )

  # Slope and point effects distributions
  tslope_effs_mask <- grepl("tslope", param.names) & is_beta
  if (any(tslope_effs_mask)) {
    plots[["plot_slope_effects_effects_dist"]] <- .hist_plot(
      vals(tslope_effs_mask), "Distribution of fixed slope effects", "t-slope effect", st, limits = TRUE
    )
  }
  tpoint_effs_mask <- grepl("tpoint", param.names) & is_beta
  if (any(tpoint_effs_mask)) {
    plots[["plot_tpoint_effects_effects_dist"]] <- .hist_plot(
      vals(tpoint_effs_mask), "Distribution of fixed t-point effects", "t-point effect", st
    )
  }

  plots

}

# Species summary ######################################################################################################

#' @param x List, output of the wisp function.
#' @param opts List, plot settings (see \code{.wisp_plot_opts()}).
#' @param contexts Character vector, optional, specifies which context levels to summarize. Defaults to all.
#' @param species Character vector, optional, specifies which species levels to summarize. Defaults to all.
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @return Nothing, plots are printed to the current graphics device.
#' @note \code{wisp()} does not store built plot objects on its return value, so this function always rebuilds the rate-count, residual, and parameter plots it needs fresh from \code{x}.
#' @noRd
.wisp_plot_species_summary <- function(x, opts, contexts = c(), species = c(), verbose = TRUE) {

  # Build the rate-count and residual plots fresh; these don't depend on which species
  # level is being summarized, so build them once up front and reuse across the loop below.
  p1 <- .wisp_plot_ratecount(x, opts, verbose = FALSE)
  for (s in c("title_size", "axis_size", "legend_size")) x$plot.settings[[s]] <- opts[[s]]
  p3 <- analyze_residuals(
    wisp.results = x,
    verbose      = FALSE
  )$plots

  # Check for needed plots
  if (length(p1) == 0 || length(p3) == 0) {
    stop("Unable to build rate or residual plots from wisp.results")
  }

  # Specify context and species levels to summarize
  cxt_lvls <- as.character(x$grouping.variables$context.lvls)
  if (length(contexts) != 0) cxt_lvls <- cxt_lvls[cxt_lvls %in% contexts]
  sps_lvls <- as.character(x$grouping.variables$species.lvls)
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
      p2 <- .wisp_plot_parameters(x, opts, species = sps_lvl, verbose = FALSE)

      # Find plots for this context and species
      for_this <- function(p) grepl(cxt_lvl, names(p)) & grepl(sps_lvl, names(p))

      # Subset: rates, treatment and other parameters, residual hist and qq plots
      p_rates       <- p1[for_this(p1)]
      p_treatment   <- p2[for_this(p2) & grepl("treatment", names(p2))]
      p_otherparams <- p2[for_this(p2) & !grepl("treatment", names(p2))]
      p_residuals   <- p3[for_this(p3) & grepl("hist|qq", names(p3))]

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

# MCMC plots ###########################################################################################################

#' Line plot of the walks of a set of parameters over MCMC steps.
#' @noRd
.walk_plot <- function(walks, title, colors, st) {
  force(title); force(colors); force(st)
  p <- ggplot(data = walks, aes(x = step, y = value, group = param, color = param)) +
    geom_line() +
    ggtitle(title) +
    scale_color_manual(values = colors) +
    theme_minimal() +
    .wisp_theme(st, legend.position = "none")
  rm(walks)
  p
}

#' Line plot of the (normalized) negative log likelihood over MCMC steps.
#' @noRd
.nll_plot <- function(d, y_range, st) {
  force(y_range); force(st)
  p <- ggplot(d, aes(x = iteration, y = value, color = type)) +
    geom_line() +
    scale_color_manual(values = st$nll_colors) +
    coord_cartesian(ylim = y_range) +
    theme_minimal() +
    labs(
      x     = "MCMC step number",
      y     = "Normalized Value",
      title = "Negative log likelihood over MCMC random walk",
      color = "Type"
    ) +
    .wisp_theme(st)
  rm(d)
  p
}

#' @param x List, output of the wisp function.
#' @param opts List, plot settings (see \code{.wisp_plot_opts()}).
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @param low_samples Integer, number of low-value parameters to plot. Defaults to 10.
#' @return List of ggplot objects containing plots of walks for low-value parameters, high-value parameters, and normalized negative log likelihood.
#' @noRd
.wisp_plot_MCMC_walks <- function(x, opts, verbose = TRUE, low_samples = 10) {

  # Grab sampled parameters
  sampled_params <- x$sample.params.MCMC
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
  walk_colors <- .wisp_user_colors(opts, "walks")
  if (is.null(walk_colors)) walk_colors <- RColorBrewer::brewer.pal(9, "Set1")  # Set1 has max 9 colors
  getPalette <- colorRampPalette(unname(walk_colors))
  st <- list(
    nll_colors  = .wisp_colors(opts, "nll", c("neg.loglik" = "blue", "penalized" = "red")),
    title_size  = opts$title_size,
    axis_size   = opts$axis_size,
    legend_size = opts$legend_size
  )

  # Long-format data frame of the walks of the columns of a matrix
  long_walks <- function(m) {
    data.frame(
      value = c(m),
      param = as.factor(rep(1:ncol(m), each = nrow(m))),
      step  = rep(these_rows, ncol(m))
    )
  }

  plot.walks.parameters_high <- NULL
  if (any(high_val)) {
    sampled_params_high <- sampled_params[these_rows, high_val, drop = FALSE]
    plot.walks.parameters_high <- .walk_plot(
      long_walks(sampled_params_high), "Parameter Walks from MCMC Estimation, High-Values",
      getPalette(ncol(sampled_params_high)), st
    )
  }

  plot.walks.parameters_low <- NULL
  if (any(!high_val)) {
    sampled_params_low <- sampled_params[these_rows, !high_val, drop = FALSE]
    if (length(low_samples) > 1) these_cols <- low_samples
    else these_cols <- sample(1:ncol(sampled_params_low), min(low_samples, ncol(sampled_params_low)), replace = FALSE)
    sampled_params_low <- sampled_params_low[, these_cols, drop = FALSE]
    sampled_params_low <- sampled_params_low[, order(colMeans(abs(sampled_params_low)), decreasing = TRUE), drop = FALSE]
    plot.walks.parameters_low <- .walk_plot(
      long_walks(sampled_params_low), "Parameter Walks from MCMC Estimation, Low-Values",
      getPalette(ncol(sampled_params_low)), st
    )
  }

  # Grab trace of negloglik and normalize relative to L-BFGS value
  nll  <- unlist(x[["diagnostics.MCMC"]][["neg.loglik"]])
  pnll <- unlist(x[["diagnostics.MCMC"]][["pen.neg.value"]])
  nll  <- nll  / nll[length(nll)]
  pnll <- pnll / pnll[length(pnll)]
  nll  <- nll[-c(length(nll))]    # Remove last value, which is the L-BFGS value
  pnll <- pnll[-c(length(pnll))]  # Remove last value, which is the L-BFGS value

  plot.walks.nll <- .nll_plot(
    data.frame(
      iteration = c(seq_along(nll), seq_along(pnll)),
      value     = c(nll, pnll),
      type      = c(rep("neg.loglik", length(nll)), rep("penalized", length(pnll)))
    ),
    c(min(c(nll, pnll)), max(c(nll, pnll))),
    st
  )

  list(
    plot.walks.parameters_low  = plot.walks.parameters_low,
    plot.walks.parameters_high = plot.walks.parameters_high,
    plot.walks.nll             = plot.walks.nll
  )

}

#' One of the three MCMC-bootstrap comparison plots.
#' @param kind "shapiro", "density" or "autocor".
#' @noRd
.bs_comparison_plot <- function(d, kind, st) {
  force(kind); force(st)
  p <- switch(
    kind,
    shapiro = ggplot(d, aes(x = sw_stat, color = method)) +
      geom_density(linewidth = 1.2) +
      theme_minimal() +
      labs(
        title = "Shapiro-Wilk Normality Test on Resampled Parameters",
        x     = "Shapiro-Wilk Normality Test p-value",
        y     = "Density"
      ),
    density = ggplot(d, aes(x = x, y = y, color = method, method = interaction(method, param))) +
      geom_line(linewidth = 1) +
      theme_minimal() +
      labs(
        title = "Resampled Parameter Distribution Comparison",
        x     = "Parameter Value Centered with Peak Density at Zero",
        y     = "Log Density + 1"
      ),
    autocor = ggplot(d, aes(x = auto_cor, y = density, color = method)) +
      geom_line(linewidth = 1.2) +
      theme_minimal() +
      labs(
        title = "Next-step Autocorrelation Between Parameter Resamples",
        x     = "Autocorrelation",
        y     = "Log Density + 1"
      )
  )
  p <- p + .wisp_theme(st)
  if (!is.null(st$method_colors)) p <- p + scale_color_manual(values = st$method_colors)
  rm(d)
  p
}

#' @param x List, output of the wisp function.
#' @param opts List, plot settings (see \code{.wisp_plot_opts()}).
#' @param verbose Logical, if TRUE, prints information during plotting.
#' @param ran.seed Integer, random seed for reproducibility. Defaults to 1234. If NULL, no seed set.
#' @return List of ggplot objects containing plots of representative parameter distributions, Shapiro-Wilk normality test results, and autocorrelation plots for bootstrap and MCMC parameter estimates.
#' @noRd
.wisp_plot_MCMC_bs_comparison <- function(x, opts, verbose = TRUE, ran.seed = 1234) {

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
  param_mcmc <- x[["sample.params.MCMC"]]
  param_bs   <- x[["sample.params.bs"]]
  if (is.null(param_bs) || is.null(param_mcmc) || length(param_bs) == 0 || length(param_mcmc) == 0) {
    return(NULL)
  }

  if (verbose) .snk_report_progress("Making MCMC vs bootstrap parameter distribution comparison plots")

  st <- list(title_size = opts$title_size, axis_size = opts$axis_size, legend_size = opts$legend_size)
  if (!is.null(.wisp_user_colors(opts, "method"))) {
    hues             <- .wisp_hue(2)
    st$method_colors <- .wisp_colors(opts, "method", c(Bootstrap = hues[1], MCMC = hues[2]))
  }

  # Mean "normality" (p-value of Shapiro test over small resamples) of one parameter, for each method. With
  # guard = TRUE, resamples with a single unique value give NA (and a warning) instead of an error.
  n_resamples <- 100
  sample_size <- 35
  mean_normality <- function(pnum, guard) {
    mcmc_vals    <- param_mcmc[, pnum]
    bs_vals      <- param_bs[,   pnum]
    mcmc_sw_stat <- rep(NA, n_resamples)
    bs_sw_stat   <- rep(NA, n_resamples)
    skipped_mcmc <- FALSE
    skipped_bs   <- FALSE
    for (i in 1:n_resamples) {
      mcmc_vals_sample <- sample(mcmc_vals, sample_size, replace = TRUE)
      bs_vals_sample   <- sample(bs_vals,   sample_size, replace = TRUE)
      if (!guard || length(unique(mcmc_vals_sample)) > 1) {
        mcmc_sw_stat[i] <- shapiro.test(mcmc_vals_sample)$p.value
      } else {
        skipped_mcmc <- TRUE
      }
      if (!guard || length(unique(bs_vals_sample)) > 1) {
        bs_sw_stat[i] <- shapiro.test(bs_vals_sample)$p.value
      } else {
        skipped_bs <- TRUE
      }
    }
    if (skipped_bs) {
      warning("Some parameters had only one unique bootstrap resample value, Shapiro test not computed for them.")
    }
    if (skipped_mcmc) {
      warning("Some parameters had only one unique MCMC resample value, Shapiro test not computed for them.")
    }
    c(mcmc = mean(mcmc_sw_stat), bs = mean(bs_sw_stat))
  }

  # Distribution of normality over parameters, for each method
  df_shapiro <- do.call(rbind, lapply(
    1:ncol(param_mcmc),
    function(pnum) {
      nm <- mean_normality(pnum, guard = TRUE)
      data.frame(
        sw_stat = c(nm[["mcmc"]], nm[["bs"]]),
        method  = as.factor(c("MCMC", "Bootstrap"))
      )
    }
  ))
  plot_comparison_Shapiro <- .bs_comparison_plot(df_shapiro, "shapiro", st)

  # For each method, order parameters by "normality" (from a second, independent set of resamples)
  mcmc_pvals <- rep(NA, ncol(param_mcmc))
  bs_pvals   <- rep(NA, ncol(param_bs))
  for (p in 1:ncol(param_mcmc)) {
    nm            <- mean_normality(p, guard = FALSE)
    mcmc_pvals[p] <- nm[["mcmc"]]
    bs_pvals[p]   <- nm[["bs"]]
  }
  mcmc_pvals_order <- order(mcmc_pvals)
  bs_pvals_order   <- order(bs_pvals)

  # Take 10 equally spaced parameters from the ordered list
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
      data.frame(
        x = c(d_mcmc$x - mcmc_peak, d_bs$x - bs_peak),
        y = c(d_mcmc$y, d_bs$y),
        method = rep(c("MCMC", "Bootstrap"), each = length(d_mcmc$x)),
        param = factor(pnum)
      )
    }
  )
  df_dens   <- do.call(rbind, dens_list)
  df_dens$y <- log(df_dens$y+1)
  plot_comparison_density <- .bs_comparison_plot(df_dens, "density", st)

  # Next-step autocorrelation of each parameter's resamples (for bootstraps, a control: expect none)
  if (ncol(param_mcmc) != ncol(param_bs)) {
    stop("Sample results from MCMC and bootstrap have different number of parameters")
  }
  next_step_cor <- function(samples) {
    n <- nrow(samples)
    vapply(
      seq_len(ncol(samples)),
      function(i) cor(x = samples[c(1:(n-1)),i], y = samples[c(2:n),i], method = "pearson"),
      numeric(1)
    )
  }
  den_MCMC <- density(next_step_cor(param_mcmc))
  den_bs   <- density(next_step_cor(param_bs))
  plot_sample_correlations <- .bs_comparison_plot(
    data.frame(
      density  = log(c(den_MCMC$y, den_bs$y) + 1),
      auto_cor = c(den_MCMC$x, den_bs$x),
      method   = c(rep("MCMC", length(den_MCMC$x)), rep("Bootstrap", length(den_bs$x)))
    ),
    "autocor", st
  )

  list(
    plot_sample_correlations = plot_sample_correlations,
    plot_comparison_Shapiro  = plot_comparison_Shapiro,
    plot_comparison_density  = plot_comparison_density
  )

}
