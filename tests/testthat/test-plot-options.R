# Appearance settings of plot(model, ...): titles, axis labels, text sizes and colors, and their agreement with the
# plot.settings argument of wisp(). Run on the small synthetic multi-parameter fixture (see helper-fixtures.R), so
# this stays in the fast tier.

fit_small <- function(plot.settings = list(print.plots = FALSE)) {
  wisp(
    count.data     = make_small_multiparam_countdata(),
    variables      = list(timeseries = "age"),
    model.settings = list(LRO_cost = "none"),
    plot.settings  = plot.settings,
    MCMC.settings  = list(MCMC.steps = 100, MCMC.burnin = 20),
    bootstraps.num = 10,
    max.fork       = 1,
    verbose        = FALSE
  )
}
model <- fit_small()
quiet <- function(...) plot(model, ..., print.plots = FALSE, verbose = FALSE)
labs_of    <- function(p) ggplot2::get_labs(p)
colours_of <- function(p, layer = 1) unique(ggplot2::ggplot_build(p)$data[[layer]]$colour)

test_that("plot() and plot.settings take the same appearance settings, under the same names", {
  settings <- names(wispack:::.wisp_plot_defaults())
  formals_after_dots <- names(formals(wispack:::plot.wisp))
  formals_after_dots <- formals_after_dots[-seq_len(which(formals_after_dots == "..."))]
  expect_setequal(formals_after_dots, setdiff(settings, "print.plots"))
  expect_true("print.plots" %in% names(formals(wispack:::plot.wisp)))
  # every setting is stored on the fitted model, whether or not it was given
  expect_true(all(settings %in% names(model$plot.settings)))
})

test_that("a setting has the same effect given in plot.settings or in the plot() call", {
  styled <- fit_small(list(
    print.plots = FALSE, plot_title = "My title", x_label = "Depth", y_label = "Counts", title_size = 9,
    axis_size = 7, legend_size = 6, CI_style = FALSE, count_size = 3, colors = list(treatment = c(ref = "#111111", "18" = "#222222"))
  ))
  from_settings <- plot(styled, type = "ratecount", species = "demoGene", print.plots = FALSE, verbose = FALSE)[[1]]
  from_call <- quiet(
    type = "ratecount", species = "demoGene", plot_title = "My title", x_label = "Depth", y_label = "Counts",
    title_size = 9, axis_size = 7, legend_size = 6, CI_style = FALSE, count_size = 3,
    colors = list(treatment = c(ref = "#111111", "18" = "#222222"))
  )[[1]]
  expect_equal(labs_of(from_settings)[c("title", "x", "y")], list(title = "My title", x = "Depth", y = "Counts"))
  expect_equal(labs_of(from_call)[c("title", "x", "y")], labs_of(from_settings)[c("title", "x", "y")])
  set.seed(1); built_settings <- ggplot2::ggplot_build(from_settings)$data
  set.seed(1); built_call     <- ggplot2::ggplot_build(from_call)$data
  expect_equal(built_call, built_settings)
  expect_equal(from_call$theme$plot.title$size, 9)
  expect_equal(from_settings$theme$plot.title$size, 9)
  expect_equal(from_settings$theme$axis.text$size, 7)
  expect_equal(from_settings$theme$legend.text$size, 6)
})

test_that("a single title or axis label goes on every plot, a named vector on the plots it names", {
  rc <- quiet(type = "ratecount", plot_title = "T", x_label = "X", y_label = "Y")
  expect_true(all(vapply(rc, function(p) identical(labs_of(p)$title, "T"), logical(1))))
  expect_true(all(vapply(rc, function(p) identical(labs_of(p)$x, "X") && identical(labs_of(p)$y, "Y"), logical(1))))

  default <- quiet(type = "ratecount")
  one     <- quiet(type = "ratecount", plot_title = c(plot_pred_context_demoContext = "Reference"))
  expect_equal(labs_of(one$plot_pred_context_demoContext)$title, "Reference")
  others <- setdiff(names(default), "plot_pred_context_demoContext")
  expect_gt(length(others), 0)
  expect_equal(lapply(one[others], function(p) labs_of(p)$title), lapply(default[others], function(p) labs_of(p)$title))

  expect_error(quiet(type = "ratecount", plot_title = c(no_such_plot = "x")), "unknown plot")
  expect_error(quiet(type = "ratecount", plot_title = c("a", "b")), "single string")

  # every plot type takes them
  for (type in c("timeseries", "parameters", "effect.dist", "MCMC.walks", "MCMC.bs.comparison")) {
    plots <- quiet(type = type, plot_title = "T", y_label = "Y")
    plots <- plots[!vapply(plots, is.null, logical(1))]
    expect_true(all(vapply(plots, function(p) identical(labs_of(p)$title, "T"), logical(1))), info = type)
    expect_true(all(vapply(plots, function(p) identical(labs_of(p)$y, "Y"), logical(1))), info = type)
  }
  expect_equal(labs_of(quiet(type = "ratecount", species = "demoGene", decompose = TRUE, plot_title = "T")[[1]])$title, "T")
})

test_that("default titles and labels are unchanged when none are given", {
  rc <- quiet(type = "ratecount", species = "demoGene")[[1]]
  expect_equal(labs_of(rc)[c("title", "x", "y")], list(title = "Predicted rates", x = "Bin", y = "Rate"))
  ts <- quiet(type = "timeseries", species = "demoGene")[[1]]
  expect_equal(labs_of(ts)[c("title", "x", "y")], list(title = "Predicted rates for demoGene", x = "Time point", y = "Rate"))
})

test_that("text sizes can be set for every plot type", {
  for (type in c("ratecount", "timeseries", "parameters", "effect.dist", "MCMC.walks", "MCMC.bs.comparison")) {
    plots <- quiet(type = type, title_size = 11, axis_size = 8, legend_size = 5)
    plots <- plots[!vapply(plots, is.null, logical(1))]
    expect_true(all(vapply(plots, function(p) p$theme$plot.title$size == 11, logical(1))), info = type)
    expect_true(all(vapply(plots, function(p) p$theme$axis.title$size == 8, logical(1))), info = type)
    expect_true(all(vapply(plots, function(p) p$theme$legend.title$size == 5, logical(1))), info = type)
  }
  # the model's own plot.settings are the default
  expect_equal(quiet(type = "effect.dist")[[1]]$theme$plot.title$size, model$plot.settings$title_size)
})

test_that("colors take one color per level, by name or in order", {
  trts <- model$treatment$names
  expect_length(trts, 2)

  named <- quiet(type = "ratecount", species = "demoGene", colors = list(treatment = c(ref = "#010101", "18" = "#020202")))[[1]]
  expect_equal(colours_of(named, 1), "#010101")
  expect_equal(colours_of(named, 3), "#020202")
  expect_equal(unique(ggplot2::ggplot_build(named)$data[[2]]$fill), "#010101")

  in_order <- quiet(type = "ratecount", species = "demoGene", colors = list(treatment = c("#010101", "#020202")))[[1]]
  expect_equal(colours_of(in_order, 3), "#020202")

  # a plain vector is the main color group of the plot type
  shorthand <- quiet(type = "ratecount", species = "demoGene", colors = c("#010101", "#020202"))[[1]]
  expect_equal(colours_of(shorthand, 3), "#020202")

  # a partly named vector leaves the other levels at their defaults
  default <- quiet(type = "ratecount", species = "demoGene")[[1]]
  partial <- quiet(type = "ratecount", species = "demoGene", colors = list(treatment = c("18" = "#020202")))[[1]]
  expect_equal(colours_of(partial, 1), colours_of(default, 1))
  expect_equal(colours_of(partial, 3), "#020202")

  expect_error(quiet(type = "ratecount", colors = list(treatment = "red")), "need 2 color")
  expect_error(quiet(type = "ratecount", colors = list(treatment = c(nope = "red"))), "unknown level")
  expect_error(quiet(type = "ratecount", colors = list(nonsense = "red")), "names from")
})

test_that("each kind of plotted data can be colored", {
  ts <- quiet(type = "timeseries", species = "demoGene", colors = c("Block 1" = "#030303"))[[1]]
  expect_true("#030303" %in% colours_of(ts, 1))

  hist <- quiet(type = "effect.dist", colors = "#040404")[[1]]
  expect_equal(unique(ggplot2::ggplot_build(hist)$data[[1]]$fill), "#040404")

  params <- quiet(type = "parameters", species = "demoGene", colors = c(rate = "#050505"))
  fills  <- unique(ggplot2::ggplot_build(params[[1]])$data[[1]]$fill)
  expect_true("#050505" %in% fills)
  expect_length(fills, 3)

  comparison <- quiet(type = "MCMC.bs.comparison", colors = c(MCMC = "#060606", Bootstrap = "#070707"))
  expect_setequal(colours_of(comparison$plot_comparison_Shapiro, 1), c("#060606", "#070707"))

  walks <- quiet(type = "MCMC.walks", colors = list(nll = c(neg.loglik = "#080808"), walks = c("#090909", "#0A0A0A")))
  expect_true("#080808" %in% colours_of(walks$plot.walks.nll, 1))
  expect_true("#090909" %in% colours_of(walks$plot.walks.parameters_low, 1))

  bounded <- quiet(type = "ratecount", species = "demoGene", dim.boundaries = c(A = 5), colors = list(boundary = "#0B0B0B"))[[1]]
  expect_true("#0B0B0B" %in% unlist(lapply(ggplot2::ggplot_build(bounded)$data, function(d) d$colour)))
})

test_that("colors in plot.settings that do not fit a plot give a warning, not an error", {
  styled <- model
  styled$plot.settings$colors <- list(treatment = c("red"))  # the model has two treatments
  expect_warning(
    p <- plot(styled, type = "ratecount", species = "demoGene", print.plots = FALSE, verbose = FALSE),
    "using the default colors"
  )
  expect_s3_class(p[[1]], "ggplot")
})

test_that("dim.boundaries is the one name for boundaries, and its older name still works", {
  expect_true(all(c("dim.boundaries", "dim.bounds") %in% names(model$plot.settings)))
  old_name <- wisp(make_tiny_countdata(), fit_only = TRUE, model.settings = list(LRO_cost = "none"),
                   plot.settings = list(print.plots = FALSE, dim.bounds = c(A = 5, B = 12)), verbose = FALSE)
  new_name <- wisp(make_tiny_countdata(), fit_only = TRUE, model.settings = list(LRO_cost = "none"),
                   plot.settings = list(print.plots = FALSE, dim.boundaries = c(A = 5, B = 12)), verbose = FALSE)
  expect_equal(old_name$plot.settings$dim.boundaries, c(A = 5, B = 12))
  expect_equal(old_name$plot.settings$dim.bounds, c(A = 5, B = 12))
  expect_equal(new_name$plot.settings, old_name$plot.settings)
  vlines <- function(p) sum(vapply(p$layers, function(l) inherits(l$geom, "GeomVline"), logical(1)))
  expect_equal(vlines(plot(old_name, print.plots = FALSE, verbose = FALSE)[[1]]), 1)
  expect_equal(vlines(plot(old_name, dim.boundaries = NULL, print.plots = FALSE, verbose = FALSE)[[1]]), 0)
  expect_equal(vlines(quiet(type = "ratecount", species = "demoGene", dim.bounds = c(3, 9))[[1]]), 1)
  expect_error(
    wisp(make_tiny_countdata(), fit_only = TRUE, plot.settings = list(dim.bounds = 1, dim.boundaries = 2), verbose = FALSE),
    "only one of"
  )
})

test_that("a model fitted before 2.7.1 still plots, with its stored boundaries", {
  legacy <- model
  legacy$plot.settings <- legacy$plot.settings[c(
    "print.plots", "log.scale", "splitting_factor", "CI_style", "splitting_factor_colors", "label_size", "title_size",
    "axis_size", "legend_size", "count_size", "count_jitter", "count.alpha.ran", "count.alpha.none", "pred.alpha.ran",
    "pred.alpha.none"
  )]
  legacy$plot.settings$label_size <- 5.5
  legacy$plot.settings$dim.bounds <- c(A = 5)
  p <- plot(legacy, type = "ratecount", species = "demoGene", print.plots = FALSE, verbose = FALSE)[[1]]
  expect_true(any(vapply(p$layers, function(l) inherits(l$geom, "GeomVline"), logical(1))))
  # label_size was stored but never used before 2.7.1, so boundary labels keep following axis_size
  label_layer <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomLabel"), logical(1)))
  expect_equal(unique(ggplot2::ggplot_build(p)$data[[label_layer]]$size), 0.4 * legacy$plot.settings$axis_size)
  expect_equal(
    unique(ggplot2::ggplot_build(quiet(type = "ratecount", species = "demoGene", dim.boundaries = c(A = 5), label_size = 3)[[1]])$data[[label_layer]]$size),
    3
  )
})

test_that("arguments a plot type does not take are errors, and settings it does not use are warnings", {
  expect_error(quiet(type = "ratecount", no_such_argument = 1), "unused argument")
  expect_error(quiet(type = "timeseries", violin = FALSE), "unused argument")
  expect_warning(quiet(type = "parameters", species = "demoGene", CI_style = FALSE), "no effect")
  expect_warning(quiet(type = "ratecount", species = "demoGene", decompose = TRUE, CI_style = TRUE), "no effect")
  expect_error(wisp(make_tiny_countdata(), fit_only = TRUE, plot.settings = list(no_such_setting = 1), verbose = FALSE),
               "can contain only")
})

test_that("plots do not carry the fitted model with them", {
  holds_model <- function(p) {
    env <- p$plot_env
    any(vapply(ls(env, all.names = TRUE), function(nm) {
      obj <- get(nm, envir = env)
      is.list(obj) && !is.null(obj$fitted.parameters)
    }, logical(1)))
  }
  for (type in c("ratecount", "timeseries", "parameters", "effect.dist", "MCMC.walks", "MCMC.bs.comparison")) {
    plots <- quiet(type = type)
    plots <- plots[!vapply(plots, is.null, logical(1))]
    expect_false(any(vapply(plots, holds_model, logical(1))), info = type)
    expect_identical(environment(wispack:::.wisp_theme), parent.env(plots[[1]]$plot_env), info = type)
  }
  # so the saved size of a set of plots does not grow with the size of the model they were made from
  size <- function(obj) length(serialize(obj, NULL))
  padded <- model
  padded$padding <- numeric(2e6)  # 16 MB that no plot draws
  plots_of <- function(m) plot(m, type = "ratecount", species = "demoGene", decompose = TRUE, print.plots = FALSE, verbose = FALSE)
  expect_lt(size(plots_of(padded)) - size(plots_of(model)), 1e6)
})

test_that("the reference-level plot draws every random level, whatever the levels are called", {
  ref_plot <- quiet(type = "ratecount")$plot_pred_context_demoContext
  built    <- ggplot2::ggplot_build(ref_plot)$data
  # two layers (points, line) for "none", and two for each of the random levels r1 and r2
  expect_length(built, 6)
  expect_true(all(vapply(built, nrow, integer(1)) > 0))
})
