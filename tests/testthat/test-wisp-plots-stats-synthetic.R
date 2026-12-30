# Mechanical exercise of the plotting/stats machinery (plot(model, type = "ratecount"[, decompose = TRUE]/
# "timeseries"/"parameters"/"MCMC.walks"/"MCMC.bs.comparison"), sample_stats(), and the print/summary/residuals/
# coef/confint S3 methods for class "wisp") on a small synthetic model with more than one fitted parameter and a
# handful of bootstrap resamples -- see tests/testthat/helper-fixtures.R's make_small_multiparam_countdata(). This
# is decoupled from "does a specific RORB story reproduce" (that's the slow-tier real-data tests and the tutorial
# vignettes); it only checks that each function runs without error and returns the expected shape/structure, not
# specific values.
#
# A single-fitted-parameter model hits real, previously-fixed degenerate edge cases in this package, so the
# fixture deliberately has several (14 at the default sizing). Fitting the model once here and reusing it
# across test_that() blocks keeps the file fast (a few seconds total).

model <- wisp(
  count.data     = make_small_multiparam_countdata(),
  variables      = list(timeseries = "age"),
  model.settings = list(LRO_cost = "none"),
  plot.settings  = list(print.plots = FALSE),
  MCMC.settings  = list(MCMC.steps = 100, MCMC.burnin = 20),
  bootstraps.num = 10,
  max.fork       = 1,
  verbose        = FALSE
)

test_that("the synthetic fixture has more than one fitted parameter", {
  expect_gt(length(model$fitted.parameters), 1)
  expect_true(all(is.finite(model$fitted.parameters)))
})

test_that("plot(model, type = \"ratecount\") runs on the synthetic fixture", {
  rc <- plot(model, type = "ratecount", species = "demoGene", print.plots = FALSE, verbose = FALSE)
  expect_true(is.list(rc))
  expect_true("plot_pred_context_demoContext_fixEff_demoGene" %in% names(rc))
  expect_s3_class(rc$plot_pred_context_demoContext_fixEff_demoGene, "ggplot")
})

test_that("plot(model, type = \"ratecount\", decompose = TRUE) runs on the synthetic fixture", {
  decomp <- plot(model, type = "ratecount", species = "demoGene", decompose = TRUE, print.plots = FALSE)
  expect_true(is.list(decomp))
  expect_gt(length(decomp), 0)
})

test_that("plot(model, type = \"ratecount\", decompose = TRUE) errors clearly without exactly one species", {
  expect_error(
    plot(model, type = "ratecount", decompose = TRUE, print.plots = FALSE, verbose = FALSE),
    "exactly one"
  )
  expect_error(
    plot(model, type = "ratecount", species = c("demoGene", "other"), decompose = TRUE, print.plots = FALSE, verbose = FALSE),
    "exactly one"
  )
})

test_that("decompose = TRUE is rejected for any type other than \"ratecount\"", {
  expect_error(
    plot(model, type = "timeseries", species = "demoGene", decompose = TRUE, print.plots = FALSE, verbose = FALSE),
    "only valid when type"
  )
})

test_that("plot(model, type = \"timeseries\") runs on the synthetic fixture", {
  ts <- plot(model, type = "timeseries", species = "demoGene", print.plots = FALSE, verbose = FALSE)
  expect_true(is.list(ts))
  expect_true("plot_pred_context_demoContext_timeseries_demoGene" %in% names(ts))
  expect_s3_class(ts$plot_pred_context_demoContext_timeseries_demoGene, "ggplot")
})

test_that("plot(model, type = \"parameters\") runs on the synthetic fixture", {
  pp <- plot(model, type = "parameters", species = "demoGene", print.plots = FALSE, verbose = FALSE)
  expect_true(is.list(pp))
  expect_true("plot_baseline_demoContext_demoGene" %in% names(pp))
  expect_true("plot_ranEff_demoContext_demoGene" %in% names(pp))
})

test_that("plot(model, type = \"MCMC.walks\") runs on the synthetic fixture", {
  mw <- plot(model, type = "MCMC.walks", print.plots = FALSE, verbose = FALSE, low_samples = 5)
  expect_true(is.list(mw))
  expect_true(all(c("plot.walks.parameters_low", "plot.walks.parameters_high", "plot.walks.nll") %in% names(mw)))
})

test_that("plot(model, type = \"MCMC.bs.comparison\") runs on the synthetic fixture (needs >1 parameter to not crash)", {
  bc <- plot(model, type = "MCMC.bs.comparison", print.plots = FALSE, verbose = FALSE)
  expect_true(is.list(bc))
  expect_true(all(c("plot_sample_correlations", "plot_comparison_Shapiro", "plot_comparison_density") %in% names(bc)))
  expect_s3_class(bc$plot_comparison_density, "ggplot")
})

test_that("species is ignored with a warning for types with no species argument", {
  expect_warning(
    plot(model, type = "effect.dist", species = "demoGene", print.plots = FALSE, verbose = FALSE),
    "species"
  )
})

test_that("sample_stats runs on the synthetic fixture", {
  ss <- sample_stats(model, verbose = FALSE)
  expect_true(is.data.frame(ss$stats$parameters))
  expect_gt(nrow(ss$stats$parameters), 1)
  expect_true(all(c("parameter", "estimate", "CI.low", "CI.high", "p.value") %in% names(ss$stats$parameters)))
})

test_that("print(model) runs on the synthetic fixture", {
  expect_output(print(model), "Fitted wisp model")
})

test_that("summary(model)/print(summary(model)) run on the synthetic fixture", {
  s <- summary(model)
  expect_s3_class(s, "summary.wisp")
  expect_true(is.data.frame(s$parameters))
  expect_output(print(s), "Summary of fitted wisp model")
})

test_that("residuals(model) runs on the synthetic fixture", {
  r_raw <- residuals(model)
  r_log <- residuals(model, type = "log")
  expect_true(is.data.frame(r_raw))
  expect_true(is.data.frame(r_log))
  expect_true(all(c("group", "mean", "sd", "variance") %in% names(r_raw)))
})

test_that("coef(model) runs on the synthetic fixture", {
  cf <- coef(model)
  expect_true(is.numeric(cf))
  expect_false(is.null(names(cf)))
  expect_equal(unname(cf), unname(model$fitted.parameters))
})

test_that("confint(model) runs on the synthetic fixture", {
  ci <- confint(model)
  expect_true(is.matrix(ci))
  expect_true(all(c("CI.low", "CI.high") %in% colnames(ci)))
  expect_equal(nrow(ci), nrow(model$stats$parameters))

  ci_subset <- confint(model, parm = model$param.names[1])
  expect_equal(nrow(ci_subset), 1)

  ci_90 <- confint(model, level = 0.9)
  expect_true(is.matrix(ci_90))
  expect_equal(nrow(ci_90), nrow(model$stats$parameters))
})

test_that("time-series dots average each group's counts over that group's own blocks", {
  # Two groups whose single transition point sits at clearly different bins, so that using one group's transition
  # point for the other group's dots changes them
  withr_set_seed(1)
  grid       <- expand.grid(bin = 1:20, age = c(12, 18), hemisphere = c("left", "right"), ran = c("r1", "r2"), rep = 1:6)
  true_tp    <- ifelse(grid$hemisphere == "left", 6, 13)
  grid$count <- rpois(nrow(grid), ifelse(grid$bin <= true_tp, 3, 12))
  split_model <- wisp(
    count.data     = data.frame(
      bin = grid$bin, count = grid$count, age = grid$age, hemisphere = as.character(grid$hemisphere),
      ran = grid$ran, species = "demoGene", context = "demoContext"
    ),
    variables      = list(timeseries = "age", fixedeffects = c("hemisphere", "age")),
    model.settings = list(LRO_cost = "none"),
    plot.settings  = list(print.plots = FALSE),
    fit_only       = TRUE,
    verbose        = FALSE
  )

  # Fitted transition points of each treatment (rows) at each block boundary (columns), directly from the model
  wm      <- split_model$weight.matrix
  tp_idx  <- split_model$param.idx0$beta[[3]][[1]][[1]] + 1
  tpoints <- wm %*% matrix(split_model$fitted.parameters[tp_idx], nrow = nrow(wm))
  n_block <- ncol(tpoints) + 1
  expect_gt(n_block, 1)

  # Row of each hemisphere x age group; a treatment's components are its non-reference levels
  comps  <- split_model$treatment$components
  row_of <- function(hemisphere, age) {
    which(vapply(comps, function(x) ("right" %in% x) == (hemisphere == "right") && ("18" %in% x) == (age == 18), logical(1)))
  }
  bins_of <- function(row, b) {
    from <- if (b == 1) 1 else ceiling(tpoints[row, b - 1])
    to   <- if (b == n_block) 20 else floor(tpoints[row, b])
    seq(from, to)
  }
  # The hemispheres' last blocks must start at different bins, or this test could not tell them apart
  expect_false(identical(bins_of(row_of("left", 12), n_block), bins_of(row_of("right", 12), n_block)))

  dots <- plot(split_model, type = "timeseries", splitting_factor = "hemisphere", species = "demoGene",
               print.plots = FALSE, verbose = FALSE)$plot_pred_context_demoContext_timeseries_demoGene$data
  observed <- split_model$count.data.summed
  expect_equal(nrow(dots), 2 * 2 * n_block * 3) # hemisphere x age x block x (two random-effect levels and "none")
  expected <- vapply(seq_len(nrow(dots)), function(i) {
    row  <- row_of(dots$splitting_factor[i], dots$timeseries[i])
    bins <- bins_of(row, as.integer(sub("Block ", "", dots$block[i])))
    rows <- observed$treatment == split_model$treatment$names[row] & observed$ran == dots$ran[i] & observed$bin %in% bins
    mean(observed$count[rows], na.rm = TRUE)
  }, numeric(1))
  expect_equal(dots$count, expected)
})
