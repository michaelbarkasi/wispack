# cortical_coordinate_transform() must give each mouse the same bins whatever the random seed, the order of the
# mice, the other mice loaded with it, or last-digit floating-point noise, and must leave the caller's random state
# alone. Up to 2.6.6 the laminar curve was flattened by an nls fit to a random half of the layer's cells, so a
# mouse's bins depended on all of these. Also: robust curve fitting, quantile layer boundaries, and the LRO grid
# search's handling of failed grid points.

# Three synthetic mice with curved layers (make_synthetic_cortex() is in helper-synthetic-cortex.R)
make_three_mice <- function() {
  set.seed(42)
  mice <- list(
    make_synthetic_cortex(1, c(L23 = 3, L4 = 2, L5 = 3, L6a = 2, L6b = 1), c(L23 = 3, L4 = 2, L5 = 4, L6a = 2, L6b = 1), curvature = 0.02),
    make_synthetic_cortex(2, c(L23 = 3, L4 = 2, L5 = 4, L6a = 2, L6b = 1), c(L23 = 4, L4 = 2, L5 = 3, L6a = 3, L6b = 1), curvature = -0.015),
    make_synthetic_cortex(3, c(L23 = 2, L4 = 2, L5 = 3, L6a = 3, L6b = 1), c(L23 = 3, L4 = 3, L5 = 3, L6a = 2, L6b = 1), curvature = 0.03)
  )
  lapply(mice, function(m) {
    m$layer      <- factor(m$layer, levels = c("L1", "L23", "L4", "L5", "L6a", "L6b"))
    m$hemisphere <- factor(m$hemisphere, levels = c("left", "right"))
    m$trscrpt_gene_symb <- "Gene1"
    m$cell_id <- paste0("m", m$mouse, "_", seq_len(nrow(m)))
    m
  })
}

# Run the transform on some mice, renumbering them 1..n in the order given (the function expects mouse labels 1..n)
run_transform <- function(mice, ...) {
  mice <- lapply(seq_along(mice), function(i) { m <- mice[[i]]; m$mouse <- i; m })
  df   <- do.call(rbind, mice)
  slice_plots <- setNames(rep(list(ggplot2::ggplot()), length(mice)), paste0("slice_plot", seq_along(mice)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  utils::capture.output(res <- cortical_coordinate_transform(list(count_data = df, slice_plots = slice_plots),
                                                             total_bins = 50, verbose = FALSE, ...))
  res
}

# Bins of one mouse's cells, in the mouse's own row order
bins_of <- function(res, cell_ids) {
  out <- res$df[match(cell_ids, res$df$cell_id), c("x_bins", "y_bins")]
  rownames(out) <- NULL
  out
}

test_that(".thin_rows is deterministic, evenly spaced, and leaves the random state alone", {
  set.seed(1)
  before <- .Random.seed
  expect_equal(wispack:::.thin_rows(5, 10), 1:5)
  idx <- wispack:::.thin_rows(1000, 10)
  expect_length(idx, 10)
  expect_equal(range(idx), c(1, 1000))
  expect_identical(idx, wispack:::.thin_rows(1000, 10))
  expect_identical(.Random.seed, before)
})

test_that(".robust_layer_curve recovers a quadratic despite stray cells, deterministically", {
  set.seed(7)
  x <- runif(2000, 0, 40)
  y <- 5 + 0.3 * x - 0.01 * x^2 + rnorm(2000, sd = 0.2)
  # 2% of cells far off the curve
  stray    <- sample(2000, 40)
  y[stray] <- y[stray] + 30
  before <- .Random.seed
  beta   <- wispack:::.robust_layer_curve(x, y)
  expect_identical(.Random.seed, before)
  expect_equal(beta, c(5, 0.3, -0.01), tolerance = 0.05)
  expect_identical(beta, wispack:::.robust_layer_curve(x, y))
  # Same cells in another order: same fit
  o <- sample(2000)
  expect_equal(wispack:::.robust_layer_curve(x[o], y[o]), beta)
  # Too few cells for a fit
  expect_null(wispack:::.robust_layer_curve(1:10, 1:10))
})

test_that(".layer_boundary_bins with a low quantile ignores a stray cell; 0 gives the lowest bin", {
  y   <- c(1, 20:219)                 # one stray cell at bin 1, 200 cells from bin 20 up
  lay <- rep("L4", length(y))
  hem <- rep("left", length(y))
  expect_equal(wispack:::.layer_boundary_bins(y, lay, hem, "L4", boundary_quantile = 0), 1)
  expect_equal(wispack:::.layer_boundary_bins(y, lay, hem, "L4", boundary_quantile = 0.02), 23)
  # The quantile is of type 1: always a bin some cell is in
  expect_true(wispack:::.layer_boundary_bins(y, lay, hem, "L4", boundary_quantile = 0.05) %in% y)
  expect_error(wispack:::.layer_boundary_bins(y, lay, hem, "L4", boundary_quantile = 0.5), "boundary_quantile")
  expect_error(wispack:::.layer_boundary_bins(y, lay, hem, "L4", boundary_quantile = -0.1), "boundary_quantile")
})

test_that("cortical_coordinate_transform does not depend on the random seed and leaves the random state alone", {
  skip_if_not_installed("scales")
  mice <- make_three_mice()
  set.seed(1)
  before <- .Random.seed
  res1 <- run_transform(mice)
  expect_identical(.Random.seed, before)
  set.seed(99)
  res2 <- run_transform(mice)
  expect_identical(res1$df[, c("x_bins", "y_bins", "x_trans", "y_trans")], res2$df[, c("x_bins", "y_bins", "x_trans", "y_trans")])
  expect_identical(res1$layer.boundary.bins, res2$layer.boundary.bins)
  # Repeat runs are identical
  set.seed(1)
  expect_identical(run_transform(mice)$df, res1$df)
})

test_that("a mouse gets the same bins alone, with other mice, and in any order", {
  skip_if_not_installed("scales")
  mice <- make_three_mice()
  all3 <- run_transform(mice)
  for (i in seq_along(mice)) {
    alone <- run_transform(mice[i])
    expect_identical(bins_of(alone, mice[[i]]$cell_id), bins_of(all3, mice[[i]]$cell_id), label = paste("mouse", i, "alone"))
    expect_equal(unname(alone$layer.boundary.bins[1, ]), unname(all3$layer.boundary.bins[i, ]), label = paste("boundaries of mouse", i))
  }
  rev3 <- run_transform(rev(mice))
  for (i in seq_along(mice)) {
    expect_identical(bins_of(rev3, mice[[i]]$cell_id), bins_of(all3, mice[[i]]$cell_id), label = paste("mouse", i, "in reverse order"))
  }
  # Shuffled rows within the data: each cell keeps its bins
  set.seed(3)
  shuffled <- lapply(mice, function(m) m[sample(nrow(m)), ])
  shuf3 <- run_transform(shuffled)
  for (i in seq_along(mice)) {
    expect_identical(bins_of(shuf3, mice[[i]]$cell_id), bins_of(all3, mice[[i]]$cell_id), label = paste("mouse", i, "with shuffled rows"))
  }
})

test_that("last-digit noise in the coordinates does not move cells between bins", {
  skip_if_not_installed("scales")
  mice  <- make_three_mice()
  base  <- run_transform(mice)
  noisy <- lapply(mice, function(m) {
    m$x_coord <- m$x_coord * (1 + 1e-14)
    m$y_coord <- m$y_coord * (1 - 1e-14)
    m
  })
  res <- run_transform(noisy)
  expect_identical(res$df[, c("x_bins", "y_bins")], base$df[, c("x_bins", "y_bins")])
})

test_that("curved layers are flattened", {
  skip_if_not_installed("scales")
  mice <- make_three_mice()
  res  <- run_transform(mice)
  # After flattening, L4's transformed y should not depend on x: compare the spread of L4's y across x thirds
  for (i in seq_along(mice)) {
    for (hem in c("left", "right")) {
      d <- res$df[res$df$mouse == i & res$df$hemisphere == hem & res$df$layer == "L4", ]
      thirds <- cut(d$x_trans, 3)
      meds   <- tapply(d$y_trans, thirds, stats::median)
      expect_lt(diff(range(meds)), 0.5, label = paste("L4 flatness, mouse", i, hem))
    }
  }
})

test_that("cortical_coordinate_transform output matches the stored reference", {
  skip_if_not_installed("scales")
  res <- run_transform(make_three_mice())
  summary <- list(
    y_bins_by_mouse     = lapply(split(res$df$y_bins, res$df$mouse), function(b) tabulate(b, nbins = 50)),
    x_bins_by_mouse     = lapply(split(res$df$x_bins, res$df$mouse), function(b) tabulate(b, nbins = 50)),
    layer_boundary_bins = unname(res$layer.boundary.bins)
  )
  expect_snapshot_value(summary, style = "json2")
})

test_that("the LRO grid search records failures, chooses a point that did not fail, and does not warn", {
  cd <- make_small_multiparam_countdata()
  vars <- list(count = "count", bin = "bin", species = "species", context = "context", ran = "ran",
               timeseries = "age", fixedeffects = c("age"))
  expect_no_warning(
    out <- utils::capture.output(
      model <- wisp(cd, variables = vars, fit_only = TRUE, verbose = TRUE,
                    model.settings = list(LRO_cost = "AIC"), plot.settings = list(print.plots = FALSE))
    )
  )
  g <- model$LRO.grid.search.results
  expect_identical(colnames(g), c("LROwindow_factor", "LROcutoff", "neg_loglik", "penalized_neg_loglik", "success_code",
                                  "n_params", "AIC", "BIC", "feasible_start", "failed"))
  expect_true(all(g[, "failed"] %in% c(0, 1)))
  expect_true(all(g[, "feasible_start"] %in% c(0, 1)))
  # Every point whose fit did not converge is marked failed
  expect_true(all(g[g[, "success_code"] != 3, "failed"] == 1))
  ok <- g[, "failed"] == 0
  skip_if(!any(ok), "every grid point failed on this fixture")
  best <- which(ok)[which.min(g[ok, "AIC"])]
  # The chosen settings are printed when verbose
  chosen <- regmatches(out, regexpr("Optimal LRO window factor: [0-9.]+, optimal LRO cutoff: [0-9.]+", out))
  expect_length(chosen, 1)
  nums <- as.numeric(regmatches(chosen, gregexpr("[0-9]+\\.[0-9]+", chosen))[[1]])
  expect_equal(nums, unname(g[best, c("LROwindow_factor", "LROcutoff")]), tolerance = 1e-6)
})
