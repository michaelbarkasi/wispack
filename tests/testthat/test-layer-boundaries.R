# Layer boundaries from cortical_coordinate_transform(): each layer's floor (lowest y bin), averaged over the left
# and right hemispheres. Up to 2.6.5 the average was written mean(minL, minR), which passes minR as mean()'s `trim`
# argument and so returned the left hemisphere's floor alone.

test_that(".layer_boundary_bins averages the left and right floors", {
  y   <- c(10, 12, 14, 20, 21)
  lay <- c("L4", "L4", "L4", "L4", "L4")
  hem <- c("left", "left", "right", "right", "right")
  expect_equal(wispack:::.layer_boundary_bins(y, lay, hem, "L4"), 12)
})

test_that(".layer_boundary_bins rounds the average with R's round-half-to-even", {
  # floors 10 and 13 -> 11.5 -> 12; floors 10 and 11 -> 10.5 -> 10
  expect_equal(wispack:::.layer_boundary_bins(c(10, 13), c("L4", "L4"), c("left", "right"), "L4"), 12)
  expect_equal(wispack:::.layer_boundary_bins(c(10, 11), c("L4", "L4"), c("left", "right"), "L4"), 10)
})

test_that(".layer_boundary_bins uses the one hemisphere that has the layer, without warning", {
  y   <- c(5, 9, 30, 31)
  lay <- c("L5", "L5", "L23", "L23")
  hem <- c("left", "left", "right", "right")
  expect_no_warning(out <- wispack:::.layer_boundary_bins(y, lay, hem, c("L23", "L5")))
  expect_equal(out, c(30, 5))
})

test_that(".layer_boundary_bins returns NA for a layer in neither hemisphere, without warning", {
  y   <- c(5, 9, 2)
  lay <- c("L5", "L5", "L6a")
  hem <- c("left", "right", "notROI")
  expect_no_warning(out <- wispack:::.layer_boundary_bins(y, lay, hem, c("L1", "L5", "L6a")))
  expect_equal(out, c(NA, 7, NA))
})

test_that(".layer_boundary_bins ignores cells outside the two hemispheres and missing values", {
  y   <- c(0, 1, 8, 10, NA, 12, NA)
  lay <- factor(c("L4", "L4", "L4", "L4", "L4", "L4", NA))
  hem <- factor(c("notROI", NA, "left", "left", "right", "right", "right"))
  expect_equal(wispack:::.layer_boundary_bins(y, lay, hem, "L4"), 10)
})

# Synthetic cortex for cortical_coordinate_transform(): flat, horizontal layer bands in each hemisphere. The right
# hemisphere is drawn upside down (pial surface towards -y), as the transform flips it. Layer thicknesses differ
# between hemispheres, so the left and right floors of a layer fall in different bins.
make_synthetic_cortex <- function(mouse, thickness_left, thickness_right, n_per_unit = 40, width = 20) {
  one_hemisphere <- function(thickness, hemisphere) {
    if (length(thickness) == 0) return(NULL)
    tops   <- cumsum(rev(thickness))            # deepest layer last in `thickness`, first in the stack
    floors <- tops - rev(thickness)
    names(floors) <- rev(names(thickness))
    out <- lapply(names(floors), function(layer_name) {
      n <- ceiling(n_per_unit * thickness[[layer_name]])
      y <- runif(n, floors[[layer_name]], floors[[layer_name]] + thickness[[layer_name]])
      data.frame(x_coord = runif(n, 0, width), y_coord = y, layer = layer_name)
    })
    out <- do.call(rbind, out)
    if (hemisphere == "right") {
      out$y_coord <- -out$y_coord
      out$x_coord <- out$x_coord + 3 * width
    }
    out$hemisphere <- hemisphere
    out
  }
  df <- rbind(one_hemisphere(thickness_left, "left"), one_hemisphere(thickness_right, "right"))
  df$mouse <- mouse
  df
}

test_that("cortical_coordinate_transform averages layer boundaries over both hemispheres", {
  skip_if_not_installed("scales")
  set.seed(20261211)

  # Thicknesses, ordered from pial surface down. Mouse 1: L1 only on the right, and the right hemisphere's deep
  # layers are thicker. Mouse 2: no L1 in either hemisphere.
  m1 <- make_synthetic_cortex(
    mouse           = 1,
    thickness_left  = c(L23 = 3, L4 = 2, L5 = 3, L6a = 2, L6b = 1),
    thickness_right = c(L1 = 1, L23 = 3, L4 = 2, L5 = 5, L6a = 4, L6b = 1)
  )
  m2 <- make_synthetic_cortex(
    mouse           = 2,
    thickness_left  = c(L23 = 3, L4 = 2, L5 = 4, L6a = 2, L6b = 1),
    thickness_right = c(L23 = 3, L4 = 2, L5 = 3, L6a = 3, L6b = 1)
  )
  # A few cells outside both hemispheres, which must not count
  stray <- data.frame(x_coord = c(1, 2), y_coord = c(1, 2), layer = "L23", hemisphere = "notROI", mouse = 1)
  df <- rbind(m1, m2, stray)
  df$layer      <- factor(df$layer, levels = c("L1", "L23", "L4", "L5", "L6a", "L6b"))
  df$hemisphere <- factor(df$hemisphere, levels = c("left", "right", "notROI"))
  df$trscrpt_gene_symb <- "Gene1"               # marks the data as MERFISH-formatted (not Allen)
  slice_plot <- ggplot2::ggplot()
  count_data <- list(count_data = df, slice_plots = list(slice_plot1 = slice_plot, slice_plot2 = slice_plot))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(
    utils::capture.output(
      res <- cortical_coordinate_transform(count_data, total_bins = 50, verbose = FALSE)
    )
  )

  layer_names <- c("L1", "L23", "L4", "L5", "L6a", "L6b")
  out <- res$df
  floor_of <- function(mouse, hemisphere, layer_name) {
    bins <- out$y_bins[out$mouse == mouse & out$hemisphere == hemisphere & out$layer == layer_name]
    if (length(bins) == 0) NA_real_ else min(bins)
  }
  for (mouse in 1:2) {
    left  <- vapply(layer_names, function(l) floor_of(mouse, "left", l),  numeric(1))
    right <- vapply(layer_names, function(l) floor_of(mouse, "right", l), numeric(1))
    expected <- vapply(seq_along(layer_names), function(i) {
      f <- c(left[[i]], right[[i]])
      f <- f[!is.na(f)]
      if (length(f) == 0) NA_real_ else round(mean(f), 0)
    }, numeric(1))
    expected[length(layer_names)] <- 0          # L6b floor is zero by definition
    expect_equal(unname(res$layer.boundary.bins[mouse, ]), expected, label = paste("boundaries of mouse", mouse))

    # The synthetic data must actually separate the two hemispheres' floors, or this test would not detect the bug
    expect_true(any(left[2:5] != right[2:5]), label = paste("left and right floors differ in mouse", mouse))
  }

  # Mouse 1: L1 exists only in the right hemisphere, so its boundary is the right hemisphere's floor
  expect_equal(unname(res$layer.boundary.bins[1, 1]), floor_of(1, "right", "L1"))
  # Mouse 2: L1 exists in neither hemisphere
  expect_true(is.na(res$layer.boundary.bins[2, 1]))
})
