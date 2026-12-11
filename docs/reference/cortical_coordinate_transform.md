# Function to transform coordinates for each mouse and extract layer boundary estimates

This function transforms the raw x,y coordinates of cells into laminar
(y) and columnar (x) coordinates, bins the data, and estimates layer
boundaries for each mouse in the dataset. It generates plots to
visualize the transformation process and can optionally save these
plots. This function was written for "in house" use by Michael Barkasi,
and was not intended for general use. You can try it, but it may not
work for your data and isn't documented in a user-friendly way.

## Usage

``` r
cortical_coordinate_transform(
  count_data,
  total_bins,
  keep_plots = FALSE,
  L1_removed = TRUE,
  nat_left = FALSE,
  nat_right = FALSE,
  leveling_layer = "L4",
  verbose = TRUE,
  boundary_quantile = 0.02
)
```

## Arguments

- count_data:

  A list containing the count data and slice plots for each mouse, as
  produced by the `make_count_data` or `make_count_data_csv` functions

- total_bins:

  Number of bins into which to divide the spatial axes, e.g., 100

- keep_plots:

  Logical, whether to keep the generated plots in the output (default is
  FALSE)

- L1_removed:

  Logical, whether the data in count_data has L1 removed (default is
  TRUE)

- nat_left:

  Logical, setting used based on manual visual checks to ensure
  consistent orientation, causes angle and coordinate sign flips in
  layer leveling (default is FALSE)

- nat_right:

  Logical, setting used based on manual visual checks to ensure
  consistent orientation, causes angle and coordinate sign flips in
  layer leveling (default is FALSE)

- leveling_layer:

  Character string, the layer to use when leveling tissue patch in
  coordinate transformation (default is "L4")

- verbose:

  Logical, whether to print progress messages (default is TRUE)

- boundary_quantile:

  Number in \[0, 0.5), the quantile of a layer's laminar bins taken as
  its floor when estimating layer boundaries (default 0.02). A small
  positive value keeps a few stray cells from moving a boundary; 0 gives
  the layer's lowest bin, the definition used up to version 2.6.6.

## Value

A list containing the transformed count data (`df`), layer boundary
estimates (`layer.boundary.bins`), and optionally the generated plots
(`plots`). `layer.boundary.bins` is a matrix with one row per mouse and
one column per layer (L1, L23, L4, L5, L6a, L6b). Each entry is the
floor of that layer (the `boundary_quantile` quantile of its bins on the
laminar axis), found separately in the left and right hemispheres and
averaged over the two, rounded to a whole bin. A layer present in only
one hemisphere takes that hemisphere's floor, and a layer present in
neither is `NA`. The floor of L6b is 0 by definition.

## Details

The transform is deterministic and done mouse by mouse: a mouse's bins
depend only on its own cells, not on the random seed, the order of the
mice, or which other mice are in `count_data`. Each hemisphere's laminar
curve is flattened by a robust fit (medians of equal-count bins of the
leveling layer's cells along the columnar axis, fitted with a quadratic)
rather than, as up to 2.6.6, an `nls` fit to a random half of the
layer's cells. Transformed coordinates are rounded to six decimal places
before binning, so that last-digit floating-point differences between
machines cannot move cells across bin edges. Plots are thinned
deterministically, and the function neither uses nor changes the random
state.

## Examples

``` r
if (FALSE) { # \dontrun{
# Not runnable on synthetic data: this expects the specific nested
# count_data/slice_plots structure produced by make_count_data() or
# make_count_data_csv() from real cortical MERFISH data, with real layer
# and hemisphere geometry to align on.
md <- make_count_data("path/to/hdf5/files")
transformed <- cortical_coordinate_transform(md, total_bins = 100)
str(transformed$df)
} # }
```
