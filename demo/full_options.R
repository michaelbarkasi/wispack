
# Set for debugging (if needed): Sys.setenv(CXXFLAGS="-fsanitize=address -g -O1")
# ... in external terminal: cd to working directory, run "scratch.R"

# Clear project
rm(list = ls())

# Set random seed for reproducibility
# ... R only. C++ seed set in its code
ran.seed <- 123
set.seed(ran.seed)

# Load wispack
library(wispack)

# Set bootstrap chunk size
sys_name <- Sys.info()["sysname"]
if (sys_name == "Darwin" || sys_name == "Linux") {
  bs_chunksize <- 10
} else {
  bs_chunksize <- 0
}

# Load demo data
# ... from horizontal (axial) slice of mouse cortex, primary somatosensory cortex (L1 removed)
# ... Already in laminar coordinates: preprocessed in June 2025 with an earlier version of the
# ... coordinate transform (before v2.7.0 changed cortical_coordinate_transform), not rerun here
data_path <- system.file(
    "extdata", 
    "S1_laminar_countdata_demo.csv.gz", 
    package = "wispack"
  )
countdata <- read.csv(data_path)
# ... Manual load: countdata <- read.csv("S1_laminar_countdata_demo.csv.gz")
# ... Note on spatial coordinates: 
#  y-axes: laminar, 0 is bottom of L6b, 100 is top of L2/3
#  x-axes: columnar, 0 is most posterior, 100 is most anterior

# Grab cortical layer boundaries, gotten from CCFv3 registration
# ... Not used to fit model; used only for comparison
# ... Numbers represent the lower boundary of each layer, in bins
# ... Higher numbers closer to cortical surface
# ... Bin numbers were computed with the same earlier version of the coordinate transform
boundary_path <- system.file(
    "extdata", 
    "S1_layer_boundary_bins.csv", 
    package = "wispack"
  )
layer.boundary.bins <- read.csv(boundary_path)
# ... Manual load: layer.boundary.bins <- read.csv("layer_boundary_bins.csv")

# Define fixed effects to test
fixed.effect.names <- c("hemisphere", "age")

# Define variables in the dataframe for the model
data.variables <- list(
    count        = "count",
    bin          = "bin", 
    context      = "context", 
    species      = "gene",
    ran          = "mouse",
    timeseries   = NULL,
    fixedeffects = fixed.effect.names
  )

# Model settings 
# ... all settings shown here are defaults
model.settings <- list(
    buffer_factor                  = 0.05,      # buffer factor for minimum distance between t-points
    ctol                           = 1e-6,      # convergence tolerance
    max_penalty_at_distance_factor = 0.01,      # maximum penalty at distance from parameter bounds
    LRO_grid_search                = "AIC",     # Cost metric (AIC or BIC) to use for grid search to find initial LROcp parameters; any other character string will skip grid search
    LROcutoff                      = 2.0,       # cutoff for LROcp, a multiple of standard deviation
    LROwindow_factor               = 1.25,      # controls size of window used in LROcp algorithm (window = LROwindow_factor * bin_num * buffer_factor)
    rise_threshold_factor          = 0.8,       # amount of detected rise as fraction of total required to end run
    max_evals                      = 1000,      # maximum number of evaluations for optimization
    rng_seed                       = 42,        # seed for random number generator
    warp_precision                 = 1e-7,      # decimal precision to retain when selecting really big number as pseudo infinity for unbound warping
    round_none                     = TRUE,      # round extrapoloted counts for "none" (no random effect) to nearest integer? 
    trtKO                          = c("none"), # list of effect names to remove from the model, e.g., model without the Factor1 x Factor2 interaction
    max_bin                        = 0.0        # Largest bin number; if left zero, will infer from count data
  )

# Setting suggestions: 
# - Recommend turning settings on data for which you have strong priors. 
# - If bootstraps not fitting due to falling off boundary (very high boundary penalty and few iterations), 
#    increase max_penalty_at_distance_factor from 0.01 to 0.1 or 1.0, so the gradient descent algorithm has 
#    more information about the boundary edge. 
# - Adjusting the LROcutoff is another way of controlling how the model finds rate transitions. Higher values 
#    mean fewer detected transitions. 

# Settings for MCMC walk
# ... all settings shown here are defaults
MCMC.settings <- list(
    MCMC.burnin          = 1e2,
    MCMC.steps           = 1e3,
    MCMC.step.size       = 0.5,
    MCMC.prior           = 1.0, 
    MCMC.neighbor.filter = 1
  )

# Settings for plotting (each of these can also be given to plot() later, under the same name, to change a single plot)
plot.settings <- list(
  print.plots             = TRUE,
  dim.boundaries          = colMeans(layer.boundary.bins), 
  log.scale               = FALSE,
  splitting_factor        = c(),
  CI_style                = TRUE,
  splitting_factor_colors = c(120, 240), # hues of the two levels of the splitting factor
  colors                  = NULL,        # e.g., list(treatment = c(ref = "black"), boundary = "gray50")
  plot_title              = NULL,        # NULL keeps the built-in titles and axis labels
  x_label                 = NULL,
  y_label                 = NULL,
  y.lim                   = NULL,        # NULL for automatic y-axis limits on rate-count plots
  label_size              = NA,          # NA: boundary labels follow axis_size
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

# Fit model
laminar.model <- wisp(
    count.data               = countdata,
    variables                = data.variables,
    fit_only                 = FALSE,
    use.median               = FALSE,
    bootstraps.num           = 0,
    converged.resamples.only = TRUE,
    max.fork                 = bs_chunksize,
    verbose                  = TRUE,
    model.settings           = model.settings,
    MCMC.settings            = MCMC.settings,
    plot.settings            = plot.settings,
    ran.seed                 = 1234
  )

# Demo plots showing anatomy of a wisp
demo_sigmoid_plots()
demo_warp_plots() 