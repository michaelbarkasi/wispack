# Synthetic cortex for testing cortical_coordinate_transform() (used by test-layer-boundaries.R and
# test-deterministic-transform.R): horizontal layer bands in each hemisphere, optionally bent by a parabola
# (curvature). The right hemisphere is drawn upside down (pial surface towards -y), as the transform flips it.
# Layer thicknesses differ between hemispheres, so the left and right floors of a layer fall in different bins.
make_synthetic_cortex <- function(mouse, thickness_left, thickness_right, n_per_unit = 40, width = 20, curvature = 0) {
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
    # Optional curvature: bend every layer by the same parabola across the patch (no random draws, so the cells
    # drawn for a given seed are the same whatever the curvature)
    out$y_coord <- out$y_coord + curvature * (out$x_coord - width / 2)^2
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
