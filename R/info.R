#' Print key variables and statistics of a grid
#'
#' @description
#' `info` retrieves metadata of a grid and computes key statistics, e.g.
#' mean, standard deviation, ...
#'
#' @param grid SpatRaster
#' @param na.rm logical
#'
#' If TRUE \code{NA} values are removed before the result is computed
#'
#' @param show_crs logical
#'
#' If TRUE the coordinate reference system is displayed as well.
#'
#' @return \code{NULL}, invisibly. The information is printed.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' info(srtm_bigtujunga30m_utm11)
#'
#' @export
info <- function(grid, na.rm = FALSE, show_crs = FALSE) {
  grid <- check_grid(grid)
  gd <- get_grid_data(grid)
  cat("Name:", terra::names(grid), "\n")
  dims <- dim(grid)
  cat("Rows:", dims[1], "\n")
  cat("Cols:", dims[2], "\n")
  cat("Cellsize:", gd$cellsize, "\n")
  cat("Extent:", paste(as.vector(terra::ext(grid)), collapse = " "),
      "(xmin, xmax, ymin, ymax)\n")
  cat("Z values:\n")
  Z <- gd$z
  q <- stats::quantile(Z, probs = c(0.25, 0.5, 0.75), na.rm = na.rm)
  cat("- Mean:", base::mean(Z, na.rm = na.rm), "\n")
  cat("- Sd:", stats::sd(Z, na.rm = na.rm), "\n")
  cat("- Minimum:", base::min(Z, na.rm = na.rm), "\n")
  cat("- 1st Qu.:", q[1], "\n")
  cat("- Median:", q[2], "\n")
  cat("- 3rd Qu.:", q[3], "\n")
  cat("- Maximum:", base::max(Z, na.rm = na.rm), "\n")
  if (show_crs) cat("CRS:", terra::crs(grid), "\n")
  invisible(NULL)
}
