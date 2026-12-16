#' Aggregate a grid or point data to the geometry of a grid
#'
#' @description
#' \code{aggregate_grid} resamples a grid, or point data, to the extent and
#' resolution of a coarser target grid. By default the mean of the values in
#' each target cell is calculated, but other summary functions can be used,
#' too. Point data can be supplied as coordinates (and attributes), which is
#' particularly useful if the point density per cell is greater than one.
#'
#' Exactly one of \code{grid1}, \code{xy} and \code{xyz} must be supplied.
#'
#' @param grid2 SpatRaster
#'
#' The target grid whose extent, resolution and coordinate reference system
#' the result will have. It does not need to have values.
#'
#' @param grid1 SpatRaster, optional
#'
#' The grid that will be aggregated. Its cells are treated as points at their
#' centers.
#'
#' @param xy data.frame or matrix, optional
#'
#' x and y coordinates of irregularly spaced points, in the coordinate
#' reference system of \code{grid2}. The result is 1 in cells that contain at
#' least one point and 0 elsewhere.
#'
#' @param xyz data.frame or matrix, optional
#'
#' x, y and z coordinates of irregularly spaced points, in the coordinate
#' reference system of \code{grid2}. The result holds the summarized z values
#' of the points in each cell, and \code{NA} in cells without points.
#'
#' @param aggfun character, optional
#'
#' Name of the function that is used to summarize the values in each cell.
#' One of \code{"mean"} (default), \code{"median"}, \code{"sd"}, \code{"min"},
#' \code{"max"}, \code{"sum"}, \code{"first"}, \code{"last"} or
#' \code{"count"}.
#'
#' @return SpatRaster
#'
#' The aggregated grid with the geometry of \code{grid2}.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#'
#' # A coarse grid (1 km) with the same extent and CRS as the DEM
#' coarse <- terra::rast(terra::ext(DEM), resolution = 1000,
#'                       crs = terra::crs(DEM))
#'
#' # Aggregate the DEM to the coarse grid
#' DEM1000 <- aggregate_grid(coarse, grid1 = DEM)
#' plot(DEM1000)
#'
#' # Aggregate 1000 random points to the coarse grid
#' e <- as.vector(terra::ext(DEM))
#' pts <- data.frame(x = runif(1000, e[1], e[2]),
#'                   y = runif(1000, e[3], e[4]),
#'                   z = rnorm(1000))
#' P <- aggregate_grid(coarse, xyz = pts)
#' plot(P)
#'
#' @author Michael Dietze, Wolfgang Schwanghart
#'
#' @export
aggregate_grid <- function(grid2, grid1 = NULL, xy = NULL, xyz = NULL,
                           aggfun = "mean") {
  if (!inherits(grid2, "SpatRaster")) {
    stop("'grid2' must be a SpatRaster.", call. = FALSE)
  }
  n_given <- sum(!is.null(grid1), !is.null(xy), !is.null(xyz))
  if (n_given != 1) {
    stop("Exactly one of 'grid1', 'xy' and 'xyz' must be supplied.",
         call. = FALSE)
  }

  background <- NA
  if (!is.null(grid1)) {
    if (!inherits(grid1, "SpatRaster")) {
      stop("'grid1' must be a SpatRaster.", call. = FALSE)
    }
    cells <- terra::as.data.frame(grid1, xy = TRUE, na.rm = TRUE)
    pts <- terra::vect(as.matrix(cells[, 1:2]), type = "points",
                       crs = terra::crs(grid1))
    pts$z <- cells[[3]]
    if (nzchar(terra::crs(grid1)) && nzchar(terra::crs(grid2)) &&
          !terra::same.crs(grid1, grid2)) {
      pts <- terra::project(pts, terra::crs(grid2))
    }
  } else {
    if (!is.null(xy)) {
      coords <- as.matrix(xy)
      z <- rep(1, nrow(coords))
      background <- 0
      aggfun <- "max"
    } else {
      coords <- as.matrix(xyz)
      if (ncol(coords) < 3) {
        stop("'xyz' must have three columns: x, y and z.", call. = FALSE)
      }
      z <- coords[, 3]
    }
    pts <- terra::vect(coords[, 1:2, drop = FALSE], type = "points",
                       crs = terra::crs(grid2))
    pts$z <- z
  }
  out <- terra::rasterize(pts, grid2, field = "z", fun = aggfun,
                          background = background)
  names(out) <- ""
  out
}
