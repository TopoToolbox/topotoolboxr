#' Random grid
#'
#' The function returns a grid with the geometry of \code{x} that is filled
#' with random uniform numbers.
#'
#' @param x \code{SpatRaster} that provides the geometry
#' @param \dots Further arguments passed to the runif function
#' @return SpatRaster
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' R <- randomize(DEM)
#' plot(R)
#' @export
randomize <- function(x, ...) {
  x <- check_grid(x, "x")
  terra::values(x) <- stats::runif(prod(dim_cr(x)), ...)
  x
}
