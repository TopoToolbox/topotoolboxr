#' Perform logical AND operation with two or more grids
#'
#' The function performs a logical AND operation with all values of the input
#' grids. It is a convenience for combining several conditions;
#' \code{a & b} works as well for two grids.
#'
#' @param ... \code{SpatRaster} grids to be combined. They must have the same
#' geometry.
#' @return \code{SpatRaster} with logical values
#' @examples
#' ## Load example data set
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' ## Test which values of both conditions are TRUE
#' DEM_and <- and(DEM > 0, DEM - 500 > 0)
#' plot(DEM_and)
#' ## Perform operation on three data sets
#' DEM_and <- and(DEM > 0, DEM - 500 > 0, DEM - 1000 > 0)
#' plot(DEM_and)
#' @author Michael Dietze, Wolfgang Schwanghart
#' @export
and <- function(...) {
  dots <- list(...)
  if (length(dots) < 2) {
    stop("Less than two objects present!", call. = FALSE)
  }
  if (!all(vapply(dots, inherits, logical(1), "SpatRaster"))) {
    stop("At least one object is not a SpatRaster!", call. = FALSE)
  }
  Reduce(`&`, dots)
}
