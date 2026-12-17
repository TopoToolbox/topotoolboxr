#' Gradient with second-order finite differences
#'
#' @description
#' \code{gradient_secondorder} computes the partial derivatives of a grid in
#' the x- and y-direction with second-order accurate finite differences:
#' central differences in the interior and one-sided differences of second
#' order at the borders. In contrast to \code{\link{gradient8}}, it returns
#' the components of the gradient and not its magnitude, which are the basis
#' of, for example, aspect and curvature.
#'
#' @param dem SpatRaster
#'
#' Digital elevation model, see \code{\link{check_grid}}.
#'
#' @return A SpatRaster with two layers: \code{dzdx} is the derivative
#' towards the east (positive if the elevation increases towards the east)
#' and \code{dzdy} the derivative towards the north. Both are in the units
#' of \code{dem} per map unit.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' g <- gradient_secondorder(DEM)
#'
#' # Slope, and aspect (the direction that the surface faces, in degrees
#' # clockwise from north)
#' slope <- sqrt(g$dzdx^2 + g$dzdy^2)
#' aspect <- (atan2(-g$dzdx, -g$dzdy) * 180 / pi) %% 360
#'
#' @export
gradient_secondorder <- function(dem) {
  dem <- check_grid(dem, "dem")
  d <- get_grid_data(dem)
  n <- length(d$z)
  res <- .C(
    "wrap_gradient_secondorder",
    p0R = single(n),
    p1R = single(n),
    demR = as.single(d$z),
    cellsizeR = as.single(d$cellsize),
    dimsR = as.integer(d$dims),
    NAOK = TRUE
  )

  out <- terra::rast(dem, nlyrs = 2)
  # The first dimension of the row-major array runs along the columns (to the
  # east), the second along the rows, which run from north to south
  terra::values(out) <- cbind(as.numeric(res$p0R), -as.numeric(res$p1R))
  names(out) <- c("dzdx", "dzdy")
  out
}
