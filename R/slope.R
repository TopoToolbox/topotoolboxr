#' Slope of a DEM
#'
#' @description
#' \code{slope} computes the slope of a digital elevation model, the
#' magnitude of its gradient, from the second-order accurate finite differences
#' of \code{\link{gradient_secondorder}}. In contrast to \code{\link{gradient8}},
#' which returns the steepest downward gradient to one of the eight neighbors,
#' it is the slope of the surface at the cell, regardless of its direction.
#'
#' @param dem SpatRaster
#'
#' Digital elevation model, see \code{\link{check_grid}}.
#'
#' @param unit character, optional
#'
#' Unit of the slope. One of
#' \itemize{
#'   \item \code{"tangent"} (default): rise over run,
#'   \item \code{"degree"}: the slope angle in degrees,
#'   \item \code{"radian"}: the slope angle in radians,
#'   \item \code{"percent"}: 100 times the tangent,
#'   \item \code{"sine"}: the sine of the slope angle.
#' }
#'
#' @return SpatRaster
#'
#' A single-layer grid named \code{"slope"} with the geometry of \code{dem}.
#' Cells with missing neighbors are \code{NA}.
#'
#' @seealso \code{\link{aspect}}, \code{\link{gradient8}},
#' \code{\link{gradient_secondorder}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' S <- slope(DEM, "degree")
#' plot(S)
#'
#' @export
slope <- function(dem, unit = c("tangent", "degree", "radian", "percent",
                                "sine")) {
  unit <- match.arg(unit)
  g <- gradient_secondorder(dem)
  s <- sqrt(terra::values(g[["dzdx"]], mat = FALSE)^2 +
              terra::values(g[["dzdy"]], mat = FALSE)^2)
  s <- switch(unit,
              tangent = s,
              degree = atan(s) * 180 / pi,
              radian = atan(s),
              percent = s * 100,
              sine = s / sqrt(1 + s^2))
  out <- terra::rast(dem)
  terra::values(out) <- s
  names(out) <- "slope"
  out
}
