#' Aspect of a DEM
#'
#' @description
#' \code{aspect} returns the direction that the surface faces: the direction of
#' steepest descent, as a compass bearing in degrees clockwise from north. A
#' surface that dips towards the east has an aspect of 90, one that dips to the
#' south 180. It is derived from the second-order accurate finite differences
#' of \code{\link{gradient_secondorder}}.
#'
#' @param dem SpatRaster
#'
#' Digital elevation model, see \code{\link{check_grid}}.
#'
#' @param classify logical, optional
#'
#' If \code{TRUE}, the aspect is classified into eight classes according to
#' Gomez-Plaza et al. (2001), as in TopoToolbox for MATLAB. The classes are
#' the sectors of 45 degrees, which start at north:
#' \tabular{lll}{
#'   Aspect (degrees) \tab Class \tab \cr
#'   0 - 45 \tab 1 \tab \cr
#'   45 - 90 \tab 3 \tab \cr
#'   90 - 135 \tab 5 \tab \cr
#'   135 - 180 \tab 7 \tab \cr
#'   180 - 225 \tab 8 \tab \cr
#'   225 - 270 \tab 6 \tab \cr
#'   270 - 315 \tab 4 \tab \cr
#'   315 - 360 \tab 2 \tab \cr
#' }
#' Default is \code{FALSE}.
#'
#' @return SpatRaster
#'
#' A single-layer grid named \code{"aspect"} with the geometry of \code{dem}.
#' Aspect is undefined where the surface is flat (both components of the
#' gradient are zero) and at cells with missing neighbors. These cells are
#' \code{NA}. In contrast, the MATLAB function returns 90 for flat cells.
#'
#' @references
#' Gomez-Plaza, A., Martinez-Mena, M., Albaladejo, J. and Castillo, V. M.
#' (2001): Factors regulating spatial distribution of soil water content in
#' small semiarid catchments. Journal of Hydrology, 253, 211-226.
#'
#' @seealso \code{\link{slope}}, \code{\link{gradient_secondorder}},
#' \code{\link{imageschs}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' A <- aspect(DEM)
#' plot(A)
#'
#' @export
aspect <- function(dem, classify = FALSE) {
  if (!(is.logical(classify) && length(classify) == 1 && !is.na(classify))) {
    stop("'classify' must be TRUE or FALSE.", call. = FALSE)
  }
  g <- gradient_secondorder(dem)
  dzdx <- terra::values(g[["dzdx"]], mat = FALSE)
  dzdy <- terra::values(g[["dzdy"]], mat = FALSE)
  asp <- (atan2(-dzdx, -dzdy) * 180 / pi) %% 360
  # A tiny negative angle becomes 360 in floating point arithmetic
  asp[!is.na(asp) & asp >= 360] <- 0
  asp[!is.na(dzdx) & dzdx == 0 & dzdy == 0] <- NA
  if (classify) {
    asp <- c(1L, 3L, 5L, 7L, 8L, 6L, 4L, 2L)[findInterval(asp, seq(0, 360, 45))]
  }
  out <- terra::rast(dem)
  terra::values(out) <- asp
  names(out) <- "aspect"
  out
}
