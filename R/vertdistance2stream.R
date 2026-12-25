#' Height above nearest drainage
#'
#' @description
#' \code{vertdistance2stream} calculates for each cell of a DEM its height
#' above the nearest stream cell along the flow path (HAND, height above
#' nearest drainage).
#'
#' @param fd FLOWobj
#'
#' The flow network, a D8 or a D-infinity FLOWobj. It should be derived from a
#' DEM without sinks (or from \code{dem}, if \code{FLOWobj} was used on a
#' filled one), so that the cells are never lower than the stream that they
#' drain to.
#'
#' @param s STREAMobj
#'
#' A stream network on the grid of \code{fd}.
#'
#' @param dem SpatRaster
#'
#' The elevation, aligned with \code{fd}.
#'
#' @return SpatRaster
#'
#' A single-layer grid named \code{"hand"} with the geometry of \code{fd}.
#' The stream cells are zero. Cells that do not drain to the stream network,
#' for example small catchments along the edges of the DEM, and cells where the
#' elevation is missing are \code{NA}. (MATLAB returns \code{Inf} for cells
#' that do not drain to the network.)
#'
#' @details
#' The value of a cell is its elevation minus the elevation of the stream
#' node that it drains to, see \code{\link{mapfromnal}}. With a D-infinity
#' FLOWobj, the elevation of the stream is the average of the nodes that the
#' flow reaches, weighted by the flow fractions. This is a fuzzy version of
#' HAND, as \code{fHAND} in MATLAB TopoToolbox. The average is computed in
#' single precision, so the values are accurate to about a millimeter for
#' elevations of a few thousand meters.
#'
#' @seealso \code{\link{mapfromnal}}, \code{\link{flowdistance}},
#' \code{\link{STREAMobj}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' H <- vertdistance2stream(FD, S, DEM)
#' imageschs(DEM, H, col = "viridis", clim = c(0, 100))
#' plot(S, add = TRUE)
#'
#' @aliases HAND
#' @export
vertdistance2stream <- function(fd, s, dem) {
  if (!inherits(fd, "FLOWobj")) {
    stop("'fd' must be a FLOWobj.", call. = FALSE)
  }
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  if (!inherits(dem, "SpatRaster")) {
    stop("'dem' must be a SpatRaster.", call. = FALSE)
  }
  if (!validatealignment(fd$raster, dem)) {
    stop("'dem' is not on the same grid as 'fd'.", call. = FALSE)
  }
  z <- get_grid_data(dem)$z
  # elevation of the stream, relative to its mean, to keep single precision
  # for the weighted averages accurate
  zs <- z[s$IXgrid]
  m <- mean(zs, na.rm = TRUE)
  stream_z <- mapfromnal(fd, s, zs - m)
  out <- terra::rast(stream_z)
  terra::values(out) <- as.numeric(z) - m -
    terra::values(stream_z, mat = FALSE)
  names(out) <- "hand"
  out
}
