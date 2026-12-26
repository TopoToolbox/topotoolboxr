#' Minima imposition along a stream network
#'
#' @description
#' \code{imposemin} carves a profile so that elevations never increase in
#' downstream direction.
#'
#' @param s STREAMobj
#'
#' @param dem SpatRaster, matrix or vector
#'
#' The elevations, as a grid or as a node attribute list.
#'
#' @param minimum_slope numeric, optional
#'
#' Minimum downward gradient (positive, dimensionless) to impose. Defaults to
#' 0. A small positive value (e.g. 0.001) imposes a shallow downward slope.
#'
#' @return numeric vector
#'
#' A node attribute list with the carved elevations (single precision).
#'
#' @export
imposemin <- function(s, dem, minimum_slope = 0) {
  z <- ezgetnal(s, dem)
  d <- -node_to_node_distance(s) * minimum_slope
  .stream_traverse("wrap_traverse_down_f32_min_add", s, z, d)
}

#' Stream gradient
#'
#' @description
#' \code{stream_gradient} computes the slope of each stream node towards its
#' downstream neighbor.
#'
#' @param s STREAMobj
#'
#' @param dem SpatRaster, matrix or vector
#'
#' The elevations, as a grid or as a node attribute list.
#'
#' @param impose logical, optional
#'
#' Apply minima imposition (\code{\link{imposemin}}) first to avoid negative gradients?
#' Defaults to \code{FALSE}.
#'
#' @return numeric vector
#'
#' A node attribute list with the gradients. Outlets have a gradient of 0.
#'
#' @export
stream_gradient <- function(s, dem, impose = FALSE) {
  z <- ezgetnal(s, dem)
  if (impose) z <- imposemin(s, z)
  g <- numeric(length(s$IXgrid))
  g[s$source + 1L] <- (z[s$source + 1L] - z[s$target + 1L]) /
    node_to_node_distance(s)
  g
}

#' Normalized steepness index
#'
#' @param s STREAMobj
#'
#' @param dem SpatRaster, matrix or vector
#'
#' The elevations, as a grid or as a node attribute list.
#'
#' @param a SpatRaster, matrix or vector
#'
#' Upslope area in pixels, for example from \code{\link{flowacc}}.
#'
#' @param impose logical, optional
#'
#' Apply minima imposition first? Defaults to \code{FALSE}.
#'
#' @param theta numeric, optional
#'
#' Reference concavity. Defaults to 0.45.
#'
#' @return numeric vector
#'
#' A node attribute list with the normalized steepness index.
#'
#' @export
ksn <- function(s, dem, a, impose = FALSE, theta = 0.45) {
  z <- ezgetnal(s, dem)
  area <- ezgetnal(s, a) * s$cellsize^2
  g <- stream_gradient(s, z, impose = impose)
  g / area^(-theta)
}

#' Chi transformation
#'
#' @description
#' \code{chitransform} transforms the horizontal coordinate of a river long
#' profile by integrating drainage area in upstream direction (Perron and
#' Royden, 2013).
#'
#' @param s STREAMobj
#'
#' @param upstream_area SpatRaster, matrix or vector
#'
#' Upslope area, as a grid aligned with the STREAMobj or as a node attribute
#' list.
#'
#' @param a0 numeric, optional
#'
#' Reference area, in the same units as the (corrected) upslope area.
#' Defaults to 1e6.
#'
#' @param mn numeric, optional
#'
#' The m/n ratio (concavity). Defaults to 0.45.
#'
#' @param k SpatRaster, matrix or vector, optional
#'
#' Erosional efficiency. If supplied, \code{chitransform} returns the response
#' time of a signal that travels upstream from the outlet (assuming n = 1).
#'
#' @param correctcellsize logical, optional
#'
#' If \code{TRUE} (default), \code{upstream_area} is multiplied by the squared cell
#' size, which is required if it is given in pixels, like the output of
#' \code{\link{flowacc}}. Set to \code{FALSE} if it is already in map units.
#'
#' @return numeric vector
#'
#' A node attribute list with the transformed coordinate.
#'
#' @references
#' Perron, J. T., and Royden, L. (2013). An integral approach to bedrock river
#' profile analysis. Earth Surface Processes and Landforms, 38, 570-576.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' chi <- chitransform(S, flowacc(FD))
#' plotdz(S, DEM, distance = chi)
#'
#' @export
chitransform <- function(s, upstream_area, a0 = 1e6, mn = 0.45, k = NULL,
                         correctcellsize = TRUE) {
  a <- as.numeric(ezgetnal(s, upstream_area))
  if (correctcellsize) a <- a * s$cellsize^2
  if (!is.null(k)) {
    a <- (1 / ezgetnal(s, k)) * (1 / a)^mn
  } else {
    a <- (a0 / a)^mn
  }
  .C(
    "wrap_streamquad_trapz_f64",
    integralR = numeric(length(a)),
    integrandR = as.double(a),
    sourceR = as.integer(s$source),
    targetR = as.integer(s$target),
    weightR = as.single(node_to_node_distance(s)),
    edge_countR = as.integer(length(s$source)),
    NAOK = TRUE
  )$integralR
}

#' Set the base level of stream elevations to zero
#'
#' @description
#' \code{zerobaselevel} returns the elevations of the nodes of a stream
#' network relative to the elevation of the outlet of the network that each
#' node drains to. All outlets then have the elevation zero.
#'
#' @param s STREAMobj
#'
#' @param z SpatRaster, matrix or vector
#'
#' Elevations, as a grid aligned with the STREAMobj (the DEM) or as a node
#' attribute list.
#'
#' @return numeric vector
#'
#' A node attribute list of the elevations relative to the outlet. The
#' attribute \code{base} is a node attribute list with the elevation of the
#' outlet at each node, so that \code{z0 + attr(z0, "base")} gives the input
#' again. In MATLAB, this is the second output.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' S <- STREAMobj(FLOWobj(DEM), threshold = 1000)
#' z0 <- zerobaselevel(S, DEM)
#' plotdz(S, z0, dunit = "km")
#'
#' @seealso \code{\link{plotdz}}, \code{\link{chitransform}}
#'
#' @export
zerobaselevel <- function(s, z) {
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  z <- as.numeric(ezgetnal(s, z))
  base <- z
  if (length(s$source) > 0) {
    # every node takes the value of the node downstream, so that all nodes
    # end up with the value of their outlet
    base <- .C(
      "wrap_propagatevaluesupstream_f64",
      dataR = as.double(z),
      sourceR = as.integer(s$source),
      targetR = as.integer(s$target),
      edge_countR = as.integer(length(s$source)),
      NAOK = TRUE
    )$dataR
  }
  z0 <- z - base
  attr(z0, "base") <- base
  z0
}
