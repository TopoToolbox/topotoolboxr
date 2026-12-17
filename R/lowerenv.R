#' Lower envelope of a channel profile
#'
#' @description
#' \code{lowerenv} returns the lower convex envelope of the longitudinal
#' profiles of a stream network, that is, the lowest elevation profile that
#' is convex along every flow path and nowhere above the observed elevations.
#' Knickpoints can be specified: the envelope is allowed to be non-convex at
#' these nodes.
#'
#' @param s STREAMobj
#'
#' @param dem node attribute list, SpatRaster or vector
#'
#' Elevations, see \code{\link{ezgetnal}}. The elevations should decrease in
#' downstream direction. Preprocess them with \code{\link{imposemin}}.
#' Otherwise the returned elevations may not decrease downstream.
#'
#' @param knickpoints logical node attribute list or integer vector, optional
#'
#' The nodes that are knickpoints. A logical vector or grid marks them
#' directly, a numeric vector contains their node indices.
#'
#' @return numeric vector with the elevation of the envelope for each node
#' of the network.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- klargestconncomps(STREAMobj(FD, threshold = 1000))
#' S <- trunk(S)
#' z <- imposemin(S, DEM)
#' ze <- lowerenv(S, z)
#' plotdz(S, z)
#' plotdz(S, ze, add = TRUE, col = "red")
#'
#' @export
lowerenv <- function(s, dem, knickpoints = NULL) {
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  nn <- length(s$IXgrid)
  z <- as.numeric(ezgetnal(s, dem))
  if (anyNA(z)) {
    stop("'dem' must not contain missing values at the nodes.", call. = FALSE)
  }

  kn <- rep(FALSE, nn)
  if (!is.null(knickpoints)) {
    if (is.logical(knickpoints) || inherits(knickpoints, "SpatRaster") ||
          is.matrix(knickpoints)) {
      kn <- as.logical(ezgetnal(s, knickpoints))
      kn[is.na(kn)] <- FALSE
    } else if (is.numeric(knickpoints) && !anyNA(knickpoints) &&
                 all(knickpoints == round(knickpoints)) &&
                 all(knickpoints >= 1 & knickpoints <= nn)) {
      kn[knickpoints] <- TRUE
    } else {
      stop("'knickpoints' must be logical or the indices of nodes (between ",
           "1 and ", nn, ").", call. = FALSE)
    }
  }

  d <- stream_distance(s, "from_outlet")
  res <- .C(
    "wrap_lowerenv",
    elevationR = as.single(z),
    knickpointsR = as.integer(kn),
    distanceR = as.single(d),
    sourceR = as.integer(s$source),
    targetR = as.integer(s$target),
    edge_countR = as.integer(length(s$source)),
    node_countR = as.integer(nn),
    NAOK = TRUE
  )
  as.numeric(res$elevationR)
}
