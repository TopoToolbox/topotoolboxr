#' Snap locations to the nearest stream location
#'
#' @description
#' \code{snap2stream} moves locations, such as GPS waypoints or sampling
#' sites, to the nearest node of a stream network. This corrects positions
#' that are slightly off because of GPS errors or digitization inaccuracies.
#'
#' By default, the nearest node is the node with the smallest Euclidean
#' distance. Since this can snap to the wrong stream (a tributary instead of
#' the trunk river), the snapping can be constrained in three ways: to a type
#' of network features (\code{snapto}), by the upslope areas of the locations
#' (\code{nalarea} and \code{pointarea}), or by moving the locations along the
#' flow network (\code{alongflow}).
#'
#' @param s STREAMobj
#'
#' @param xy matrix, data.frame or SpatVector
#'
#' The locations. A matrix or data.frame with two columns (x and y) is
#' assumed to be in the coordinate system of \code{s}. A \code{SpatVector} of
#' points with a coordinate reference system that differs from the one of
#' \code{s} is reprojected. Geographic coordinates can be supplied as, for
#' example, \code{terra::vect(cbind(lon, lat), crs = "EPSG:4326")}.
#'
#' @param snapto character, optional
#'
#' Restricts the snapping to a type of network feature: \code{"all"}
#' (default), \code{"confluence"}, \code{"outlet"} or \code{"channelhead"}.
#' Other restrictions can be made by subsetting the network first, see
#' \code{\link{subgraph}}.
#'
#' @param maxdist numeric, optional
#'
#' The maximum snapping distance, in the units of the grid. Locations that
#' are farther away from the network are not snapped. Defaults to
#' \code{Inf}.
#'
#' @param alongflow FLOWobj, optional
#'
#' If supplied, locations are moved along the flow network to the first
#' network node on their flow path, and \code{distance} is the flow distance
#' (see \code{\link{flowdistance}}). Locations outside of the grid or that
#' drain to no node of the network are not snapped. Cannot be combined with
#' \code{nalarea} and \code{pointarea}.
#'
#' @param nalarea node attribute list, optional
#'
#' Upslope area of each node of the network, in the units of the grid squared
#' (for example m^2), as accepted by \code{\link{ezgetnal}}, such as
#' \code{flowacc(FD) * terra::res(DEM)[1]^2}. Requires \code{pointarea} and a
#' finite \code{maxdist}. Each location is then snapped to the node within
#' \code{maxdist} that minimizes the snapping distance plus the square root
#' of the absolute difference between the two areas.
#'
#' @param pointarea numeric, optional
#'
#' Upslope area of each location, in the same unit as \code{nalarea}.
#'
#' @param outformat character, optional
#'
#' \code{"data.frame"} (default) or \code{"SpatVector"}. The latter returns
#' the snapped locations as points, with the other columns as attributes.
#' Locations that were not snapped are left out.
#'
#' @param plot logical, optional
#'
#' Plot the network, the original and the snapped locations, and the lines
#' between them? Defaults to \code{FALSE}.
#'
#' @return A data.frame with one row per location, in the order of the input:
#' \describe{
#'   \item{\code{id}}{row number of the input location}
#'   \item{\code{x}, \code{y}}{coordinates of the snapped location}
#'   \item{\code{cell}}{cell number of the snapped location in the grid that
#'     the network was derived from (the same numbering as the \code{IXgrid}
#'     of the STREAMobj)}
#'   \item{\code{node}}{index of the snapped node in the STREAMobj}
#'   \item{\code{distance}}{distance between the original and the snapped
#'     location (flow distance if \code{alongflow} is used)}
#'   \item{\code{inrange}}{\code{TRUE} if the location was snapped}
#'   \item{\code{x_orig}, \code{y_orig}}{the original coordinates, in the
#'     coordinate system of \code{s}}
#' }
#' \code{x}, \code{y}, \code{cell} and \code{node} are \code{NA} for
#' locations that were not snapped.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#'
#' # Twenty random locations
#' set.seed(1)
#' xy <- terra::xyFromCell(DEM, sample(terra::ncell(DEM), 20))
#'
#' # Nearest node
#' snapped <- snap2stream(S, xy, plot = TRUE)
#' head(snapped)
#'
#' # Only locations within 1000 m, snapped to confluences
#' snap2stream(S, xy, snapto = "confluence", maxdist = 1000)
#'
#' # Move the locations downstream along the flow paths
#' snap2stream(S, xy, alongflow = FD)
#'
#' @export
snap2stream <- function(s, xy, snapto = "all", maxdist = Inf,
                        alongflow = NULL, nalarea = NULL, pointarea = NULL,
                        outformat = "data.frame", plot = FALSE) {
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  snaptos <- c("all", "confluence", "outlet", "channelhead")
  if (!(is.character(snapto) && length(snapto) == 1 &&
          !is.na(pmatch(snapto, snaptos)))) {
    stop("'snapto' must be one of ", paste0("'", snaptos, "'", collapse = ", "),
         ".", call. = FALSE)
  }
  snapto <- snaptos[pmatch(snapto, snaptos)]
  if (!(is.numeric(maxdist) && length(maxdist) == 1 && !is.na(maxdist) &&
          maxdist > 0)) {
    stop("'maxdist' must be a single positive number.", call. = FALSE)
  }
  if (!(is.character(outformat) && length(outformat) == 1 &&
          outformat %in% c("data.frame", "SpatVector"))) {
    stop("'outformat' must be 'data.frame' or 'SpatVector'.", call. = FALSE)
  }
  pts <- .snap_points(s, xy)
  n <- nrow(pts)

  use_area <- !is.null(nalarea) || !is.null(pointarea)
  if (use_area) {
    if (is.null(nalarea) || is.null(pointarea)) {
      stop("'nalarea' and 'pointarea' must be supplied together.",
           call. = FALSE)
    }
    if (!is.null(alongflow)) {
      stop("'nalarea' and 'pointarea' cannot be combined with 'alongflow'.",
           call. = FALSE)
    }
    if (is.infinite(maxdist)) {
      stop("'nalarea' and 'pointarea' require a finite 'maxdist'.",
           call. = FALSE)
    }
    if (!is.numeric(pointarea) || length(pointarea) != n) {
      stop("'pointarea' must be a numeric vector with one value per ",
           "location.", call. = FALSE)
    }
    nalarea <- as.numeric(ezgetnal(s, nalarea))
  }
  if (!is.null(alongflow)) {
    if (!inherits(alongflow, "FLOWobj")) {
      stop("'alongflow' must be a FLOWobj.", call. = FALSE)
    }
    .require_single_flow(alongflow, "snap2stream")
    if (!validatealignment(alongflow$raster, s$raster)) {
      stop("The STREAMobj and the FLOWobj are not aligned.", call. = FALSE)
    }
  }

  # Nodes that locations can be snapped to
  cand <- switch(snapto,
    all = rep(TRUE, length(s$IXgrid)),
    confluence = streampoi(s, "confluences"),
    outlet = streampoi(s, "outlets"),
    channelhead = streampoi(s, "channelheads"))
  cand <- which(cand)
  if (length(cand) == 0) {
    stop("The network has no nodes to snap to.", call. = FALSE)
  }

  ok <- stats::complete.cases(pts)
  node <- rep(NA_integer_, n)
  dist <- rep(NA_real_, n)

  if (!is.null(alongflow)) {
    res <- .snap_alongflow(s, alongflow, cand, pts, ok)
  } else {
    res <- .snap_nearest(s, cand, pts, ok, maxdist,
                         if (use_area) nalarea else NULL,
                         if (use_area) pointarea else NULL)
  }
  node <- res$node
  dist <- res$dist

  inrange <- !is.na(node) & !is.na(dist) & dist <= maxdist
  node[!inrange] <- NA_integer_
  cell <- ifelse(inrange, s$IXgrid[node], NA_integer_)
  xyn <- terra::xyFromCell(s$raster, cell)
  xyn[!inrange, ] <- NA_real_

  out <- data.frame(id = seq_len(n),
                    x = unname(xyn[, 1]), y = unname(xyn[, 2]),
                    cell = as.integer(cell), node = as.integer(node),
                    distance = dist, inrange = inrange,
                    x_orig = pts[, 1], y_orig = pts[, 2])

  if (plot) {
    plot(s)
    graphics::points(pts[, 1], pts[, 2], pch = 0)
    graphics::segments(pts[inrange, 1], pts[inrange, 2], out$x[inrange],
                       out$y[inrange])
    graphics::points(out$x[inrange], out$y[inrange], pch = 4, col = "red")
  }

  if (outformat == "SpatVector") {
    keep <- out[inrange, , drop = FALSE]
    v <- terra::vect(as.matrix(keep[, c("x", "y")]), type = "points",
                     atts = keep[, setdiff(names(keep), c("x", "y")),
                                 drop = FALSE],
                     crs = terra::crs(s$raster))
    return(v)
  }
  out
}

# Coordinates of the locations as a two column matrix in the CRS of s
.snap_points <- function(s, xy) {
  if (inherits(xy, "SpatVector")) {
    if (terra::geomtype(xy) != "points") {
      stop("A SpatVector 'xy' must contain points.", call. = FALSE)
    }
    crs_s <- terra::crs(s$raster)
    if (nzchar(terra::crs(xy)) && nzchar(crs_s) &&
          !terra::same.crs(xy, s$raster)) {
      xy <- terra::project(xy, crs_s)
    }
    pts <- terra::crds(xy)
  } else if ((is.matrix(xy) || is.data.frame(xy)) && ncol(xy) == 2) {
    pts <- as.matrix(xy)
  } else {
    stop("'xy' must be a matrix or data.frame with two columns (x and y), ",
         "or a SpatVector of points.", call. = FALSE)
  }
  if (!is.numeric(pts)) {
    stop("The coordinates must be numeric.", call. = FALSE)
  }
  storage.mode(pts) <- "double"
  unname(pts)
}

# Nearest candidate node by Euclidean distance. With node and point areas,
# the cost is the distance plus the square root of the absolute area
# difference, for nodes within maxdist only. The search runs in chunks of
# locations, so that the matrix of distances stays small.
.snap_nearest <- function(s, cand, pts, ok, maxdist, nalarea, pointarea) {
  n <- nrow(pts)
  nodexy <- node_coordinates(s)[cand, , drop = FALSE]
  node <- rep(NA_integer_, n)
  dist <- rep(NA_real_, n)
  idx <- which(ok & if (is.null(pointarea)) TRUE else !is.na(pointarea))
  chunk <- max(1L, floor(2e6 / length(cand)))
  for (start in seq(1L, length(idx), by = chunk)) {
    i <- idx[start:min(start + chunk - 1L, length(idx))]
    if (length(i) == 0) break
    dx <- outer(pts[i, 1], nodexy[, 1], "-")
    dy <- outer(pts[i, 2], nodexy[, 2], "-")
    d <- sqrt(dx^2 + dy^2)
    if (is.null(pointarea)) {
      j <- max.col(-d, ties.method = "first")
      node[i] <- cand[j]
      dist[i] <- d[cbind(seq_along(i), j)]
    } else {
      an <- nalarea[cand]
      cost <- sqrt(abs(outer(pointarea[i], an, "-"))) + d
      cost[d > maxdist | is.na(cost)] <- Inf
      j <- max.col(-cost, ties.method = "first")
      found <- is.finite(cost[cbind(seq_along(i), j)])
      node[i[found]] <- cand[j[found]]
      dist[i[found]] <- d[cbind(seq_along(i), j)][found]
    }
  }
  list(node = node, dist = dist)
}

# Move the locations along the flow network to the first candidate node on
# their flow path
.snap_alongflow <- function(s, fd, cand, pts, ok) {
  n <- nrow(pts)
  node <- rep(NA_integer_, n)
  dist <- rep(NA_real_, n)
  seeds <- s$IXgrid[cand]
  cell <- rep(NA_integer_, n)
  cell[ok] <- terra::cellFromXY(fd$raster, pts[ok, , drop = FALSE])
  valid <- !is.na(cell)
  if (any(valid)) {
    basins <- terra::values(drainagebasins(fd, outlets = seeds), mat = FALSE)
    lab <- basins[cell[valid]]
    fdist <- terra::values(flowdistance(fd, seeds), mat = FALSE)
    hit <- lab > 0
    v <- which(valid)[hit]
    node[v] <- cand[lab[hit]]
    dist[v] <- fdist[cell[v]]
  }
  list(node = node, dist = dist)
}
