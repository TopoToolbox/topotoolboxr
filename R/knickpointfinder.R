#' Find knickpoints in river profiles
#'
#' @description
#' \code{knickpointfinder} extracts knickpoints, that is, sharp convex
#' sections of river profiles, following the algorithm of the MATLAB function
#' \code{STREAMobj/knickpointfinder} of TopoToolbox. The algorithm fits the
#' lower convex envelope (see \code{\link{lowerenv}}) to the profile. The
#' node with the largest offset between profile and envelope is a knickpoint
#' if the offset reaches the tolerance. At knickpoints the envelope may
#' be non-convex, and the procedure repeats with the envelope refitted. In
#' each following iteration, every connected part of the network between
#' knickpoints may add its own knickpoint. The procedure ends when no offset
#' reaches the tolerance anymore.
#'
#' @param s STREAMobj
#'
#' @param dem node attribute list, SpatRaster or vector
#'
#' Elevations, see \code{\link{ezgetnal}}. They must not contain missing
#' values. They are made to decrease downstream with \code{\link{imposemin}}
#' before the knickpoints are searched.
#'
#' @param tol numeric, \code{100}
#'
#' Tolerance in the units of the elevations: the smallest offset between the
#' profile and its envelope that makes a knickpoint. Either a positive scalar
#' or a vector with a positive tolerance for each node.
#'
#' @param split logical, \code{TRUE}
#'
#' If \code{TRUE}, every connected part of the network (every drainage basin)
#' is treated on its own, which is the default of the MATLAB function. The
#' knickpoints are the same for either setting; only the iteration numbers
#' in \code{kp$order} differ. If \code{FALSE}, the first iteration finds only
#' the single largest offset of the whole network.
#'
#' @param outformat character, \code{"data.frame"}
#'
#' Format of \code{kp}: \code{"data.frame"} or \code{"SpatVector"} (points
#' with the coordinate reference system of the network).
#'
#' @param plot logical, \code{FALSE}
#'
#' If \code{TRUE}, plot the profiles, the envelope and the knickpoints with
#' base graphics (see \code{\link{plotdz}}). Use it with a network that
#' has a single outlet or a few of them, for example after
#' \code{\link{trunk}}.
#'
#' @param verbose logical, \code{FALSE}
#'
#' If \code{TRUE}, print one line for each iteration.
#'
#' @return A list with
#' \describe{
#'   \item{\code{zk}}{numeric vector, the elevations of the fitted profile for
#'     each node. It is the lower convex envelope of the profile that may be
#'     non-convex at the knickpoints.}
#'   \item{\code{kp}}{the knickpoints, one row per knickpoint, with the
#'     columns \code{x}, \code{y} (coordinates), \code{z} (elevation of the
#'     profile), \code{distance} (distance from the outlet), \code{IXgrid}
#'     (cell number in the grid), \code{order} (the iteration in which the
#'     knickpoint was found), \code{dz} (the offset between profile and
#'     envelope when it was found) and \code{node} (index in the node
#'     attribute lists of \code{s}).}
#'   \item{\code{nal}}{logical node attribute list, \code{TRUE} at knickpoints.}
#' }
#'
#' @details
#' \itemize{
#'   \item The envelope is computed in single precision by libtopotoolbox. An
#'     offset that lies within about 1e-4 of the tolerance may be counted on
#'     either side of it. The MATLAB function has the same limitation if it
#'     uses libtopotoolbox.
#'   \item If several nodes of a part of the network have exactly the same
#'     offset, the node with the lowest index is chosen.
#'   \item The MATLAB function can take a tolerance for each node, but
#'     only in a code path that its argument validation disallows. Here a
#'     tolerance for each node simply replaces the scalar tolerance.
#' }
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- klargestconncomps(STREAMobj(FD, threshold = 1000))
#' S <- trunk(S)
#' res <- knickpointfinder(S, DEM, tol = 20)
#' nrow(res$kp)
#' plotdz(S, DEM, col = "grey")
#' plotdz(S, res$zk, add = TRUE)
#' graphics::points(res$kp$distance, res$kp$z, pch = 21, bg = "red")
#'
#' # the same, drawn by the function
#' knickpointfinder(S, DEM, tol = 20, plot = TRUE)
#'
#' @seealso \code{\link{lowerenv}}, \code{\link{imposemin}}
#'
#' @export
knickpointfinder <- function(s, dem, tol = 100, split = TRUE,
                             outformat = "data.frame", plot = FALSE,
                             verbose = FALSE) {
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  outformat <- match.arg(outformat, c("data.frame", "SpatVector"))
  nn <- length(s$IXgrid)

  if (!is.numeric(tol) || anyNA(tol) || any(tol <= 0) ||
        !(length(tol) %in% c(1L, nn))) {
    stop("'tol' must be a positive number or a vector of positive numbers ",
         "with a value for each node.", call. = FALSE)
  }
  tol <- rep_len(as.numeric(tol), nn)

  z <- as.numeric(ezgetnal(s, dem))
  if (anyNA(z)) {
    stop("'dem' must not contain missing values at the nodes.", call. = FALSE)
  }
  z <- imposemin(s, z)

  d_out <- stream_distance(s, "from_outlet")
  xy <- node_coordinates(s)

  kn <- rep(FALSE, nn)
  order_of <- integer(0)
  node <- integer(0)
  dzs <- numeric(0)
  counter <- 0L
  zk <- z

  repeat {
    counter <- counter + 1L
    zk <- lowerenv(s, z, kn)
    dz <- z - zk
    dz[kn] <- -Inf   # knickpoints are not picked twice

    if (counter == 1L && !split) {
      ix <- which.max(dz)
      take <- dz[ix] >= tol[ix]
    } else {
      root <- .cut_components(s, kn)
      o <- order(root, -dz, seq_len(nn))
      ix <- o[!duplicated(root[o])]
      take <- dz[ix] >= tol[ix]
    }
    if (!any(take)) break
    ix <- ix[take]

    kn[ix] <- TRUE
    node <- c(node, ix)
    dzs <- c(dzs, dz[ix])
    order_of <- c(order_of, rep(counter, length(ix)))
    if (verbose) {
      message(format(Sys.time(), "%H:%M:%S"), " -- Iteration: ", counter, ", ",
              length(node), " knickpoints, max dz: ", format(max(dzs)))
    }
    if (all(kn)) break
  }

  # within an iteration, the knickpoints are listed by node index
  srt <- order(order_of, node)
  node <- node[srt]; order_of <- order_of[srt]; dzs <- dzs[srt]

  kp <- data.frame(
    x = xy[node, 1], y = xy[node, 2], z = z[node], distance = d_out[node],
    IXgrid = s$IXgrid[node], order = as.integer(order_of), dz = dzs,
    node = as.integer(node)
  )
  rownames(kp) <- NULL

  if (plot) {
    plotdz(s, z, col = "grey60", lwd = 1.5)
    plotdz(s, zk, add = TRUE, col = "black")
    if (nrow(kp) > 0) {
      graphics::points(kp$distance, kp$z, pch = 21, bg = "red",
                       cex = 0.7 + 1.3 * kp$dz / max(kp$dz))
    }
  }

  if (outformat == "SpatVector") {
    kp <- terra::vect(kp, geom = c("x", "y"), crs = terra::crs(s$raster))
  }
  list(zk = zk, kp = kp, nal = kn)
}

# Label the connected parts of a stream network that remain when the nodes
# marked in `cut` are removed. The label of a part is the index of its most
# downstream node. A removed node forms a part on its own. The edges of a
# STREAMobj are sorted topologically (downstream edges come later), so one
# backward pass over the edges suffices.
.cut_components <- function(s, cut) {
  src <- s$source + 1L
  tgt <- s$target + 1L
  root <- seq_along(s$IXgrid)
  for (e in rev(which(!(cut[src] | cut[tgt])))) {
    root[src[e]] <- root[tgt[e]]
  }
  root
}
