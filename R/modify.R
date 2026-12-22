#' Select nodes of a stream network
#'
#' @description
#' The functions \code{nal_*} return logical node attribute lists that are true
#' for the nodes that meet a criterion. They replace the options of
#' \code{modify} in MATLAB TopoToolbox. Combine them with \code{&}, \code{|}
#' and \code{!}, and cut the network with \code{\link{subgraph}} or
#' \code{\link{modify}}.
#'
#' \itemize{
#'   \item \code{nal_streamorder}: nodes with a stream order that fulfills a
#'     relation, e.g. order \code{>= 3}.
#'   \item \code{nal_distance}: nodes within a range of distances from the
#'     outlet or from the channelheads. This replaces the options
#'     \code{'distance'}, \code{'maxdsdistance'} and \code{'shrinkfromtop'}
#'     of MATLAB.
#'   \item \code{nal_upstream_of}, \code{nal_downstream_of}: nodes upstream or
#'     downstream of (or identical to) given nodes.
#'   \item \code{nal_tributary_to}: nodes of tributaries to a stream
#'     (network), optionally only from the left or the right.
#'   \item \code{nal_clip}: nodes inside a polygon or a mask.
#'   \item \code{nal_in_stream}: nodes that are also nodes of another
#'     \code{STREAMobj}.
#'   \item \code{nal_conncomps}: nodes of the trees of the network that are
#'     long enough or have enough channelheads.
#' }
#'
#' @param s STREAMobj
#'
#' @param order numeric
#'
#' Stream order, a single number.
#'
#' @param op character, optional
#'
#' Relational operator that compares the stream order of the nodes with
#' \code{order}: \code{"=="} (default), \code{">="}, \code{">"}, \code{"<="},
#' \code{"<"} or \code{"!="}.
#'
#' @param method character, optional
#'
#' Method of \code{\link{streamorder}}. Default is \code{"strahler"}.
#'
#' @param lower,upper numeric, optional
#'
#' Nodes with distances from \code{lower} to \code{upper} (both inclusive) are
#' selected. The defaults are \code{0} and \code{Inf}.
#'
#' @param kind character, optional
#'
#' The distance, as in \code{\link{stream_distance}}: \code{"from_outlet"}
#' (default), \code{"max_from_ch"} (the longest distance from a channelhead
#' upstream) or \code{"min_from_ch"} (the shortest one).
#'
#' @param nodes SpatRaster, matrix or vector
#'
#' Logical node attribute list, or cell numbers of the grid that \code{s} was
#' derived from.
#'
#' @param s2 STREAMobj
#'
#' A stream network on the same grid as \code{s}.
#'
#' @param side character, optional
#'
#' \code{"any"} (default), \code{"left"} or \code{"right"}: from which side
#' (looking downstream, see \code{\link{tribdir}}) the tributaries enter.
#'
#' @param include_receiving logical, optional
#'
#' If \code{TRUE} (default), the nodes of \code{s2} that receive the
#' tributaries are selected, too. In MATLAB, this is the difference between
#' \code{'tributaryto'} and \code{'tributaryto2'}.
#'
#' @param x
#'
#' For \code{nal_clip}: a matrix with the columns x and y with the vertices of
#' a polygon (it is closed automatically), a \code{SpatVector} with polygons,
#' or a \code{SpatRaster} where cells with values greater than zero are
#' inside. A polygon matrix is assumed to be in the coordinate system of the
#' stream network.
#'
#' @param min_length numeric, optional
#'
#' Keep trees with a longest flow path of more than this distance (in map
#' units).
#'
#' @param min_channelheads numeric, optional
#'
#' Keep trees with more channelheads than this number.
#'
#' @return Logical vector with one element for each node of \code{s}.
#'
#' @examples
#' \dontrun{
#' dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' s <- STREAMobj(FLOWobj(dem), threshold = 1000)
#'
#' # main trunk and its tributaries
#' st <- trunk(s)
#' tr <- modify(s, nal_tributary_to(s, st))
#'
#' # streams of order 3 or higher
#' s3 <- modify(s, nal_streamorder(s, 3, ">="))
#'
#' # shrink the network by 1 km from the channelheads
#' s_short <- modify(s, nal_distance(s, lower = 1000, kind = "max_from_ch"))
#'
#' # remove everything upstream of the channelheads of another network
#' s2 <- STREAMobj(FLOWobj(dem), threshold = 3000)
#' ch <- streampoi(s2, "channelheads")
#' ch_in_s <- nal_in_stream(s, subgraph(s2, ch))
#' s_trim <- modify(s, !nal_upstream_of(s, ch_in_s) | ch_in_s)
#' }
#'
#' @seealso \code{\link{modify}}, \code{\link{subgraph}}
#'
#' @name nal_selectors
#' @aliases nal_streamorder nal_distance nal_upstream_of nal_downstream_of
#' @aliases nal_tributary_to nal_clip nal_in_stream nal_conncomps
NULL

.check_stream <- function(s, name = "s") {
  if (!inherits(s, "STREAMobj")) {
    stop("'", name, "' must be a STREAMobj.", call. = FALSE)
  }
}

#' @rdname nal_selectors
#' @export
nal_streamorder <- function(s, order, op = c("==", ">=", ">", "<=", "<", "!="),
                            method = "strahler") {
  .check_stream(s)
  op <- match.arg(op)
  if (!is.numeric(order) || length(order) != 1 || is.na(order)) {
    stop("'order' must be a single number.", call. = FALSE)
  }
  so <- streamorder(s, method = method)
  do.call(op, list(so, order))
}

#' @rdname nal_selectors
#' @export
nal_distance <- function(s, lower = 0, upper = Inf,
                         kind = c("from_outlet", "max_from_ch",
                                  "min_from_ch")) {
  .check_stream(s)
  kind <- match.arg(kind)
  for (v in list(lower, upper)) {
    if (!is.numeric(v) || length(v) != 1 || is.na(v)) {
      stop("'lower' and 'upper' must be single numbers.", call. = FALSE)
    }
  }
  if (lower > upper) {
    stop("'lower' must not be greater than 'upper'.", call. = FALSE)
  }
  d <- stream_distance(s, kind)
  d >= lower & d <= upper
}

#' @rdname nal_selectors
#' @export
nal_upstream_of <- function(s, nodes) {
  .check_stream(s)
  nal <- .nodes_to_nal(s, nodes)
  as.logical(.stream_traverse_bool("wrap_traverse_up_u32_or_and", s, nal))
}

#' @rdname nal_selectors
#' @export
nal_downstream_of <- function(s, nodes) {
  .check_stream(s)
  nal <- .nodes_to_nal(s, nodes)
  as.logical(.stream_traverse_bool("wrap_traverse_down_u32_or_and", s, nal))
}

# A logical node attribute list from a node attribute list, a grid or, if
# the vector is no node attribute list, cell numbers of the grid
.nodes_to_nal <- function(s, nodes) {
  if (is.numeric(nodes) && !is.logical(nodes) &&
      length(nodes) != length(s$IXgrid)) {
    return(s$IXgrid %in% nodes)
  }
  nal <- ezgetnal(s, nodes)
  !is.na(nal) & nal != 0
}

#' @rdname nal_selectors
#' @export
nal_tributary_to <- function(s, s2, side = c("any", "left", "right"),
                             include_receiving = TRUE) {
  .check_stream(s)
  .check_stream(s2, "s2")
  side <- match.arg(side)
  if (!isTRUE(include_receiving) && !isFALSE(include_receiving)) {
    stop("'include_receiving' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!validatealignment(s$raster, s2$raster)) {
    stop("'s' and 's2' are not on the same grid.", call. = FALSE)
  }
  src <- s$source + 1L
  tgt <- s$target + 1L
  trunk_node <- s$IXgrid %in% s2$IXgrid

  # edges from a node outside of s2 into a node of s2
  enter <- trunk_node[tgt] & !trunk_node[src]
  if (side != "any") {
    direc <- tribdir(s)
    enter <- enter & direc[src] == if (side == "right") 1 else -1
  }
  seeds <- logical(length(trunk_node))
  seeds[src[enter]] <- TRUE
  out <- as.logical(.stream_traverse_bool("wrap_traverse_up_u32_or_and", s,
                                          seeds))
  out <- out & !trunk_node
  if (include_receiving) {
    out[tgt[enter]] <- TRUE
  }
  out
}

#' @rdname nal_selectors
#' @export
nal_clip <- function(s, x) {
  .check_stream(s)
  xy <- node_coordinates(s)
  crs <- terra::crs(s$raster)
  if (inherits(x, "SpatRaster")) {
    if (terra::compareGeom(x, s$raster, stopOnError = FALSE)) {
      v <- terra::values(x, mat = FALSE)[s$IXgrid]
    } else {
      v <- terra::extract(x, xy)[[1]]
    }
    return(!is.na(v) & v > 0)
  }
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.matrix(x)) {
    if (ncol(x) != 2 || nrow(x) < 3 || !is.numeric(x)) {
      stop("A polygon matrix needs two columns (x, y) and at least three ",
           "vertices.", call. = FALSE)
    }
    if (!isTRUE(all(x[nrow(x), ] == x[1, ]))) {
      x <- rbind(x, x[1, ])
    }
    poly <- terra::vect(cbind(id = 1, part = 1, x), type = "polygons",
                        crs = crs)
  } else if (inherits(x, "SpatVector")) {
    if (!all(terra::geomtype(x) == "polygons")) {
      stop("'x' must contain polygons.", call. = FALSE)
    }
    if (terra::crs(x) != "" && !terra::same.crs(x, s$raster)) {
      x <- terra::project(x, crs)
    }
    poly <- x
  } else {
    stop("'x' must be a matrix, a SpatVector with polygons or a SpatRaster.",
         call. = FALSE)
  }
  pts <- terra::vect(xy, type = "points", crs = crs)
  as.logical(terra::is.related(pts, poly, "intersects"))
}

#' @rdname nal_selectors
#' @export
nal_in_stream <- function(s, s2) {
  .check_stream(s)
  .check_stream(s2, "s2")
  if (!validatealignment(s$raster, s2$raster)) {
    stop("'s' and 's2' are not on the same grid.", call. = FALSE)
  }
  s$IXgrid %in% s2$IXgrid
}

#' @rdname nal_selectors
#' @export
nal_conncomps <- function(s, min_length = NULL, min_channelheads = NULL) {
  .check_stream(s)
  for (v in list(min_length, min_channelheads)) {
    if (!is.null(v) && !(is.numeric(v) && length(v) == 1 && !is.na(v))) {
      stop("'min_length' and 'min_channelheads' must be single numbers.",
           call. = FALSE)
    }
  }
  cc <- conncomps(s)
  keep <- cc > 0
  n <- max(c(cc, 0L))
  if (!is.null(min_length)) {
    len <- numeric(n)
    d <- stream_distance(s, "from_outlet")
    len <- tapply(d[keep], factor(cc[keep], levels = seq_len(n)), max)
    keep <- keep & as.vector(len)[pmax(cc, 1L)] > min_length
  }
  if (!is.null(min_channelheads)) {
    ch <- tabulate(cc[keep & streampoi(s, "channelheads")], nbins = n)
    keep <- keep & ch[pmax(cc, 1L)] > min_channelheads
  }
  keep
}

#' Direction from which tributaries enter a stream
#'
#' @description
#' \code{tribdir} tells whether the streams of a network enter their
#' confluences from the right or from the left (looking downstream).
#'
#' @param s STREAMobj
#'
#' @return numeric vector, a node attribute list. The streams that join a
#' confluence from the right have the value \code{1}, those from the left
#' \code{-1}. Nodes downstream of the last confluence of a tree and nodes
#' whose direction cannot be determined have the value \code{0}. The values
#' are passed on to all nodes upstream of the confluence.
#'
#' @examples
#' \dontrun{
#' dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' s <- klargestconncomps(STREAMobj(FLOWobj(dem), threshold = 1000))
#' plotc(s, tribdir(s))
#' }
#'
#' @export
tribdir <- function(s) {
  .check_stream(s)
  nn <- length(s$IXgrid)
  direc <- numeric(nn)
  if (length(s$source) == 0) {
    return(direc)
  }
  src <- s$source + 1L
  tgt <- s$target + 1L
  nxt <- integer(nn)
  nxt[src] <- tgt
  indeg <- tabulate(tgt, nbins = nn)

  # edges that end in a confluence
  e <- which(indeg[tgt] >= 2L)
  if (length(e) == 0) {
    return(direc)
  }
  a <- src[e]
  j <- tgt[e]
  oc <- nxt[j] == 0L # confluences at the outlet
  # third point: downstream neighbor of the confluence or, at an outlet, the
  # other upstream neighbor
  cc <- nxt[j]
  sum_in <- rowsum(a, j)
  sum_in <- structure(sum_in[, 1], names = rownames(sum_in))
  cc[oc] <- sum_in[as.character(j[oc])] - a[oc]
  # triple confluences at the outlet cannot be handled
  ok <- !(oc & indeg[j] > 2L)
  a <- a[ok]
  j <- j[ok]
  cc <- cc[ok]
  oc <- oc[ok]

  xy <- node_coordinates(s)
  d <- (xy[a, 2] - xy[j, 2]) * (xy[cc, 1] - xy[a, 1]) -
    (xy[a, 1] - xy[j, 1]) * (xy[cc, 2] - xy[a, 2])
  dmax <- stats::ave(d, j, FUN = max)
  dmin <- stats::ave(d, j, FUN = min)
  val <- as.numeric(d < dmax)
  val[d > dmin] <- -1
  val[oc] <- -val[oc]
  direc[a] <- val
  # all nodes upstream take the direction of their stream
  .fill_labels_upstream(s, direc)
}

#' Cut a stream network at the nodes of a node attribute list
#'
#' @description
#' \code{modify} keeps the nodes of a stream network for which a logical node
#' attribute list is true and the edges between them. It returns the indices
#' of the nodes, so that node attribute lists of \code{s} can be
#' carried over to the new network. The criteria are made with the functions
#' \code{\link{nal_selectors}} and can be combined by logical operators.
#' Interactive selection, which MATLAB offers, is not supported.
#'
#' @param s STREAMobj
#'
#' @param nal SpatRaster, matrix or vector
#'
#' Logical node attribute list, for example from \code{\link{nal_streamorder}}.
#'
#' @return STREAMobj with the attribute \code{nodes}: the indices of the
#' nodes in \code{s}, so that \code{z[attr(s2, "nodes")]} are the values
#' of the node attribute list \code{z} of \code{s} in the new network
#' \code{s2}.
#'
#' @examples
#' \dontrun{
#' dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' s <- STREAMobj(FLOWobj(dem), threshold = 1000)
#' z <- ezgetnal(s, dem)
#' s2 <- modify(s, nal_streamorder(s, 2, ">=") & nal_distance(s, 500))
#' z2 <- z[attr(s2, "nodes")]
#' }
#'
#' @seealso \code{\link{nal_selectors}}, \code{\link{subgraph}},
#' \code{\link{STREAMobj2list}}
#'
#' @export
modify <- function(s, nal) {
  .check_stream(s)
  keep <- ezgetnal(s, nal)
  keep <- !is.na(keep) & keep > 0
  res <- subgraph(s, keep)
  attr(res, "nodes") <- which(keep)
  res
}
