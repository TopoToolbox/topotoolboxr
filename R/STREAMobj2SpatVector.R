#' Convert a STREAMobj to a SpatVector
#'
#' @description
#' \code{STREAMobj2SpatVector} converts a stream network into a line
#' \code{SpatVector} of the terra package, with the coordinate reference
#' system of the underlying grid. The features can have a specified length,
#' and attributes such as elevation, gradient or upslope area can be
#' aggregated to the features. The vector can be written to a file with
#' \code{terra::writeVector()}, for example as a shapefile or GeoPackage.
#'
#' The function combines the functionality of \code{STREAMobj2mapstruct} and
#' \code{STREAMobj2geotable} of the MATLAB version of TopoToolbox. It works in
#' one of two modes:
#' \describe{
#'   \item{Stream order (default)}{If none of \code{seglength},
#'   \code{attributes} and \code{ixsplit} is supplied, each feature is a
#'   river reach of constant stream order. A reach begins at a channel head or
#'   at a confluence at which the stream order changes and follows the stream
#'   downstream. A tributary ends at the confluence, so that it connects to
#'   the stream that it joins.}
#'   \item{Segments}{If at least one of \code{seglength}, \code{attributes}
#'   and \code{ixsplit} is supplied, the network is split into the reaches
#'   between channel heads, confluences and outlets (and the locations in
#'   \code{ixsplit}). Each reach is then subdivided into features of
#'   approximately the length \code{seglength}, and the \code{attributes} are
#'   aggregated to the features.}
#' }
#'
#' @param s STREAMobj
#'
#' @param seglength numeric scalar, optional
#'
#' The approximate length of the features in map units. A reach of the length
#' \eqn{L} is divided into \code{max(round(L / seglength), 1)} features of
#' nearly equal length, so the length of the features varies: the function
#' distributes them evenly between confluences, channel heads and outlets.
#' The length must be at least three times the cell size. Reaches that are
#' shorter than \code{seglength} are not subdivided. If \code{NULL} and the
#' segments mode is used, the length is
#' \code{max(max(stream_distance(s)) / 20, 5 * cellsize)}, as in
#' \code{STREAMobj2geotable}.
#'
#' @param attributes named list, optional
#'
#' Attributes that are aggregated to the features and written to the attribute
#' table. The names of the list are the names of the columns. Each element is
#' either the data, or a list of two elements: the data and the aggregation
#' function. The data is a \code{SpatRaster} or matrix that is aligned with the
#' network, or a node attribute list (one value per node, such as the output
#' of \code{\link{streamorder}}, \code{\link{stream_gradient}} or
#' \code{\link{chitransform}}). The aggregation function takes the values of
#' the nodes of one feature and returns a single number. It is a function or
#' the name of a function (for example \code{"mean"}, \code{"max"},
#' \code{"median"}, \code{"sd"}) and defaults to \code{mean}. The values are
#' aggregated over the nodes of each feature except its downstream end,
#' which is the first node of the next feature. As node attributes such as the
#' gradient refer to the edge to the downstream neighbor, each node and edge of
#' the network is therefore counted exactly once. Column names are made valid
#' and unique, with \code{\link[base]{make.names}}.
#'
#' @param ixsplit numeric vector, SpatRaster or matrix, optional
#'
#' Locations at which the network is additionally split into features, for
#' example the locations of gauging stations or tributaries of interest.
#' Either cell numbers (1-based and counted along the rows, as in terra, see
#' \code{terra::cellFromXY()}), or a grid that is aligned with the network, in
#' which non-zero cells are locations. Locations that are not on the network,
#' at channel heads or at outlets are ignored.
#'
#' @param type character, optional
#'
#' The kind of stream order that defines the reaches of the default mode:
#' \code{"strahler"} (default) or \code{"shreve"}. It is ignored in the
#' segments mode.
#'
#' @param crs character, optional
#'
#' The coordinate reference system of the result, as understood by
#' \code{terra::crs()}, for example \code{"EPSG:4326"} for longitude and
#' latitude. Defaults to \code{NULL}, which keeps the system of the grid.
#'
#' @return SpatVector
#'
#' A line \code{SpatVector} with one feature per reach or segment. The lines
#' follow the flow direction. The attribute table has the columns
#' \describe{
#'   \item{\code{ID}}{the number of the feature.}
#'   \item{\code{length}}{the length of the feature in map units.}
#'   \item{\code{streamorder}, \code{tribtoID}}{(default mode only) the stream
#'   order of the reach and the \code{ID} of the stream that it is a tributary
#'   to, or 0 if it ends at an outlet.}
#'   \item{...}{the aggregated \code{attributes}.}
#' }
#' Isolated nodes are not part of any feature. A network without edges returns
#' an empty \code{SpatVector}.
#'
#' @seealso \code{\link{STREAMobj2XY}}, \code{\link{plotc}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' A <- flowacc(FD)
#' S <- STREAMobj(FD, threshold = 1000)
#' S <- klargestconncomps(S)
#'
#' # One feature per reach of constant stream order
#' v <- STREAMobj2SpatVector(S)
#' v
#' plot(v, "streamorder")
#'
#' # Features of about 1000 m length with the mean log upslope area and the
#' # maximum elevation, and the gradient as mean and maximum
#' g <- stream_gradient(S, DEM, impose = TRUE)
#' v <- STREAMobj2SpatVector(
#'   S, seglength = 1000,
#'   attributes = list(logarea = list(log(A * terra::res(DEM)[1]^2), mean),
#'                     z = list(DEM, "max"),
#'                     g = g))
#' plot(v, "logarea", lwd = 2)
#'
#' # Split the network additionally at a location, and project to lon/lat
#' loc <- terra::cellFromXY(DEM, terra::crds(v)[100, , drop = FALSE])
#' v <- STREAMobj2SpatVector(S, seglength = 1000, ixsplit = loc,
#'                           crs = "EPSG:4326")
#' \dontrun{
#' terra::writeVector(v, "streams.gpkg")
#' }
#'
#' @export
STREAMobj2SpatVector <- function(s, seglength = NULL, attributes = NULL,
                                 ixsplit = NULL, type = "strahler",
                                 crs = NULL) {
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  segment_mode <- !is.null(seglength) || !is.null(attributes) ||
    !is.null(ixsplit)
  cs <- s$cellsize
  if (!is.null(seglength) &&
        !(is.numeric(seglength) && length(seglength) == 1 &&
            is.finite(seglength) && seglength >= 3 * cs)) {
    stop("'seglength' must be a single number that is at least three times ",
         "the cell size (", 3 * cs, ").", call. = FALSE)
  }
  attrs <- .stream_attributes(s, attributes)

  m <- length(s$source)
  nn <- length(s$stream)
  crs_s <- terra::crs(s$raster)
  if (m == 0) {
    return(terra::vect(matrix(numeric(0), 0, 5,
                              dimnames = list(NULL, c("geom", "part", "x",
                                                      "y", "hole"))),
                       type = "lines", crs = crs_s))
  }
  src <- s$source + 1L
  tgt <- s$target + 1L
  eout <- integer(nn) # edge that leaves each node, 0 for outlets
  eout[src] <- seq_len(m)

  # An edge is grouped with the edge that leaves its target node if
  # `joins` is TRUE. Otherwise, it is the last edge of its feature.
  if (segment_mode) {
    deg <- .stream_degree(s)
    split <- .stream_split_nodes(s, ixsplit, deg)
    joins <- deg$indegree[tgt] == 1L & !split[tgt] & eout[tgt] > 0L
    if (is.null(seglength)) {
      seglength <- max(max(stream_distance(s)) / 20, 5 * cs)
    }
  } else {
    ord <- streamorder(s, type)
    joins <- ord[src] == ord[tgt] & eout[tgt] > 0L
    seglength <- Inf
  }

  # The reach of each edge: follow the edges downstream while they join
  last <- ifelse(joins, eout[tgt], seq_len(m))
  repeat {
    nxt <- last[last]
    if (identical(nxt, last)) break
    last <- nxt
  }
  reach_last <- sort(unique(last), decreasing = TRUE)
  if (!segment_mode) {
    # Number the streams in the order in which STREAMobj2mapstruct creates
    # them when it walks from the outlets to the channel heads: a tributary
    # when its last edge is reached, the stream that ends at an outlet when
    # the first edge into the outlet is reached (the one with the highest
    # index).
    max_in <- integer(nn)
    max_in[tgt] <- seq_len(m)
    is_trib <- ord[src[reach_last]] != ord[tgt[reach_last]]
    created <- ifelse(is_trib, (m - reach_last) * 2 + 1,
                      (m - max_in[tgt[reach_last]]) * 2)
    reach_last <- reach_last[order(created)]
  }
  nreach <- length(reach_last)
  reach <- match(last, reach_last) # reach number of each edge

  # Vertices of the reaches, from upstream to downstream. Edges are sorted
  # topologically, so their order within a reach is the flow order.
  ord_e <- order(reach, seq_len(m))
  reach_s <- reach[ord_e]
  d_s <- node_to_node_distance(s)[ord_e]
  ends <- cumsum(tabulate(reach_s, nreach))
  starts <- c(0L, ends[-nreach]) + 1L
  cum <- cumsum(d_s)
  d_before <- cum[starts] - d_s[starts]
  pos_edge <- seq_len(m) + reach_s - 1L
  pos_last <- ends + seq_len(nreach)
  nvert <- m + nreach
  v_node <- integer(nvert)
  v_link <- integer(nvert)
  v_dist <- numeric(nvert) # distance from the start of the reach
  v_node[pos_edge] <- src[ord_e]
  v_link[pos_edge] <- reach_s
  v_dist[pos_edge] <- cum - d_s - d_before[reach_s]
  v_node[pos_last] <- tgt[ord_e][ends]
  v_link[pos_last] <- seq_len(nreach)
  v_dist[pos_last] <- cum[ends] - d_before

  # Subdivide the reaches into features of about the required length, by
  # distributing the vertices in equal distance classes
  total <- v_dist[pos_last]
  nsub <- pmax(round(total / seglength), 1)
  width <- (total + 0.01 * cs) / nsub
  bin <- pmin(floor(v_dist / width[v_link]) + 1, nsub[v_link])
  same_link <- v_link[-1] == v_link[-nvert]
  brk <- c(FALSE, same_link & bin[-1] > bin[-nvert])
  new_feature <- c(TRUE, !same_link) | brk
  feat <- cumsum(new_feature)
  nfeat <- feat[nvert]
  # The first vertex of a feature is repeated as the last vertex of the
  # previous one
  rows <- c(seq_len(nvert), which(brk))
  feat_all <- c(feat, feat[brk] - 1L)
  o <- order(feat_all, rows)
  rows <- rows[o]
  f <- feat_all[o]
  first <- !duplicated(f)
  last_v <- !duplicated(f, fromLast = TRUE)
  len <- v_dist[rows][last_v] - v_dist[rows][first]
  node <- v_node[rows]

  # Attribute table
  tab <- data.frame(ID = seq_len(nfeat), length = len)
  if (!segment_mode) {
    first_link <- v_link[rows][first] # feature = reach in this mode
    last_edge_s <- ends[first_link]
    # The stream that a reach joins is the one that contains the node at
    # which it ends. For an outlet, this is the stream that ends there with
    # the same order, if there is one.
    end_node <- tgt[ord_e][last_edge_s]
    joined <- integer(nn)
    into_outlet <- ord[src] == ord[tgt] & eout[tgt] == 0L
    joined[tgt[into_outlet]] <- reach[into_outlet]
    joined[src] <- reach[eout[src]]
    tab$streamorder <- ord[src[ord_e][last_edge_s]]
    ends_by_order <- ord[src[ord_e][last_edge_s]] != ord[end_node]
    tab$tribtoID <- ifelse(ends_by_order, joined[end_node], 0L)
    reserved <- names(tab)
  } else {
    reserved <- names(tab)
  }
  if (length(attrs) > 0) {
    nm <- make.names(c(reserved, names(attrs)), unique = TRUE)
    nm <- nm[-seq_along(reserved)]
    keep <- !last_v # the downstream end belongs to the next feature
    for (i in seq_along(attrs)) {
      vals <- split(attrs[[i]]$nal[node[keep]], f[keep])
      res <- tryCatch(
        vapply(vals, attrs[[i]]$fun, numeric(1), USE.NAMES = FALSE),
        error = function(e) {
          stop("The aggregation function of attribute '", names(attrs)[i],
               "' must return a single number: ", conditionMessage(e),
               call. = FALSE)
        })
      tab[[nm[i]]] <- res
    }
  }

  xy <- node_coordinates(s)
  coords <- cbind(geom = f, part = 1, x = xy[node, 1], y = xy[node, 2],
                  hole = 0)
  v <- terra::vect(coords, type = "lines", atts = tab, crs = crs_s)
  if (!is.null(crs)) {
    v <- terra::project(v, crs)
  }
  v
}

# Check the attributes and convert the data to node attribute lists. Returns
# a list with the components nal (node attribute list) and fun (function)
# for each attribute.
.stream_attributes <- function(s, attributes) {
  if (is.null(attributes)) {
    return(list())
  }
  if (!is.list(attributes) || is.null(names(attributes)) ||
        any(names(attributes) == "")) {
    stop("'attributes' must be a named list.", call. = FALSE)
  }
  out <- lapply(seq_along(attributes), function(i) {
    a <- attributes[[i]]
    nm <- names(attributes)[i]
    if (is.list(a)) {
      if (length(a) != 2) {
        stop("Attribute '", nm, "' must be the data, or a list of the data ",
             "and an aggregation function.", call. = FALSE)
      }
      data <- a[[1]]
      fun <- a[[2]]
    } else {
      data <- a
      fun <- mean
    }
    if (is.character(fun) && length(fun) == 1) {
      fun <- match.fun(fun)
    }
    if (!is.function(fun)) {
      stop("The aggregation function of attribute '", nm,
           "' must be a function or the name of a function.", call. = FALSE)
    }
    nal <- ezgetnal(s, data)
    if (!(is.numeric(nal) || is.logical(nal))) {
      stop("Attribute '", nm, "' must be numeric.", call. = FALSE)
    }
    list(nal = as.numeric(nal), fun = fun)
  })
  names(out) <- names(attributes)
  out
}

# Logical node attribute list: the nodes at which the network is split.
# Channel heads and outlets are removed, because they would lead to empty
# features.
.stream_split_nodes <- function(s, ixsplit, deg) {
  split <- logical(length(s$stream))
  if (is.null(ixsplit)) {
    return(split)
  }
  if (inherits(ixsplit, "SpatRaster") || is.matrix(ixsplit)) {
    v <- ezgetnal(s, ixsplit)
    split <- !is.na(v) & v != 0
  } else if (is.numeric(ixsplit) && !anyNA(ixsplit)) {
    split <- (s$stream + 1L) %in% ixsplit
  } else {
    stop("'ixsplit' must be cell numbers or a grid.", call. = FALSE)
  }
  split & deg$indegree > 0L & deg$outdegree > 0L
}
