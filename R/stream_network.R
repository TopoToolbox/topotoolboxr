# Helper: call one of the float traversal wrappers of libtopotoolbox on the
# edge list of a STREAMobj. `out` is a node attribute list, `input` an edge
# attribute list.
.stream_traverse <- function(fname, s, out, input) {
  out <- .C(
    fname,
    outputR = as.single(out),
    inputR = as.single(input),
    sourceR = as.integer(s$source),
    targetR = as.integer(s$target),
    edge_countR = as.integer(length(s$source)),
    NAOK = TRUE
  )$outputR
  as.numeric(out) # drops the "Csingle" attribute that .C() leaves on floats
}

# Helper: in- and outdegree of each node
.stream_degree <- function(s) {
  nn <- length(s$stream)
  res <- .C(
    "wrap_edgelist_degree",
    indegreeR = integer(nn),
    outdegreeR = integer(nn),
    sourceR = as.integer(s$source),
    targetR = as.integer(s$target),
    node_countR = as.integer(nn),
    edge_countR = as.integer(length(s$source))
  )
  list(indegree = res$indegreeR, outdegree = res$outdegreeR)
}

# Helper: boolean traversal (or/and semiring) of a logical node attribute list
.stream_traverse_bool <- function(fname, s, nal) {
  as.logical(.C(
    fname,
    outputR = as.integer(nal),
    inputR = rep(1L, length(s$source)),
    sourceR = as.integer(s$source),
    targetR = as.integer(s$target),
    node_countR = as.integer(length(s$stream)),
    edge_countR = as.integer(length(s$source))
  )$outputR)
}

#' Distance between the nodes of each edge
#'
#' @description
#' \code{node_to_node_distance} computes the distance between the two pixels
#' connected by each edge. It is the cell size for edges between pixels that
#' share a side and \code{sqrt(2)} times the cell size for diagonal edges.
#'
#' @param s STREAMobj
#'
#' @return numeric vector
#'
#' An edge attribute list with the distances.
#'
#' @export
node_to_node_distance <- function(s) {
  rc <- .stream_rowcol(s)
  dr <- abs(rc$row[s$source + 1L] - rc$row[s$target + 1L])
  dc <- abs(rc$col[s$source + 1L] - rc$col[s$target + 1L])
  s$cellsize * ifelse(dr + dc == 1L, 1, sqrt(2))
}

#' Distances along the stream network
#'
#' @description
#' \code{stream_distance} computes distances along a stream network.
#'
#' @param s STREAMobj
#'
#' @param kind character, optional
#'
#' The kind of distance:
#' \describe{
#'   \item{\code{"from_outlet"}}{(default) distance from the outlet, measured in
#'   upstream direction.}
#'   \item{\code{"max_from_ch"}}{longest distance from a channel head.}
#'   \item{\code{"min_from_ch"}}{shortest distance from a channel head.}
#'   \item{\code{"node_to_node"}}{distance between each node and its downstream
#'   neighbor.}
#' }
#'
#' @return numeric vector
#'
#' A node attribute list with the requested distances.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' S <- STREAMobj(FLOWobj(DEM), threshold = 1000)
#' d <- stream_distance(S)
#'
#' @export
stream_distance <- function(s, kind = "from_outlet") {
  nn <- length(s$stream)
  d <- node_to_node_distance(s)
  switch(
    kind,
    from_outlet = .stream_traverse("wrap_traverse_up_f32_max_add", s,
                                   numeric(nn), d),
    max_from_ch = .stream_traverse("wrap_traverse_down_f32_max_add", s,
                                   numeric(nn), d),
    min_from_ch = {
      init <- rep(Inf, nn)
      init[streampoi(s, "channelheads")] <- 0
      .stream_traverse("wrap_traverse_down_f32_min_add", s, init, d)
    },
    node_to_node = {
      out <- numeric(nn)
      out[s$source + 1L] <- d
      out
    },
    stop("'", kind, "' is not supported. 'kind' must be one of 'from_outlet', ",
         "'max_from_ch', 'min_from_ch', 'node_to_node'.", call. = FALSE)
  )
}

#' Points of interest of a stream network
#'
#' @description
#' \code{streampoi} finds channel heads, outlets and confluences.
#'
#' @param s STREAMobj
#'
#' @param type character
#'
#' One of \code{"channelheads"}, \code{"outlets"}, \code{"confluences"} or \code{"bconfluences"}
#' (nodes immediately upstream of a confluence).
#'
#' @return logical vector
#'
#' A logical node attribute list.
#'
#' @export
streampoi <- function(s, type) {
  deg <- .stream_degree(s)
  switch(
    type,
    channelheads = deg$outdegree > 0 & deg$indegree == 0,
    outlets = deg$outdegree == 0 & deg$indegree > 0,
    confluences = deg$indegree > 1,
    bconfluences = {
      out <- logical(length(s$stream))
      out[s$source + 1L] <- (deg$indegree > 1)[s$target + 1L]
      out
    },
    stop("'", type, "' is not supported. 'type' must be one of 'channelheads', ",
         "'outlets', 'confluences', 'bconfluences'.", call. = FALSE)
  )
}

#' Extract a subset of a stream network
#'
#' @description
#' \code{subgraph} keeps the nodes of a stream network for which a node attribute
#' list is true, together with the edges that connect them.
#'
#' @param s STREAMobj
#'
#' @param nal SpatRaster, matrix or vector
#'
#' Logical (or numeric, where positive values are kept) node attribute list.
#'
#' @return STREAMobj
#'
#' @export
subgraph <- function(s, nal) {
  keep <- ezgetnal(s, nal)
  keep <- !is.na(keep) & keep > 0
  new_index <- cumsum(keep) - 1L
  valid <- keep[s$source + 1L] & keep[s$target + 1L]
  s$stream <- s$stream[keep]
  s$source <- as.integer(new_index[s$source[valid] + 1L])
  s$target <- as.integer(new_index[s$target[valid] + 1L])
  s
}

#' Remove isolated nodes from a stream network
#'
#' @param s STREAMobj
#'
#' @return STREAMobj
#'
#' A stream network without nodes that are not connected to any edge.
#'
#' @export
clean <- function(s) {
  deg <- .stream_degree(s)
  subgraph(s, deg$indegree != 0 | deg$outdegree != 0)
}

#' Extract the part of a stream network upstream of nodes
#'
#' @param s STREAMobj
#'
#' @param nodes SpatRaster, matrix or vector
#'
#' Logical node attribute list that is true for the nodes of interest.
#'
#' @return STREAMobj
#'
#' The nodes of \code{s} that are upstream of (or identical to) the given nodes.
#'
#' @export
upstreamto <- function(s, nodes) {
  nal <- ezgetnal(s, nodes)
  subgraph(s, .stream_traverse_bool("wrap_traverse_up_u32_or_and", s,
                                    !is.na(nal) & nal != 0))
}

#' Extract the part of a stream network downstream of nodes
#'
#' @param s STREAMobj
#'
#' @param nodes SpatRaster, matrix or vector
#'
#' Logical node attribute list that is true for the nodes of interest.
#'
#' @return STREAMobj
#'
#' The nodes of \code{s} that are downstream of (or identical to) the given nodes.
#'
#' @export
downstreamto <- function(s, nodes) {
  nal <- ezgetnal(s, nodes)
  subgraph(s, .stream_traverse_bool("wrap_traverse_down_u32_or_and", s,
                                    !is.na(nal) & nal != 0))
}

#' Label the connected components of a stream network
#'
#' @param s STREAMobj
#'
#' @return integer vector
#'
#' A node attribute list with the label (1 to the number of outlets) of the
#' connected component that each node belongs to. Nodes that are not connected
#' to an outlet have the label 0.
#'
#' @export
conncomps <- function(s) {
  outlets <- streampoi(s, "outlets")
  labels <- numeric(length(s$stream))
  labels[outlets] <- seq_len(sum(outlets))
  as.integer(.C(
    "wrap_propagatevaluesupstream_f64",
    dataR = as.double(labels),
    sourceR = as.integer(s$source),
    targetR = as.integer(s$target),
    edge_countR = as.integer(length(s$source))
  )$dataR)
}

#' Extract the largest connected components of a stream network
#'
#' @param s STREAMobj
#'
#' @param k integer, optional
#'
#' Number of components to keep. Defaults to 1.
#'
#' @return STREAMobj
#'
#' The \code{k} connected components with the largest number of nodes.
#'
#' @export
klargestconncomps <- function(s, k = 1) {
  labels <- conncomps(s)
  sizes <- tabulate(labels[labels > 0], nbins = max(labels, 0L))
  keep <- order(sizes, decreasing = TRUE)[seq_len(min(k, length(sizes)))]
  subgraph(s, labels %in% keep)
}

#' Reduce a stream network to its trunk streams
#'
#' @description
#' \code{trunk} reduces each connected component of a stream network to its longest
#' stream. The main trunk is found by tracing, from the outlet in upstream
#' direction, the tributary with the largest value of \code{downstream_distance}.
#'
#' @param s STREAMobj
#'
#' @param downstream_distance numeric vector, optional
#'
#' A node attribute list that decides which tributary is followed at each
#' confluence. Defaults to the maximum distance from a channel head.
#'
#' @param flow_accumulation SpatRaster, optional
#'
#' If supplied (and \code{downstream_distance} is not), the tributary with the
#' largest upslope area is followed instead.
#'
#' @return STREAMobj
#'
#' @export
trunk <- function(s, downstream_distance = NULL, flow_accumulation = NULL) {
  nn <- length(s$stream)
  if (!is.null(downstream_distance)) {
    dd <- ezgetnal(s, downstream_distance)
  } else if (!is.null(flow_accumulation)) {
    dd <- ezgetnal(s, flow_accumulation)
  } else {
    dd <- stream_distance(s, "max_from_ch")
  }
  src <- s$source + 1L
  tgt <- s$target + 1L

  # At each node, find the incoming edge with the largest value (ties go to
  # the upstream node with the smallest index)
  ord <- order(tgt, -dd[src], src)
  best <- ord[!duplicated(tgt[ord])]
  max_neighbor <- logical(nn)
  max_neighbor[src[best]] <- TRUE

  deg <- .stream_degree(s)
  trunks <- deg$outdegree == 0 & deg$indegree > 0 # outlets
  for (e in rev(seq_along(src))) {
    trunks[src[e]] <- trunks[tgt[e]] && max_neighbor[src[e]]
  }
  subgraph(s, trunks)
}

#' Stream order
#'
#' @param s STREAMobj
#'
#' @param method character, optional
#'
#' \code{"strahler"} (default) or \code{"shreve"}.
#'
#' @return numeric vector
#'
#' A node attribute list with the stream order of each node.
#'
#' @export
streamorder <- function(s, method = "strahler") {
  method <- tolower(method)
  init <- as.numeric(streampoi(s, "channelheads"))
  w <- rep(1, length(s$source))
  switch(
    method,
    strahler = .stream_traverse("wrap_traverse_down_f32_strahler", s, init, w),
    shreve = {
      as.numeric(.C(
        "wrap_traverse_down_f32_add_mul",
        accR = as.single(init),
        fractionR = as.single(w),
        sourceR = as.integer(s$source),
        targetR = as.integer(s$target),
        edge_countR = as.integer(length(s$source))
      )$accR)
    },
    stop("Invalid method. Choose 'strahler' or 'shreve'.", call. = FALSE)
  )
}

#' Remove edge effects from a stream network
#'
#' @description
#' \code{removeedgeeffects} removes the parts of a stream network that are
#' downstream of the boundary of the grid, or optionally of missing values in
#' the DEM, because their upslope area is not fully known.
#'
#' @param s STREAMobj
#'
#' @param fd FLOWobj
#'
#' The FLOWobj from which \code{s} was derived.
#'
#' @param dem SpatRaster, optional
#'
#' If supplied, pixels that are adjacent to missing values (\code{NA}) in \code{dem} are
#' treated like boundary pixels.
#'
#' @return STREAMobj
#'
#' @export
removeedgeeffects <- function(s, fd, dem = NULL) {
  if (!inherits(fd, "FLOWobj") || !validatealignment(s$raster, fd$raster)) {
    stop("'fd' must be a FLOWobj aligned with the STREAMobj.", call. = FALSE)
  }
  nr <- terra::nrow(fd$raster)
  nc <- terra::ncol(fd$raster)
  mask <- matrix(FALSE, nr, nc)
  mask[c(1, nr), ] <- TRUE
  mask[, c(1, nc)] <- TRUE
  if (!is.null(dem)) {
    z <- ezgetnal(fd, dem)
    nans <- matrix(is.na(z), nr, nc, byrow = TRUE)
    # Dilate the missing values with a 3 x 3 window
    dil <- nans
    for (di in -1:1) {
      for (dj in -1:1) {
        ri <- seq_len(nr) + di
        ci <- seq_len(nc) + dj
        okr <- ri >= 1 & ri <= nr
        okc <- ci >= 1 & ci <= nc
        dil[okr, okc] <- dil[okr, okc] | nans[ri[okr], ci[okc], drop = FALSE]
      }
    }
    mask <- mask | dil
  }
  # Propagate the mask downstream along the flow network
  influenced <- as.logical(.C(
    "wrap_traverse_down_u32_or_and",
    outputR = as.integer(c(t(mask))),
    inputR = rep(1L, length(fd$source)),
    sourceR = as.integer(fd$source),
    targetR = as.integer(fd$target),
    node_countR = as.integer(nr * nc),
    edge_countR = as.integer(length(fd$source))
  )$outputR)
  upstreamto(s, !influenced[s$stream + 1L])
}
