#' Divide a STREAMobj into a list of STREAMobj
#'
#' @description
#' \code{STREAMobj2list} divides a \code{STREAMobj} into several smaller
#' \code{STREAMobj} that are returned as a list. How the network is divided
#' depends on \code{ref}. It replicates \code{STREAMobj2cell} of TopoToolbox
#' for MATLAB.
#'
#' @param s STREAMobj
#'
#' @param ref character, optional
#'
#' How to divide the network. One of
#' \itemize{
#'   \item \code{"outlets"} (default): the individual trees of the network,
#'   which are its connected components, one per outlet (drainage basin). The
#'   list is sorted by outlet. With \code{n}, the \code{n} largest trees are
#'   returned, in order of decreasing number of nodes.
#'   \item \code{"channelheads"}: one stream per channelhead, which runs from
#'   the channelhead to the outlet.
#'   \item \code{"tributaries"}: the trunk stream of each tree, followed by
#'   its tributaries. A stream is a tributary until it reaches a stream with a
#'   longer downstream flow distance (see \code{\link{trunk}}). The tributaries
#'   include the confluence node on the stream that they flow into.
#'   \item \code{"segments"}: reaches that are separated by confluences and are
#'   at most \code{seglength} long.
#'   \item \code{"labels"}: nodes that share a label in \code{labels} form a
#'   stream.
#'   \item \code{"split"}: the network is split at the cells in \code{at}.
#' }
#'
#' @param n integer, optional
#'
#' With \code{ref = "outlets"}, the number of largest trees to return.
#'
#' @param seglength numeric, optional
#'
#' With \code{ref = "segments"}, the maximum length of a reach in map units.
#' Reaches are also split at confluences, so reaches are often shorter. The
#' default is 20 times the cell size.
#'
#' @param labels numeric, optional
#'
#' With \code{ref = "labels"}, a node-attribute list (a vector with one value
#' per node, or a grid) with the labels. Nodes with a missing label are not
#' placed in any stream.
#'
#' @param at numeric, optional
#'
#' With \code{ref = "split"}, the locations at which the network is split:
#' either cell numbers of the grid from which \code{s} was derived or a matrix
#' with the columns x and y. Locations that are not on the network are ignored.
#'
#' @return list
#'
#' A list of \code{STREAMobj}. Streams are never empty, and they have at least
#' two nodes. The segments of \code{"segments"}, \code{"labels"} and
#' \code{"split"} include the first node of the stream downstream, so that
#' neighboring segments share it. Each edge of the network is in one stream
#' with \code{"outlets"}, \code{"tributaries"}, \code{"segments"},
#' \code{"labels"} and \code{"split"}.
#'
#' The list has the attribute \code{nodes}: a list with, for each stream, the
#' indices of its nodes in the node-attribute lists of \code{s}. Use them to
#' split a node-attribute list: \code{z[attr(L, "nodes")[[1]]]}. With
#' \code{ref = "tributaries"}, the attribute \code{order} holds the order of
#' each tributary (1 for the trunk streams, 2 for their tributaries, and so
#' on). With \code{ref = "labels"}, the attribute \code{labels} holds the label
#' of each stream.
#'
#' @details
#' In MATLAB, the tributaries of a stream include the nodes of the trunk that
#' two neighboring confluences share. Here, a tributary only has the edges that
#' start in nodes outside the trunk, so every edge of the network belongs to
#' exactly one tributary, even if two tributaries join at neighboring cells.
#'
#' @seealso \code{\link{subgraph}}, \code{\link{klargestconncomps}},
#' \code{\link{trunk}}, \code{\link{streampoi}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#'
#' # One stream network per drainage basin
#' L <- STREAMobj2list(S)
#' length(L)
#' z <- terra::values(DEM, mat = FALSE)[S$IXgrid]
#' zb <- z[attr(L, "nodes")[[1]]] # elevations of the nodes of the first basin
#'
#' # Tributaries and their order
#' Lt <- STREAMobj2list(S, "tributaries")
#' table(attr(Lt, "order"))
#'
#' # Reaches of 500 m
#' Ls <- STREAMobj2list(S, "segments", seglength = 500)
#' length(Ls)
#'
#' @export
STREAMobj2list <- function(s,
                           ref = c("outlets", "channelheads", "tributaries",
                                   "segments", "labels", "split"),
                           n = NULL,
                           seglength = NULL,
                           labels = NULL,
                           at = NULL) {
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  ref <- match.arg(ref)

  # Each of these arguments belongs to one value of 'ref'
  used <- c(outlets = "n", segments = "seglength", labels = "labels",
            split = "at")
  given <- c(n = !is.null(n), seglength = !is.null(seglength),
             labels = !is.null(labels), at = !is.null(at))
  own <- if (ref %in% names(used)) used[[ref]] else ""
  wrong <- names(given)[given & names(given) != own]
  if (length(wrong) > 0) {
    stop("'", wrong[1], "' is not used with ref = \"", ref, "\".",
         call. = FALSE)
  }
  if (ref == "labels" && is.null(labels)) {
    stop("ref = \"labels\" needs 'labels'.", call. = FALSE)
  }
  if (ref == "split" && is.null(at)) {
    stop("ref = \"split\" needs 'at'.", call. = FALSE)
  }
  if (!is.null(n) && !(is.numeric(n) && length(n) == 1 && !is.na(n) &&
                       n >= 1 && n == round(n))) {
    stop("'n' must be a positive whole number.", call. = FALSE)
  }
  if (!is.null(seglength) && !(is.numeric(seglength) &&
                               length(seglength) == 1 && !is.na(seglength) &&
                               seglength > 0)) {
    stop("'seglength' must be a positive number.", call. = FALSE)
  }

  if (length(s$source) == 0) {
    return(structure(list(), nodes = list()))
  }

  if (ref == "tributaries") {
    trib <- .list_tributaries(s, 1L)
    res <- lapply(trib, `[[`, "s")
    return(structure(res,
                     nodes = lapply(res, function(x) match(x$IXgrid, s$IXgrid)),
                     order = vapply(trib, `[[`, integer(1), "order")))
  }

  groups <- switch(
    ref,
    outlets = .edge_groups_outlets(s, n),
    channelheads = .edge_groups_channelheads(s),
    segments = {
      if (is.null(seglength)) seglength <- 20 * s$cellsize
      lab <- .label_reach(s, seglength)
      split(seq_along(s$source), lab[s$source + 1L])
    },
    labels = {
      lab <- ezgetnal(s, labels)
      split(seq_along(s$source), lab[s$source + 1L])
    },
    split = split(seq_along(s$source), .label_split(s, at)[s$source + 1L])
  )

  parts <- lapply(unname(groups), .edge_subgraph, s = s)
  res <- structure(lapply(parts, `[[`, "s"),
                   nodes = lapply(parts, `[[`, "nodes"))
  if (ref == "labels") {
    attr(res, "labels") <- as.numeric(names(groups))
  }
  res
}

# STREAMobj with the given edges (indices) and the nodes they connect. The
# order of the nodes and edges is that of `s`, so edges remain topologically
# sorted. Returns the stream and the indices of its nodes in `s`.
.edge_subgraph <- function(s, edges) {
  edges <- sort(edges)
  src <- s$source[edges] + 1L
  tgt <- s$target[edges] + 1L
  nodes <- sort(unique(c(src, tgt)))
  out <- s
  out$IXgrid <- s$IXgrid[nodes]
  out$source <- match(src, nodes) - 1L
  out$target <- match(tgt, nodes) - 1L
  list(s = out, nodes = nodes)
}

# Edges of the trees of a network, with the n largest trees first
.edge_groups_outlets <- function(s, n) {
  lab <- conncomps(s)
  groups <- split(seq_along(s$source), lab[s$source + 1L])
  if (!is.null(n)) {
    sizes <- tabulate(lab[lab > 0], nbins = max(lab))
    ord <- order(sizes, decreasing = TRUE)
    ord <- ord[sizes[ord] > 0][seq_len(min(n, length(groups)))]
    groups <- groups[as.character(ord)]
  }
  groups
}

# Edges of the stream from each channelhead to the outlet
.edge_groups_channelheads <- function(s) {
  nn <- length(s$IXgrid)
  ne <- length(s$source)
  heads <- which(streampoi(s, "channelheads"))
  out_edge <- integer(nn)
  out_edge[s$source + 1L] <- seq_len(ne)
  next_node <- integer(nn)
  next_node[s$source + 1L] <- s$target + 1L
  # number of edges between each node and its outlet
  steps <- as.integer(round(.stream_traverse(
    "wrap_traverse_up_f32_max_add", s, numeric(nn), rep(1, ne))))
  lapply(heads, function(h) {
    e <- integer(steps[h])
    v <- h
    for (i in seq_along(e)) {
      e[i] <- out_edge[v]
      v <- next_node[v]
    }
    e
  })
}

# Trunk stream and tributaries of each tree, with their order
.list_tributaries <- function(s, order) {
  res <- list()
  for (comp in STREAMobj2list(s, "outlets")) {
    trunk_s <- trunk(comp)
    on_trunk <- comp$IXgrid %in% trunk_s$IXgrid
    res[[length(res) + 1L]] <- list(s = trunk_s, order = order)
    e <- which(!on_trunk[comp$source + 1L])
    if (length(e) > 0) {
      res <- c(res, .list_tributaries(.edge_subgraph(comp, e)$s, order + 1L))
    }
  }
  res
}

# Label each node with the reach it belongs to: reaches end at confluences and
# are cut so that they are at most `seglength` long.
.label_reach <- function(s, seglength) {
  nn <- length(s$IXgrid)
  # A reach is labelled from its downstream end, the node upstream of a
  # confluence or an outlet
  start <- streampoi(s, c("bconfluences", "outlets"))
  label <- cumsum(start) * start
  label <- .fill_labels_upstream(s, label)
  none <- label == 0
  label[none] <- max(label, 0) + seq_len(sum(none))

  if (is.finite(seglength)) {
    d <- stream_distance(s, "from_outlet")
    dd <- d - stats::ave(d, label, FUN = min)
    maxd <- stats::ave(dd, label, FUN = max)
    nseg <- ifelse(maxd < seglength, 1, ceiling(maxd / seglength))
    step <- maxd / nseg
    k <- floor(dd / step)
    k[nseg == 1 | !is.finite(k)] <- 0
    # comparison with the edges of the bins, as histcounts does
    k <- k + (dd >= (k + 1) * step) - (dd < k * step)
    sub <- pmin(pmax(k, 0) + 1, nseg)
    key <- label * (max(sub) + 1) + sub
    label <- match(key, sort(unique(key)))
  }
  label
}

# Nodes without a label (0) get the label of their downstream neighbor
.fill_labels_upstream <- function(s, label) {
  keep <- label[s$source + 1L] == 0
  .C(
    "wrap_propagatevaluesupstream_f64",
    dataR = as.double(label),
    sourceR = as.integer(s$source[keep]),
    targetR = as.integer(s$target[keep]),
    edge_countR = as.integer(sum(keep))
  )$dataR
}

# Labels of the nodes that result from splitting the network at `at`
.label_split <- function(s, at) {
  if (is.matrix(at) || is.data.frame(at)) {
    at <- as.matrix(at)
    if (ncol(at) != 2) {
      stop("'at' must be cell numbers or a matrix with the columns x and y.",
           call. = FALSE)
    }
    at <- terra::cellFromXY(s$raster, at)
  }
  if (!is.numeric(at)) {
    stop("'at' must be cell numbers or a matrix with the columns x and y.",
         call. = FALSE)
  }
  marked <- s$IXgrid %in% at
  if (!any(marked)) {
    stop("None of the locations in 'at' is on the stream network.",
         call. = FALSE)
  }
  deg <- .stream_degree(s)
  outlet <- deg$outdegree == 0 & deg$indegree > 0
  head <- deg$indegree == 0 & deg$outdegree > 0
  src <- s$source + 1L
  tgt <- s$target + 1L

  # A new stream starts at each node whose downstream neighbor is a split
  # location (an outlet cannot be one) and at each outlet
  start <- logical(length(marked))
  start[src] <- (marked & !outlet)[tgt]
  start[outlet] <- TRUE
  start[head] <- FALSE
  label <- cumsum(start) * start
  label <- .fill_labels_upstream(s, label)
  label[label == 0] <- NA
  label
}
