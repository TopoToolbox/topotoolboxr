#' Map values from a node-attribute list to the grid
#'
#' @description
#' \code{mapfromnal} maps the values of a node-attribute list of a stream
#' network to the cells of a grid. Each cell gets the value of the stream
#' node that is nearest along its flow path downstream. This is useful, for
#' example, to assign properties of the river, such as the steepness or the
#' elevation of the stream, to the hillslopes that drain to it.
#'
#' @param fd FLOWobj
#'
#' The flow network, a D8 or a D-infinity FLOWobj.
#'
#' @param s STREAMobj
#'
#' A stream network on the grid of \code{fd}, usually derived from it. A
#' stream network is derived from a D8 FLOWobj. It can be combined with a
#' D-infinity FLOWobj of the same grid.
#'
#' @param nal numeric or SpatRaster
#'
#' A node-attribute list of \code{s} (a vector with one value per node), or a
#' grid that is aligned with the stream network.
#'
#' @return SpatRaster
#'
#' A single-layer grid with the geometry of \code{fd}. Cells with no stream
#' node downstream, for example small catchments along the edges of the DEM,
#' are \code{NA}.
#'
#' @details
#' With a D8 FLOWobj, the value of a cell is exactly the value of the first
#' stream node on its flow path. With a D-infinity FLOWobj, the flow of a cell
#' is split between several neighbors, and the first stream nodes on the paths
#' differ. The value is then the average of the values of these nodes,
#' weighted by the fractions of the flow that reach them. Only the part of the
#' flow that reaches the stream counts. This average is computed in single
#' precision.
#'
#' @seealso \code{\link{STREAMobj}}, \code{\link{dependencemap}},
#' \code{\link{flowdistance}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' A <- flowacc(FD)
#' # The flow accumulation of the stream that each cell drains to
#' V <- mapfromnal(FD, S, A)
#' plot(log10(V))
#'
#' @export
mapfromnal <- function(fd, s, nal) {
  if (!inherits(fd, "FLOWobj")) {
    stop("'fd' must be a FLOWobj.", call. = FALSE)
  }
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  if (!validatealignment(fd$raster, s$raster)) {
    stop("'s' is not on the same grid as 'fd'.", call. = FALSE)
  }
  v <- as.numeric(ezgetnal(s, nal))
  ncell <- prod(dim_cr(fd))
  src <- fd$source + 1L
  tgt <- fd$target + 1L

  # Stream nodes keep their values: their edges do not take part
  is_stream <- logical(ncell)
  is_stream[s$IXgrid] <- TRUE
  out <- rep(NA_real_, ncell)

  if (!.is_dinf(fd)) {
    keep <- !is_stream[src]
    id <- numeric(ncell)
    id[s$IXgrid] <- seq_along(s$IXgrid)
    id <- .C(
      "wrap_propagatevaluesupstream_f64",
      dataR = id,
      sourceR = as.integer(fd$source[keep]),
      targetR = as.integer(fd$target[keep]),
      edge_countR = as.integer(sum(keep))
    )$dataR
    found <- id > 0
    out[found] <- v[id[found]]
  } else {
    # Cells that drain into the stream. Flow that leaves this area is
    # ignored, and the rest of the fractions are rescaled to one.
    dep <- .fd_propagate(fd, as.integer(is_stream), "up")
    keep <- !is_stream[src] & dep[src] & dep[tgt]
    frac <- fd$fraction[keep]
    from <- src[keep]
    to <- tgt[keep]
    total <- numeric(ncell)
    rs <- rowsum(frac, from)
    total[as.integer(rownames(rs))] <- rs[, 1]
    w <- frac / total[from]

    val <- numeric(ncell)
    val[s$IXgrid] <- v
    # value[from] = sum(w * value[to]): a flow accumulation on the reversed
    # network
    acc <- .C(
      "wrap_traverse_down_f32_add_mul",
      accR = as.single(val),
      fractionR = as.single(rev(w)),
      sourceR = as.integer(rev(to) - 1L),
      targetR = as.integer(rev(from) - 1L),
      edge_countR = as.integer(length(w)),
      NAOK = TRUE
    )$accR
    out[dep] <- as.numeric(acc)[dep]
  }

  r <- .fd_raster(fd, out)
  names(r) <- "value"
  r
}
