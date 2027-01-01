#' Create instance of a STREAMobj
#'
#' @description
#' \code{STREAMobj} is the constructor for the STREAMobj. A STREAMobj represents a
#' stream (river) network as a directed graph whose nodes are the pixels of a
#' grid that belong to the network and whose edges connect each pixel to its
#' downstream neighbor. The network is derived from a FLOWobj, either by
#' thresholding the upslope area or from explicit stream pixels or channel
#' heads.
#'
#' @param fd FLOWobj
#'
#' The flow directions from which the stream network is derived.
#'
#' @param units character, optional
#'
#' Units of \code{threshold}. One of \code{"pixels"} (default), \code{"mapunits"}, \code{"m2"} or
#' \code{"km2"}. \code{"mapunits"} requires a projected coordinate system.
#'
#' @param threshold numeric scalar or grid, optional
#'
#' Upslope area threshold. A pixel belongs to the network if its upslope area
#' is at least \code{threshold}. The threshold can be a single number or a
#' SpatRaster or matrix aligned with the FLOWobj. If it is 0 (default), the
#' threshold is \code{floor(((nrow + ncol) \%/\% 2)^2 * 0.01)} pixels.
#'
#' @param stream_pixels SpatRaster or matrix, optional
#'
#' Grid in which non-zero pixels belong to the stream network. If supplied,
#' \code{threshold} and \code{channelheads} are ignored.
#'
#' @param channelheads SpatRaster, matrix or two-column matrix,
#' optional
#'
#' Channel heads from which the network is built. The network consists of all
#' pixels downstream of the channel heads. Either a grid in which non-zero
#' pixels are channel heads, or a matrix with one row per channel head and the
#' (1-based) row and column of the pixel in its two columns. Ignored if
#' \code{stream_pixels} is supplied.
#'
#' @return STREAMobj
#'
#' A list with the components
#' \describe{
#'   \item{\code{IXgrid}}{Cell number of each node in the grid from which the
#'   network was derived. Like the cell numbers of terra, they are 1-based and
#'   count along the rows, starting in the upper left corner, so that they can
#'   be used with \code{terra::xyFromCell()} and \code{terra::cellFromXY()}.
#'   The nodes are sorted by cell number.}
#'   \item{\code{source}, \code{target}}{0-based node indices of the upstream and
#'   downstream end of each edge. Edges are topologically sorted from upstream
#'   to downstream.}
#'   \item{\code{raster}}{An empty SpatRaster that stores the spatial information
#'   of the underlying grid.}
#'   \item{\code{cellsize}}{The cell size of the grid.}
#' }
#'
#' @details
#' Node attribute lists (NALs) are numeric vectors with one value per node.
#' Edge attribute lists have one value per edge. The edge list (\code{source}
#' and \code{target}) is 0-based like in FLOWobj, because it is passed to
#' libtopotoolbox. All cell numbers, such as \code{IXgrid}, and all other
#' functions that take or return ordinary R vectors, matrices or grids use R's
#' usual 1-based indexing.
#'
#' If \code{stream_pixels} or \code{channelheads} are supplied, isolated pixels without
#' any connection to another stream pixel are kept as nodes. Use \code{\link{clean}} to
#' remove them.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' S
#' plot(DEM)
#' plot(S, add = TRUE, col = "red")
#'
#' @export
STREAMobj <- function(fd,
                      units = "pixels",
                      threshold = 0,
                      stream_pixels = NULL,
                      channelheads = NULL) {
  if (!inherits(fd, "FLOWobj")) {
    stop("'fd' must be a FLOWobj.", call. = FALSE)
  }
  .require_single_flow(fd, "STREAMobj")
  dims <- dim_cr(fd) # ncol, nrow
  ncells <- prod(dims)
  cs <- terra::xres(fd$raster)

  w <- NULL
  if (!is.null(stream_pixels)) {
    if (!identical(threshold, 0) && !identical(threshold, 0L)) {
      warning("'stream_pixels' was supplied, so 'threshold' is ignored.",
              call. = FALSE)
    }
    w <- ezgetnal(fd, stream_pixels)
    w <- !is.na(w) & w != 0
  } else if (!is.null(channelheads)) {
    ch <- .stream_channelheads_mask(fd, channelheads)
    marked <- .C(
      "wrap_traverse_down_u32_or_and",
      outputR = as.integer(ch),
      inputR = rep(1L, length(fd$source)),
      sourceR = as.integer(fd$source),
      targetR = as.integer(fd$target),
      node_countR = as.integer(ncells),
      edge_countR = as.integer(length(fd$source))
    )$outputR
    w <- marked > 0
  } else {
    cell_area <- switch(
      units,
      pixels = 1,
      m2 = cs^2,
      km2 = (cs * 0.001)^2,
      mapunits = {
        if (terra::is.lonlat(fd$raster)) {
          stop("Units 'mapunits' require a projected coordinate system.",
               call. = FALSE)
        }
        cs^2
      },
      stop("Invalid units '", units, "'. Expected one of 'pixels', ",
           "'mapunits', 'm2', 'km2'.", call. = FALSE)
    )
    if (is.numeric(threshold) && length(threshold) == 1 && threshold == 0) {
      avg <- (dims[1] + dims[2]) %/% 2
      threshold <- floor(avg^2 * 0.01)
    }
    thr <- ezgetnal(fd, threshold) / cell_area
    acc <- get_grid_data(flowacc(fd))$z
    w <- !is.na(acc) & acc >= thr
  }

  # Renumber the nodes. An edge belongs to the network if both of its ends do.
  ix <- cumsum(w) - 1L
  keep <- w[fd$source + 1L] & w[fd$target + 1L]

  s <- list(IXgrid = as.integer(which(w)),
            source = as.integer(ix[fd$source[keep] + 1L]),
            target = as.integer(ix[fd$target[keep] + 1L]),
            raster = fd$raster,
            cellsize = cs)
  class(s) <- "STREAMobj"
  s
}

# Create a mask (row-major vector) of channel heads
.stream_channelheads_mask <- function(fd, channelheads) {
  dims <- dim_cr(fd)
  is_grid <- inherits(channelheads, "SpatRaster") ||
    (is.matrix(channelheads) &&
       identical(dim(channelheads), as.integer(rev(dims))))
  if (is_grid) {
    ch <- ezgetnal(fd, channelheads)
    return(as.integer(!is.na(ch) & ch != 0))
  }
  if (!(is.matrix(channelheads) && ncol(channelheads) == 2)) {
    stop("'channelheads' must be a grid or a two-column matrix of row and ",
         "column indices.", call. = FALSE)
  }
  rows <- channelheads[, 1]
  cols <- channelheads[, 2]
  if (any(rows < 1 | rows > dims[2] | cols < 1 | cols > dims[1])) {
    stop("'channelheads' contains indices outside of the grid.", call. = FALSE)
  }
  ch <- integer(prod(dims))
  ch[(rows - 1) * dims[1] + cols] <- 1L
  ch
}

#' @export
print.STREAMobj <- function(x, ...) {
  poi <- function(type) sum(streampoi(x, type))
  cat("STREAMobj\n")
  cat("  Nodes:         ", length(x$IXgrid), "\n", sep = "")
  cat("  Edges:         ", length(x$source), "\n", sep = "")
  cat("  Channel heads: ", poi("channelheads"), "\n", sep = "")
  cat("  Outlets:       ", poi("outlets"), "\n", sep = "")
  cat("  Confluences:   ", poi("confluences"), "\n", sep = "")
  cat("  Grid (rows x cols): ", terra::nrow(x$raster), " x ",
      terra::ncol(x$raster), "\n", sep = "")
  invisible(x)
}

#' STREAMobj dimensions
#'
#' @description
#' \code{dim_cr.STREAMobj} computes the dimensions of the underlying grid of the
#' STREAMobj in the correct order for libtopotoolbox.
#'
#' @param x STREAMobj
#'
#' @return numeric vector
#'
#' Number of columns and rows of the grid
#'
#' @export
dim_cr.STREAMobj <- function(x) {
  c(terra::ncol(x$raster), terra::nrow(x$raster))
}

# 1-based row and column of nodes
.stream_rowcol <- function(s, cells = s$IXgrid) {
  nc <- terra::ncol(s$raster)
  list(row = (cells - 1L) %/% nc + 1L, col = (cells - 1L) %% nc + 1L)
}

#' Unravel indices
#'
#' @description
#' \code{unravel_index.STREAMobj} unravels the provided linear (0-based, row-major)
#' pixel indices into row and column indices.
#'
#' @param ttobj STREAMobj
#'
#' @param idxs vector
#'
#' Linear pixel indices to convert to grid indices
#'
#' @return n x 2 matrix
#'
#' 0-based row and column indices of the provided linear indices, in the same
#' convention as \code{unravel_index.FLOWobj}.
#'
#' @export
unravel_index.STREAMobj <- function(ttobj, idxs) {
  nc <- terra::ncol(ttobj$raster)
  cbind(row = idxs %/% nc, col = idxs %% nc)
}

#' Unravel source indices
#'
#' @description
#' \code{source_indices.STREAMobj} computes row and column indices of the source
#' pixels of each edge in the stream network.
#'
#' @param ttobj STREAMobj
#'
#' @return n x 2 matrix
#'
#' 0-based row and column indices of the source pixel of each edge.
#'
#' @export
source_indices.STREAMobj <- function(ttobj) {
  unravel_index(ttobj, ttobj$IXgrid[ttobj$source + 1L] - 1L)
}

#' Unravel target indices
#'
#' @description
#' \code{target_indices.STREAMobj} computes row and column indices of the target
#' pixels of each edge in the stream network.
#'
#' @param ttobj STREAMobj
#'
#' @return n x 2 matrix
#'
#' 0-based row and column indices of the target pixel of each edge.
#'
#' @export
target_indices.STREAMobj <- function(ttobj) {
  unravel_index(ttobj, ttobj$IXgrid[ttobj$target + 1L] - 1L)
}

#' Node indices
#'
#' @description
#' \code{node_indices} computes row and column indices of the nodes of a stream
#' network.
#'
#' @param ttobj STREAMobj
#'
#' @return n x 2 matrix
#'
#' 0-based row and column indices of each node, in the same convention as
#' \code{\link{source_indices}} and \code{\link{target_indices}}.
#'
#' @export
node_indices <- function(ttobj) {
  if (!inherits(ttobj, "STREAMobj")) {
    stop("'ttobj' must be a STREAMobj.", call. = FALSE)
  }
  unravel_index(ttobj, ttobj$IXgrid - 1L)
}

#' STREAMobj node attribute list
#'
#' @description
#' Retrieve a node attribute list (NAL), a vector with one value per node of
#' the stream network.
#'
#' @param ttobj STREAMobj
#'
#' @param k SpatRaster, matrix, vector or scalar
#'
#' The object from which node values are extracted. If \code{k} is a SpatRaster,
#' SpatRaster or matrix aligned with the underlying grid, the values at the
#' nodes are extracted. If \code{k} is a vector with one value per node, it is
#' returned unchanged. If \code{k} is a scalar, a vector with the right length
#' filled with \code{k} is returned.
#'
#' @return numeric vector
#'
#' @export
ezgetnal.STREAMobj <- function(ttobj, k) {
  nn <- length(ttobj$IXgrid)
  if (inherits(k, "SpatRaster")) {
    if (!validatealignment(ttobj$raster, k)) {
      stop("Grid 'k' is not aligned with the STREAMobj.", call. = FALSE)
    }
    z <- get_grid_data(k)$z
    return(z[ttobj$IXgrid])
  }
  if (is.matrix(k)) {
    if (!identical(dim(k), as.integer(rev(dim_cr(ttobj))))) {
      stop("Matrix 'k' does not match the grid dimensions.", call. = FALSE)
    }
    return(c(t(k))[ttobj$IXgrid])
  }
  if (length(k) == 1) {
    return(rep(k, nn))
  }
  if (length(k) != nn) {
    stop("'k' must be a scalar, a grid, or have one value per node.",
         call. = FALSE)
  }
  as.vector(k)
}

#' Node coordinates
#'
#' @description
#' \code{node_coordinates} returns the x and y coordinates of the nodes of a stream
#' network.
#'
#' @param s STREAMobj
#'
#' @return matrix
#'
#' A matrix with columns \code{x} and \code{y} and one row per node.
#'
#' @export
node_coordinates <- function(s) {
  rc <- .stream_rowcol(s)
  cbind(x = terra::xFromCol(s$raster, rc$col),
        y = terra::yFromRow(s$raster, rc$row))
}

#' Convert a STREAMobj to a SpatRaster
#'
#' @description
#' \code{STREAMobj2SpatRaster} writes the stream network, or a node attribute
#' list, into a \code{SpatRaster} with the geometry of the underlying grid.
#'
#' @param s STREAMobj
#'
#' @param nal SpatRaster, matrix, vector or scalar, optional
#'
#' Node attribute list to write into the grid. If \code{NULL} (default), the
#' grid is 1 at all pixels connected by the network and 0 elsewhere.
#' Otherwise the grid holds the values of \code{nal} at the nodes and
#' \code{NA} elsewhere.
#'
#' @return SpatRaster
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' mask <- STREAMobj2SpatRaster(S)
#' order <- STREAMobj2SpatRaster(S, streamorder(S))
#' plot(order)
#'
#' @export
STREAMobj2SpatRaster <- function(s, nal = NULL) {
  ncells <- prod(dim_cr(s))
  if (is.null(nal)) {
    z <- numeric(ncells)
    nodes <- unique(c(s$IXgrid[s$source + 1L], s$IXgrid[s$target + 1L]))
    z[nodes] <- 1
  } else {
    z <- rep(NA_real_, ncells)
    z[s$IXgrid] <- ezgetnal(s, nal)
  }
  r <- s$raster
  terra::values(r) <- z
  r
}

#' Coordinates of the segments of a stream network
#'
#' @description
#' \code{STREAMobj2XY} splits a stream network into continuous segments and
#' returns their coordinates. Every segment starts at a channel head and
#' follows the flow downstream until it reaches an outlet or a pixel that is
#' already part of another segment, which it includes. Segments therefore join
#' at confluences, and there is one segment per channel head.
#'
#' @param s STREAMobj
#'
#' @param data list of two node attribute lists, optional
#'
#' A list \code{list(x, y)} of two node attribute lists (or a matrix or data
#' frame with two columns) that are used as x and y coordinates, instead of the
#' geographic coordinates of the nodes. A single node attribute list is not
#' accepted, because it has no meaning as coordinates: to plot it against the
#' distance, use \code{list(stream_distance(s), z)}, see \code{\link{plotdz}}.
#'
#' @return list
#'
#' A list of two-column matrices (\code{x}, \code{y}), one per segment.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' S <- STREAMobj(FLOWobj(DEM), threshold = 1000)
#' # map coordinates
#' xy <- STREAMobj2XY(S)
#' # distance from the outlet and elevation
#' dz <- STREAMobj2XY(S, list(stream_distance(S), ezgetnal(S, DEM)))
#'
#' @export
STREAMobj2XY <- function(s, data = NULL) {
  if (is.null(data)) {
    xy <- node_coordinates(s)
    xs <- xy[, 1]
    ys <- xy[, 2]
  } else {
    if (is.matrix(data) || is.data.frame(data)) {
      data <- as.list(as.data.frame(data))
    }
    if (!is.list(data) || length(data) != 2) {
      stop("'data' must be a list of two node attribute lists, ",
           "list(x, y), not a single vector. For example, use ",
           "list(stream_distance(s), z) to get distance and elevation.",
           call. = FALSE)
    }
    xs <- ezgetnal(s, data[[1]])
    ys <- ezgetnal(s, data[[2]])
  }
  nn <- length(s$IXgrid)
  # Every node has at most one downstream neighbor
  downstream <- rep(-1L, nn)
  downstream[s$source + 1L] <- s$target
  visited <- logical(nn)
  segments <- vector("list", length(s$source))
  nseg <- 0L
  for (src in s$source) {
    if (visited[src + 1L]) next
    path <- integer(0)
    u <- src
    repeat {
      path[length(path) + 1L] <- u
      if (visited[u + 1L]) break
      visited[u + 1L] <- TRUE
      v <- downstream[u + 1L]
      if (v < 0L) break
      u <- v
    }
    nseg <- nseg + 1L
    segments[[nseg]] <- cbind(x = xs[path + 1L], y = ys[path + 1L])
  }
  segments[seq_len(nseg)]
}

#' Plot a STREAMobj
#'
#' @description
#' Plots the stream network as lines.
#'
#' @param x STREAMobj
#'
#' @param add logical, optional
#'
#' If \code{TRUE}, the network is added to the current plot, for example to a
#' plotted SpatRaster. Defaults to \code{FALSE}, which starts a new plot that covers
#' the extent of the underlying grid.
#'
#' @param ... Further arguments. Arguments of the plot, such as \code{main},
#' \code{sub}, \code{xlab}, \code{ylab}, \code{xlim}, \code{ylim} or
#' \code{asp}, are used when a new plot is started and are ignored if
#' \code{add = TRUE}. All others are passed to \code{\link[graphics]{lines}},
#' such as \code{col} or \code{lwd}.
#'
#' @return \code{x}, invisibly
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' plot(S, main = "Stream network")
#' plot(DEM)
#' plot(S, add = TRUE, col = "blue")
#'
#' @exportS3Method graphics::plot
plot.STREAMobj <- function(x, add = FALSE, ...) {
  dots <- .split_plot_args(list(...))
  if (!add) {
    e <- as.vector(terra::ext(x$raster))
    .new_plot(list(xlim = e[1:2], ylim = e[3:4], asp = 1,
                   xlab = "x", ylab = "y"), dots$plot)
  }
  do.call(.stream_lines, c(list(STREAMobj2XY(x)), dots$other))
  invisible(x)
}

# Arguments that belong to the plot (title, axes, limits), not to the lines
.plot_arg_names <- c("main", "sub", "xlab", "ylab", "xlim", "ylim", "asp",
                     "axes", "frame.plot", "log", "xaxs", "yaxs", "las",
                     "cex.main", "col.main", "font.main", "cex.sub",
                     "col.sub", "font.sub", "cex.lab", "col.lab", "font.lab",
                     "cex.axis", "col.axis", "font.axis")

# Split a list of arguments into those for plot() and all others
.split_plot_args <- function(dots) {
  is_plot <- names(dots) %in% .plot_arg_names
  list(plot = dots[is_plot], other = dots[!is_plot])
}

# Start an empty plot with default arguments that the user can override
.new_plot <- function(defaults, user) {
  for (nm in names(user)) defaults[nm] <- list(user[[nm]])
  args <- defaults
  do.call(graphics::plot, c(list(NA), args))
}

# Draw segments with a single call to lines()
.stream_lines <- function(segments, ...) {
  if (length(segments) == 0) return(invisible(NULL))
  xy <- do.call(rbind, lapply(segments, function(m) rbind(m, NA_real_)))
  graphics::lines(xy[, 1], xy[, 2], ...)
}

#' Plot a node attribute list against distance
#'
#' @description
#' \code{plotdz} plots a node attribute list, such as elevation, along the stream
#' network against the distance from the outlet (long profile).
#'
#' @param s STREAMobj
#'
#' @param z SpatRaster, matrix or vector
#'
#' The node attribute list for the y axis.
#'
#' @param distance SpatRaster, matrix or vector, optional
#'
#' The node attribute list for the x axis. Defaults to the distance from the
#' outlet.
#'
#' @param add logical, optional
#'
#' Add to the current plot? Defaults to \code{FALSE}.
#'
#' @param dunit character, optional
#'
#' Distance unit, \code{"m"} (default) or \code{"km"}.
#'
#' @param doffset numeric, optional
#'
#' Offset added to the distance, in \code{dunit}.
#'
#' @param ... Further arguments. Arguments of the plot, such as \code{main},
#' \code{sub}, \code{xlab}, \code{ylab}, \code{xlim} or \code{ylim}, are
#' used when a new plot is started and are ignored if \code{add = TRUE}. All
#' others are passed to \code{\link[graphics]{lines}}.
#'
#' @return \code{s}, invisibly
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' plotdz(S, DEM, dunit = "km")
#'
#' @export
plotdz <- function(s, z, distance = NULL, add = FALSE, dunit = "m",
                   doffset = 0, ...) {
  if (!dunit %in% c("m", "km")) {
    stop("'dunit' must be one of 'm' or 'km'.", call. = FALSE)
  }
  z <- ezgetnal(s, z)
  dist <- if (is.null(distance)) {
    stream_distance(s)
  } else {
    ezgetnal(s, distance)
  }
  if (dunit == "km") dist <- dist / 1000
  dist <- dist + doffset
  dots <- .split_plot_args(list(...))
  if (!add) {
    .new_plot(list(xlim = range(dist), ylim = range(z, na.rm = TRUE),
                   xlab = paste0("Distance (", dunit, ")"), ylab = "z"),
              dots$plot)
  }
  do.call(.stream_lines, c(list(STREAMobj2XY(s, list(dist, z))), dots$other))
  invisible(s)
}
