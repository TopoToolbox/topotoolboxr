#' Flow distance along the flow network
#'
#' @description
#' \code{flowdistance} calculates the horizontal distance along the flow
#' network of a \code{FLOWobj}. Without seed locations it gives the distance
#' from the outlets (upstream, the default) or from the ridges (downstream,
#' the flow length). With seed locations, the distance is measured from the
#' seeds. Cells that cannot be reached from a seed are \code{NA}.
#'
#' @param fd FLOWobj
#'
#' @param seeds optional
#'
#' The seed locations: a STREAMobj that is aligned with \code{fd} (its nodes
#' are the seeds), a logical SpatRaster or matrix that marks the seeds (cells
#' that are not zero or missing are seeds), or a numeric vector of cell
#' numbers (as returned by \code{terra::cellFromXY}, \code{getoutlets} or
#' \code{streampoi(s, outformat = "ix")}).
#'
#' @param xy matrix or data.frame, optional
#'
#' Seed locations as a two column matrix of x- and y-coordinates. Use either
#' \code{seeds} or \code{xy}.
#'
#' @param direction character, optional
#'
#' \code{"upstream"} (default) measures the distance against the flow
#' direction from the seeds. Since each cell drains to exactly one cell, this
#' is the distance to the nearest seed downstream. \code{"downstream"} (the
#' same as \code{"maxdownstream"}) is the maximum distance along the flow
#' network from any seed. \code{"mindownstream"} is the minimum distance and
#' requires seeds.
#'
#' @return SpatRaster with the distance in the units of the grid, on the grid
#' of \code{fd}.
#'
#' @details
#' Distances are the lengths of the edges of the flow network: the cell size
#' for edges between cells that share a side and the cell size times the
#' square root of two for diagonal edges. The downstream distances are
#' computed in single precision, as in the MATLAB version of TopoToolbox.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#'
#' # Distance from the outlets
#' D <- flowdistance(FD)
#'
#' # Distance to the stream network
#' S <- STREAMobj(FD, threshold = 1000)
#' DS <- flowdistance(FD, S)
#'
#' # Maximum downstream distance from three locations
#' xy <- terra::xyFromCell(DEM, c(100000, 250000, 400000))
#' DD <- flowdistance(FD, xy = xy, direction = "downstream")
#'
#' @export
flowdistance <- function(fd, seeds = NULL, xy = NULL,
                         direction = "upstream") {
  if (!inherits(fd, "FLOWobj")) {
    stop("'fd' must be a FLOWobj.", call. = FALSE)
  }
  dirs <- c("upstream", "downstream", "maxdownstream", "mindownstream")
  if (!(is.character(direction) && length(direction) == 1)) {
    stop("'direction' must be one of ", paste0("'", dirs, "'", collapse = ", "),
         ".", call. = FALSE)
  }
  direction <- dirs[pmatch(direction, dirs)]
  if (is.na(direction)) {
    stop("'direction' must be one of ", paste0("'", dirs, "'", collapse = ", "),
         ".", call. = FALSE)
  }
  n <- prod(dim_cr(fd))
  seed <- .fd_seed_cells(fd, seeds, xy, n)
  w <- .fd_edge_distance(fd)

  if (direction == "upstream") {
    d <- .fd_upstream_distance(fd, seed, w, n)
  } else {
    if (direction == "mindownstream") {
      if (is.null(seed)) {
        stop("'direction = \"mindownstream\"' requires seeds.", call. = FALSE)
      }
      init <- rep(Inf, n)
      fname <- "wrap_traverse_down_f32_min_add"
    } else {
      init <- if (is.null(seed)) rep(0, n) else rep(-Inf, n)
      fname <- "wrap_traverse_down_f32_max_add"
    }
    if (!is.null(seed)) init[seed] <- 0
    d <- .fd_traverse(fname, fd, init, w)
    d[!is.finite(d)] <- NA_real_
  }
  .fd_raster(fd, d)
}

# Cell numbers of the seeds, or NULL if no seeds were supplied
.fd_seed_cells <- function(fd, seeds, xy, n) {
  if (!is.null(seeds) && !is.null(xy)) {
    stop("Supply either 'seeds' or 'xy', not both.", call. = FALSE)
  }
  if (!is.null(xy)) {
    if (!((is.matrix(xy) || is.data.frame(xy)) && ncol(xy) == 2)) {
      stop("'xy' must be a matrix with two columns: x and y.", call. = FALSE)
    }
    cells <- terra::cellFromXY(fd$raster, as.matrix(xy))
    if (anyNA(cells)) {
      stop("Some of the locations are outside of the grid.", call. = FALSE)
    }
    return(unique(as.integer(cells)))
  }
  if (is.null(seeds)) {
    return(NULL)
  }
  if (inherits(seeds, "STREAMobj")) {
    if (!validatealignment(fd$raster, seeds$raster)) {
      stop("The STREAMobj and the FLOWobj are not aligned.", call. = FALSE)
    }
    return(as.integer(seeds$IXgrid))
  }
  if (inherits(seeds, "SpatRaster") || is.matrix(seeds)) {
    return(which(.fd_mask(fd, seeds, "seeds")))
  }
  if (!is.numeric(seeds) || anyNA(seeds) || any(seeds != round(seeds)) ||
        any(seeds < 1 | seeds > n)) {
    stop("'seeds' must be cell numbers between 1 and ", n, ", a STREAMobj, ",
         "or a grid.", call. = FALSE)
  }
  unique(as.integer(seeds))
}

# Length of each edge of a FLOWobj: cell size, or cell size times sqrt(2) for
# diagonal edges. Source and target are 0-based, row-major cell indices.
.fd_edge_distance <- function(fd) {
  nc <- terra::ncol(fd$raster)
  cs <- terra::xres(fd$raster)
  s <- fd$source
  t <- fd$target
  diagonal <- (s %/% nc != t %/% nc) & (s %% nc != t %% nc)
  cs * ifelse(diagonal, sqrt(2), 1)
}

# Run one of the traverse functions of libtopotoolbox on the edge list
.fd_traverse <- function(fname, fd, out, input) {
  res <- .C(
    fname,
    outputR = as.single(out),
    inputR = as.single(input),
    sourceR = as.integer(fd$source),
    targetR = as.integer(fd$target),
    edge_countR = as.integer(length(fd$source)),
    NAOK = TRUE
  )$outputR
  as.numeric(res)
}

# Distance along the flow path to the first seed downstream (or to the end of
# the flow path if there are no seeds). Each cell drains to one cell only,
# so the distances are found by repeatedly doubling the length of the jumps
# along the flow paths.
.fd_upstream_distance <- function(fd, seed, w, n) {
  nxt <- seq_len(n)
  dist <- numeric(n)
  nxt[fd$source + 1L] <- fd$target + 1L
  dist[fd$source + 1L] <- w
  if (!is.null(seed)) {
    nxt[seed] <- seed
    dist[seed] <- 0
  }
  repeat {
    nxt2 <- nxt[nxt]
    dist <- dist + dist[nxt]
    if (identical(nxt2, nxt)) break
    nxt <- nxt2
  }
  if (!is.null(seed)) {
    reached <- logical(n)
    reached[seed] <- TRUE
    dist[!reached[nxt]] <- NA_real_
  }
  dist
}
