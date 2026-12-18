# Propagate a mask along the edges of a FLOWobj with the boolean (or, and)
# semiring of libtopotoolbox. `values` is an integer vector with one value per
# cell (row-major). Direction "down" passes values in flow direction, "up"
# against it.
.fd_propagate <- function(fd, values, direction) {
  .traverse_or_and(direction, values, fd, prod(dim_cr(fd)))
}

# Logical vector (row-major) of the non-zero, non-missing cells of a grid
.fd_mask <- function(fd, l, name) {
  if (!inherits(fd, "FLOWobj")) {
    stop("'fd' must be a FLOWobj.", call. = FALSE)
  }
  if (!(inherits(l, "SpatRaster") || is.matrix(l))) {
    stop("'", name, "' must be a SpatRaster or a matrix that is aligned ",
         "with the FLOWobj.", call. = FALSE)
  }
  v <- ezgetnal(fd, l)
  !is.na(v) & v != 0
}

# Write a vector (row-major) into a SpatRaster with the geometry of the FLOWobj
.fd_raster <- function(fd, values) {
  r <- fd$raster
  terra::values(r) <- values
  r
}

#' Outlets of a flow network
#'
#' @description
#' \code{getoutlets} finds the outlets of a flow network. These are the cells
#' that receive flow but have no downstream neighbor. They include internal
#' sinks as well as cells where flow leaves the DEM.
#'
#' @param fd FLOWobj
#'
#' @return integer vector
#'
#' The cell numbers of the outlets, in ascending order. Like the cell numbers
#' of terra (see \code{terra::cellFromRowCol()} and
#' \code{terra::cellFromXY()}), they are 1-based and count along the rows,
#' starting in the upper left corner.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' outlets <- getoutlets(FD)
#' length(outlets)
#'
#' # Coordinates of the outlets
#' head(terra::xyFromCell(DEM, outlets))
#'
#' @export
getoutlets <- function(fd) {
  if (!inherits(fd, "FLOWobj")) {
    stop("'fd' must be a FLOWobj.", call. = FALSE)
  }
  n <- prod(dim_cr(fd))
  deg <- .C(
    "wrap_edgelist_degree",
    indegreeR = integer(n),
    outdegreeR = integer(n),
    sourceR = as.integer(fd$source),
    targetR = as.integer(fd$target),
    node_countR = as.integer(n),
    edge_countR = as.integer(length(fd$source))
  )
  which(deg$outdegreeR == 0L & deg$indegreeR > 0L)
}

#' Delineate drainage basins
#'
#' @description
#' \code{drainagebasins} delineates the drainage basins of a flow network. Each
#' basin consists of all cells that drain to one outlet and has a unique label.
#' The outlets can be all outlets of the flow network (default), locations that
#' are given as cell numbers or coordinates, the outlets of a stream network,
#' or the outlets of the streams of a certain stream order.
#'
#' @param fd FLOWobj
#'
#' @param outlets optional
#'
#' The outlets of the basins. One of
#' \describe{
#'   \item{\code{NULL}}{(default) all outlets of the flow network, see
#'   \code{\link{getoutlets}}.}
#'   \item{a numeric vector}{cell numbers of the outlets. Like the cell numbers
#'   of terra, they are 1-based and count along the rows, see
#'   \code{terra::cellFromXY()}.}
#'   \item{a STREAMobj}{the outlets of the stream network, which must have been
#'   derived from the same grid as \code{fd}. Each connected component of the
#'   network gets its own basin.}
#'   \item{a SpatRaster or matrix}{a grid that is aligned with \code{fd}, in
#'   which the non-zero cells are the outlets. If \code{order} is supplied, the
#'   grid is instead a grid of stream orders.}
#' }
#'
#' @param xy matrix or data.frame, optional
#'
#' The outlets as coordinates: a matrix with the x and y coordinates in the
#' columns, in the coordinate reference system of \code{fd}. Use it instead of
#' \code{outlets}.
#'
#' @param order integer, optional
#'
#' A stream order. If \code{outlets} is a STREAMobj, the basins of the streams
#' with this Strahler order are delineated: the outlets are the last nodes of
#' the streams of that order before they join a stream of higher order or end.
#' If \code{outlets} is a grid of stream orders, the outlets are the cells of
#' that order whose downstream neighbor has a different order. Streams that
#' end at the edge of the grid have no outlet in this case.
#'
#' @return SpatRaster
#'
#' A grid with the geometry of \code{fd} in which each cell holds the label of
#' its drainage basin. The basins are numbered 1, 2, ... in the order of the
#' outlets (ascending cell numbers for the default, a STREAMobj or a grid).
#' Cells that do not drain to any of the outlets have the label 0.
#'
#' @details
#' Each cell gets the label of the first outlet that is found on its flow path.
#' The outlets can therefore be nested: if an outlet is upstream of another
#' one, the basin of the upstream outlet is excluded from the basin of the
#' downstream outlet. Use \code{\link{dependencemap}} for the entire upslope
#' area of locations along a river.
#'
#' The labels are arbitrary numbers. Unlike the MATLAB version, the basins of
#' the default outlets are numbered in the order of their cell numbers.
#'
#' @seealso \code{\link{getoutlets}}, \code{\link{streampoi}},
#' \code{\link{dependencemap}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#'
#' # All basins, plotted with random colors
#' basins <- drainagebasins(FD)
#' n <- max(terra::values(basins))
#' plot(basins, col = sample(rainbow(n)), legend = FALSE)
#'
#' # The basin of the largest outlet only
#' A <- flowacc(FD)
#' largest <- which.max(terra::values(A, mat = FALSE))
#' plot(drainagebasins(FD, outlets = largest) > 0)
#'
#' # The basins of the outlets of a stream network
#' S <- STREAMobj(FD, threshold = 1000)
#' plot(drainagebasins(FD, S), legend = FALSE)
#'
#' # All basins of first-order streams
#' B1 <- drainagebasins(FD, S, order = 1)
#' plot(B1 > 0)
#'
#' # Basins from coordinates
#' xy <- terra::xyFromCell(DEM, largest)
#' plot(drainagebasins(FD, xy = xy) > 0)
#'
#' @export
drainagebasins <- function(fd, outlets = NULL, xy = NULL, order = NULL) {
  if (!inherits(fd, "FLOWobj")) {
    stop("'fd' must be a FLOWobj.", call. = FALSE)
  }
  .require_single_flow(fd, "drainagebasins")
  n <- prod(dim_cr(fd))
  idx <- .fd_outlet_cells(fd, outlets, xy, order, n)

  # Each cell gets the label of the first outlet on its flow path: follow the
  # flow path downstream until an outlet or the end of the path is reached
  nxt <- seq_len(n)
  nxt[fd$source + 1L] <- fd$target + 1L
  nxt[idx] <- idx
  repeat {
    nxt2 <- nxt[nxt]
    if (identical(nxt2, nxt)) break
    nxt <- nxt2
  }
  labels <- integer(n)
  labels[idx] <- seq_along(idx)
  .fd_raster(fd, labels[nxt])
}

# Cell numbers of the outlets of the basins, see drainagebasins()
.fd_outlet_cells <- function(fd, outlets, xy, order, n) {
  if (!is.null(outlets) && !is.null(xy)) {
    stop("Supply either 'outlets' or 'xy', not both.", call. = FALSE)
  }
  if (!is.null(order)) {
    if (!(is.numeric(order) && length(order) == 1 && !is.na(order) &&
            order == round(order) && order >= 1)) {
      stop("'order' must be a single positive integer.", call. = FALSE)
    }
    if (!(inherits(outlets, "STREAMobj") || inherits(outlets, "SpatRaster") ||
            is.matrix(outlets))) {
      stop("'order' requires 'outlets' to be a STREAMobj or a grid of stream ",
           "orders.", call. = FALSE)
    }
  }

  if (!is.null(xy)) {
    if (!((is.matrix(xy) || is.data.frame(xy)) && ncol(xy) == 2)) {
      stop("'xy' must be a matrix with two columns: x and y.", call. = FALSE)
    }
    cells <- terra::cellFromXY(fd$raster, as.matrix(xy))
    if (anyNA(cells)) {
      stop("Some of the locations are outside of the grid.", call. = FALSE)
    }
    idx <- as.integer(cells)
  } else if (is.null(outlets)) {
    return(getoutlets(fd))
  } else if (inherits(outlets, "STREAMobj")) {
    if (!validatealignment(fd$raster, outlets$raster)) {
      stop("The STREAMobj and the FLOWobj are not aligned.", call. = FALSE)
    }
    if (is.null(order)) {
      idx <- streampoi(outlets, "outlets", "ix")
    } else {
      keep <- streamorder(outlets) == order
      idx <- streampoi(subgraph(outlets, keep), "outlets", "ix")
    }
  } else if (inherits(outlets, "SpatRaster") || is.matrix(outlets)) {
    if (is.null(order)) {
      idx <- which(.fd_mask(fd, outlets, "outlets"))
    } else {
      z <- ezgetnal(fd, outlets)
      of_order <- !is.na(z) & z == order
      from <- fd$source + 1L
      to <- fd$target + 1L
      idx <- from[of_order[from] & !of_order[to]]
    }
  } else {
    if (!is.numeric(outlets) || anyNA(outlets) ||
          any(outlets != round(outlets)) || any(outlets < 1 | outlets > n)) {
      stop("'outlets' must be cell numbers between 1 and ", n,
           ", a STREAMobj, or a grid.", call. = FALSE)
    }
    idx <- as.integer(outlets)
  }
  if (anyDuplicated(idx)) {
    stop("The outlets must be unique.", call. = FALSE)
  }
  as.integer(idx)
}

#' Dependence map: the upslope area of locations
#'
#' @description
#' \code{dependencemap} delineates the area that drains to specific locations:
#' all cells that are upstream of, or identical to, the cells in a mask.
#'
#' @param fd FLOWobj
#'
#' @param l SpatRaster or matrix
#'
#' A grid that is aligned with the FLOWobj. The non-zero (or \code{TRUE})
#' cells are the locations.
#'
#' @return SpatRaster
#'
#' A logical grid with the geometry of \code{fd} that is \code{TRUE} in the
#' cells that drain to at least one of the locations.
#'
#' @details
#' \code{fd} can be a D8 or a D-infinity FLOWobj. With D-infinity, a cell
#' belongs to the dependence map if any fraction of its flow reaches a
#' location.
#'
#' @seealso \code{\link{influencemap}} for the downslope area,
#' \code{\link{drainagebasins}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#'
#' # The area that drains to the cell with the largest upslope area
#' A <- flowacc(FD)
#' location <- DEM
#' terra::values(location) <- FALSE
#' terra::values(location)[which.max(terra::values(A, mat = FALSE))] <- TRUE
#' plot(dependencemap(FD, location))
#'
#' @export
dependencemap <- function(fd, l) {
  seed <- .fd_mask(fd, l, "l")
  .fd_raster(fd, .fd_propagate(fd, seed, "up") > 0)
}

#' Influence map: the downslope area of locations
#'
#' @description
#' \code{influencemap} delineates the area that is influenced by specific
#' locations: all cells that are downstream of, or identical to, the cells in a
#' mask. It is the flow path that material from the locations takes.
#'
#' @param fd FLOWobj
#'
#' @param l SpatRaster or matrix
#'
#' A grid that is aligned with the FLOWobj. The non-zero (or \code{TRUE})
#' cells are the locations.
#'
#' @return SpatRaster
#'
#' A logical grid with the geometry of \code{fd} that is \code{TRUE} in the
#' cells that are downstream of at least one of the locations.
#'
#' @details
#' \code{fd} can be a D8 or a D-infinity FLOWobj. With D-infinity, the map
#' contains every cell that receives any fraction of the flow from a location.
#'
#' @seealso \code{\link{dependencemap}} for the upslope area
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#'
#' # Where does flow from the highest cell go?
#' location <- DEM
#' terra::values(location) <- FALSE
#' terra::values(location)[which.max(terra::values(DEM, mat = FALSE))] <- TRUE
#' plot(influencemap(FD, location))
#'
#' @export
influencemap <- function(fd, l) {
  seed <- .fd_mask(fd, l, "l")
  .fd_raster(fd, .fd_propagate(fd, seed, "down") > 0)
}
