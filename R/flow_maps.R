# Propagate values along the edges of a FLOWobj with the boolean (or, and)
# semiring of libtopotoolbox. `values` is an integer vector with one value per
# cell (row-major), `weight` the value of all edges. Direction "down" passes
# values in flow direction, "up" against it. With weight = 1 only the lowest
# bit is propagated (a mask), with weight = -1 (all bits set) integer labels
# are propagated unchanged.
.fd_propagate <- function(fd, values, direction, weight = 1L) {
  fname <- if (direction == "down") {
    "wrap_traverse_down_u32_or_and"
  } else {
    "wrap_traverse_up_u32_or_and"
  }
  .C(
    fname,
    outputR = as.integer(values),
    inputR = rep(as.integer(weight), length(fd$source)),
    sourceR = as.integer(fd$source),
    targetR = as.integer(fd$target),
    node_countR = as.integer(prod(dim_cr(fd))),
    edge_countR = as.integer(length(fd$source))
  )$outputR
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
#'
#' @param fd FLOWobj
#'
#' @param outlets numeric vector, SpatRaster or matrix, optional
#'
#' The outlets of the basins. Either a vector of cell numbers (1-based and
#' counted along the rows, as in terra, see \code{terra::cellFromXY()}), or a
#' grid that is aligned with the FLOWobj, in which the non-zero cells are the
#' outlets. Defaults to \code{NULL}, which uses all outlets of the flow
#' network, see \code{\link{getoutlets}}. The outlets must not be nested: no
#' outlet may be upstream of another one. Use \code{\link{dependencemap}} for
#' the upslope area of locations along a river.
#'
#' @return SpatRaster
#'
#' A grid with the geometry of \code{fd} in which each cell holds the label of
#' its drainage basin. The basins are numbered 1, 2, ... in the order of the
#' outlets (ascending cell numbers if the outlets are a grid or the default).
#' Cells that do not drain to any of the outlets have the label 0.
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
#' @export
drainagebasins <- function(fd, outlets = NULL) {
  if (!inherits(fd, "FLOWobj")) {
    stop("'fd' must be a FLOWobj.", call. = FALSE)
  }
  n <- prod(dim_cr(fd))
  if (is.null(outlets)) {
    idx <- getoutlets(fd)
  } else if (inherits(outlets, "SpatRaster") || is.matrix(outlets)) {
    idx <- which(.fd_mask(fd, outlets, "outlets"))
  } else {
    if (!is.numeric(outlets) || anyNA(outlets) ||
          any(outlets != round(outlets)) || any(outlets < 1 | outlets > n)) {
      stop("'outlets' must be cell numbers between 1 and ", n,
           ", or a grid.", call. = FALSE)
    }
    if (anyDuplicated(outlets)) {
      stop("'outlets' must be unique.", call. = FALSE)
    }
    idx <- as.integer(outlets)
  }

  # Outlets that lie upstream of other outlets would get mixed labels
  downstream <- rep(NA_integer_, n)
  downstream[fd$source + 1L] <- fd$target + 1L
  next_cells <- downstream[idx]
  next_cells <- next_cells[!is.na(next_cells)]
  below <- integer(n)
  below[next_cells] <- 1L
  if (any(.fd_propagate(fd, below, "down")[idx] > 0)) {
    stop("'outlets' must not be nested: at least one outlet is upstream of ",
         "another one.", call. = FALSE)
  }

  labels <- integer(n)
  labels[idx] <- seq_along(idx)
  # Pass the labels upstream. All bits of the edge weights are set, so the
  # labels are passed on unchanged.
  .fd_raster(fd, .fd_propagate(fd, labels, "up", weight = -1L))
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
