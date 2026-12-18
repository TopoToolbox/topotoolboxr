#' Create instance of a FLOWobj
#'
#' @description
#' `FLOWobj`is the constructor for the FLOWobj. It takes a SpatRaster from
#' terra as input, computes flow directions
#' and returns them as a FLOWobj. A FLOWobj stores flow directions as a
#' topologically sorted edge list. 
#'
#' @param dem SpatRaster
#'
#' The SpatRaster that will be the basis of the computation.
#'
#' @param bc numeric array or matrix, optional
#'
#' Boundary conditions for sink filling. `bc` must match the size of the DEM.
#' Values of 1 indicate pixels that should be fixed to their values in the
#' original DEM and values of 0 indicate pixels that should be filled.
#'
#' @param hybrid logical, optional
#'
#' Should hybrid reconstruction algorithm be used to fill sinks? Defaults to
#' True. Hybrid reconstruction is faster but requires additional memory be
#' allocated for a queue.
#'
#' @param method character, optional
#'
#' The flow routing method. \code{"d8"} (default) routes the flow of each cell
#' to its steepest downstream neighbor. \code{"dinf"} uses the D-infinity
#' method of Tarboton (1997), which splits the flow of a cell between the two
#' neighbors that enclose the direction of steepest descent. Flats are routed
#' along the shortest path to their sills.
#'
#' @return FLOWobj
#'
#' An object containing vectors of source and target pixels for each edge and
#' an empty SpatRaster storing the spatial information of the original DEM.
#' A D-infinity FLOWobj (\code{type = "dinf"}) also has the vector
#' \code{fraction}, the proportion of the flow of the source pixel that is
#' routed along each edge. It has no \code{direction} grid. A cell can have
#' several outgoing edges, so functions that need a single downstream
#' neighbor per cell (\code{STREAMobj}, \code{drainagebasins},
#' \code{flowdistance}, \code{snap2stream}) do not accept it. \code{flowacc},
#' \code{dependencemap}, \code{influencemap}, \code{getoutlets} and
#' \code{removeedgeeffects} do.
#'
#' @details
#' Large intermediate arrays are created during the initialization process,
#' which could lead to issues when using very large DEMs.
#'
#' @references
#' Tarboton, D. G. (1997). A new method for the determination of flow
#' directions and upslope areas in grid digital elevation models. Water
#' Resources Research, 33(2), 309-319.
#'
#' @examples
#'
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#'
#' # D-infinity flow routing
#' FDinf <- FLOWobj(DEM, method = "dinf")
#' FA <- flowacc(FDinf)
#'
#' @export
FLOWobj <- function(dem,
                    bc = NULL,
                    hybrid = TRUE,
                    method = c("d8", "dinf")) {
  # Input validation
  method <- match.arg(method)
  dem <- check_grid(dem, "dem")

  # Initial computations
  d <- get_grid_data(dem)
  output <- single(length(d$z)) # Preallocate output for all computations
  restore_nans <- FALSE

  # fillsinks
  if (!is.null(bc)) { ## Check requirements for user boundary conditions
    if ((is.matrix(bc) || is.array(bc)) && !all(bc %in% c(0, 1))) {
      # Check if bc is (matrix OR array) AND all values either 0 or 1
      stop("Input 'bc' must be NULL, numeric matrix/array of 0s and 1s. ",
           "Found class: '", paste(class(bc), collapse = "', '"), "'",
           call. = FALSE)
    }
    if (!validatealignment(dem, bc)) {
      # Check if dimensions match
      stop("'dem' and 'bc' dimensions do not match.")
    }
    bc <- t(bc)
  } else { # If the user does not provide bcs they are manually created
    bc <- matrix(0, d$dims[1], d$dims[2])
    # Missing data and borders are fixed to their original value
    nans <- is.na(d$z)

    bc[nans] <- 1
    bc[1, ] <- 1
    bc[, 1] <- 1
    bc[nrow(bc), ] <- 1
    bc[, ncol(bc)] <- 1

    d$z[nans] <- -Inf
    restore_nans <- TRUE
  }
  ## Check requirements for hybrid (algorithm choice)
  if (!is.logical(hybrid)) {
    stop("'hybrid' must be logical.")
  }

  ## Fillsink computation
  if (hybrid) {
    results <- .C(
      "wrap_fillsinks_hybrid",
      outputR = as.single(output), # float
      as.single(d$z), # float
      as.integer(bc), # uint8_t
      as.integer(d$dims), # ptrdiff_t
      NAOK = TRUE
    )$outputR
  } else {
    results <- .C(
      "wrap_fillsinks",
      outputR = as.single(output), # float
      as.single(d$z), # float
      as.integer(bc), # uint8_t
      as.integer(d$dims), # ptrdiff_t
      NAOK = TRUE
    )$outputR
  }
  filled <- results

  if (restore_nans) {
    d$z[nans] <- NA
    filled[nans] <- NA
  }

  if (method == "dinf") {
    return(.flowobj_dinf(dem, filled, d$dims))
  }

  # identifyflats
  results <- .C(
    "wrap_identifyflats",
    outputR = as.integer(output), # int32_t
    as.single(filled), # float
    as.integer(d$dims), # ptrdiff_t
    NAOK = TRUE
  )$outputR
  flats <- results

  # gwdt_computecosts
  results <- .C(
    "wrap_gwdt_computecosts",
    costsR = as.single(output),
    flatsR = as.integer(flats),
    original_demR = as.single(d$z),
    filled_demR = as.single(filled),
    dimsR = as.integer(d$dims),
    NAOK = TRUE
  )$costsR

  # gwdt
  results <- .C(
    "wrap_gwdt",
    distR = as.single(output), # float
    costsR = as.single(results), # float
    flatsR = as.integer(flats), # int32_t
    dimsR = as.integer(d$dims), # ptrdiff_t
    NAOK = TRUE
  )$distR

  # flow_routing_d8_carve
  results <- .C(
    "wrap_flow_routing_d8_carve",
    sourceR = as.integer(output), # ptrdiff_t
    directionR = as.integer(output), # uint8_t
    demR = as.single(filled), # float
    distR = as.single(results), # float, results = distR from gwdt
    flatsR = as.integer(flats), # uint32_t
    dimsR = as.integer(d$dims), # ptrdiff_t
    NAOK = TRUE
  )

  # Write output relevant for FLOWobj into SpatRaster
  node <- dem
  terra::values(node) <- results$sourceR
  direction <- dem
  terra::values(direction) <- results$directionR

  # flow_routing_d8_edgelist
  results <- .C(
    "wrap_flow_routing_d8_edgelist",
    edge_countR = integer(1),
    sourceR = as.integer(output), # ptrdiff_t
    targetR = as.integer(output), # ptrdiff_t
    nodeR = as.integer(results$sourceR), # ptrdiff_t
    directionR = as.integer(results$directionR), # uint8_t
    dimsR = as.integer(d$dims), # ptrdiff_t
    NAOK = TRUE
  )

  # Store spatial metadata
  dempty <- terra::rast(nrows = terra::nrow(dem),
                        ncols = terra::ncol(dem),
                        ext = terra::ext(dem),
                        crs = terra::crs(dem),
                        nlyrs = terra::nlyr(dem))

  # Create list representation of FLOWobj
  fd <- list(source = results$sourceR[1:results$edge_countR],
             target = results$targetR[1:results$edge_countR],
             direction = direction,
             stream = node,
             type = "d8",
             raster = dempty)

  # Assign class and return FLOWobj
  class(fd) <- "FLOWobj"
  return(fd)
}

#' FLOWobj dimensions
#'
#' @description
#' `dim_cr.FLOWobj` computes the  dimensions of the underlying grid of the
#' FLOWobj in the correct order for libtopotoolbox.
#'
#' @param x FLOWobj
#'
#' FLOWobj for which to copmute the dimensions
#'
#' @return numeric vector
#'
#' Dimensions of the grid
#' 
#' @export
dim_cr.FLOWobj <- function(x) {
  r <- x$raster
  c(terra::ncol(r), terra::nrow(r))
}

#' Unravel indices
#'
#' @description
#' `unravel_index.FLOWobj` unravels the provided linear indices so they can be
#' used to index grids.
#'
#' @param ttobj FLOWobj
#'
#' FLOWobj for which to compute the grid indices
#'
#' @param idxs vector or matrix or array
#'
#' Flat indices to convert to grid indices
#'
#' @return n x 2 matrix
#'
#' Row indices and column indices of the provided flat indices
#'
#' @export
unravel_index.FLOWobj <- function(ttobj, idxs) {
  # Input checks
  if (!(is.vector(idxs) ||
          is.matrix(idxs) ||
          (is.array(idxs) && length(dim(idxs)) == 1))) {
    stop("Input 'idxs' must be a one-dimensional vector, a matrix, or an
    array.")
  }
  dims <- dim_cr(ttobj)

  # Calculate the strides for each dimension (row-major)
  strides <- c(1, cumprod(dims[-length(dims)]))

  # Use outer division and modulo vectorized for each dimension
  grid_indices <- sapply(rev(strides), function(s) {
    (idxs %/% s) %% dims[length(strides) - which(rev(strides) == s) + 1]
  })
  grid_indices
}

#' Unravel source indices
#'
#' @description
#' `source_indices.FLOWobj` computes row and column indices of the sources of
#' each edge in the flow network.
#'
#' @param ttobj FLOWobj
#'
#' FLOWobj for which to compute the grid indices of the source pixels
#'
#' @return matrix
#'
#' Row indices and column indices of the source pixels
#'
#' @export
source_indices.FLOWobj <- function(ttobj) {
  unravel_index(ttobj, ttobj$source)
}

#' Unravel target indices
#'
#' @description
#' ``target_indices.FLOWobj` computes row and column indices of the targets of
#' each edge in the flow network.
#'
#' @param ttobj FLOWobj
#'
#' FLOWobj for which to compute the grid indices of the target pixels
#'
#' @return n x 2 matrix
#'
#' Row indices and column indices of the target pixels
#'
#' @export
target_indices.FLOWobj <- function(ttobj) {
  unravel_index(ttobj, ttobj$target)
}

#' FLOWobj node attribute list
#'
#' @description
#' Retrieve a node attribute list
#'
#' @param ttobj FLOWobj
#' The FLOWobj for which to retrieve the node attribute list
#'
#' @param k GridObject or matrix or array or scalar
#'
#' The object from which node values will be extracted. If
#' `k` is a `GridObject` or an `ndarray` with the same shape
#' as this `FlowObject`, then a copy is returned. If it is a
#' scalar, an `ndarray` with the appropriate shape, filled
#' with `k`, is returned.
#'
#' @return SpatRaster or array
#'
#' @export
ezgetnal.FLOWobj <- function(ttobj, k) {
  ncells <- prod(dim_cr(ttobj))
  if (inherits(k, "SpatRaster")) {
    if (!validatealignment(ttobj$raster, k)) {
      stop("Grid 'k' is not aligned with the FLOWobj.", call. = FALSE)
    }
    return(get_grid_data(k)$z) # already row-major
  }
  if (is.matrix(k)) {
    if (!identical(dim(k), as.integer(rev(dim_cr(ttobj))))) {
      stop("Matrix 'k' does not match the grid dimensions.", call. = FALSE)
    }
    return(c(t(k))) # column-major to row-major
  }
  if (length(k) == 1) {
    return(rep(k, ncells))
  }
  if (length(k) != ncells) {
    stop("'k' must be a scalar, a grid, or have one value per cell.",
         call. = FALSE)
  }
  as.vector(k)
}


# D-infinity FLOWobj from a DEM whose sinks are filled. `filled` is the filled
# DEM (row-major vector with NA for missing values), `dims` c(ncols, nrows).
.flowobj_dinf <- function(dem, filled, dims) {
  n <- length(filled)
  z <- as.single(filled)

  # Flow directions (a bitmap, one bit per outgoing edge) and proportions
  dd <- .C(
    "wrap_dinf_directions",
    directionR = integer(n),
    propR = single(n),
    as.single(z),
    as.integer(dims),
    NAOK = TRUE
  )

  # Cells without a direction (flats) flow along the shortest path to a sill
  rr <- .C(
    "wrap_dinf_flats",
    rdirectionR = integer(n),
    as.integer(dd$directionR),
    as.single(z),
    as.integer(dims),
    NAOK = TRUE
  )

  # The merged bitmap holds all edges
  edge_count <- sum(.popcount8(bitwOr(dd$directionR, rr$rdirectionR)))

  el <- .C(
    "wrap_dinf_edgelist",
    sourceR = integer(edge_count),
    targetR = integer(edge_count),
    streamR = integer(n),
    fractionR = single(edge_count),
    as.integer(edge_count),
    as.integer(dd$directionR),
    as.single(dd$propR),
    as.integer(rr$rdirectionR),
    as.integer(dims),
    NAOK = TRUE
  )

  node <- dem
  terra::values(node) <- el$streamR
  dempty <- terra::rast(nrows = terra::nrow(dem),
                        ncols = terra::ncol(dem),
                        ext = terra::ext(dem),
                        crs = terra::crs(dem),
                        nlyrs = terra::nlyr(dem))

  fd <- list(source = el$sourceR,
             target = el$targetR,
             fraction = as.numeric(el$fractionR),
             stream = node,
             type = "dinf",
             raster = dempty)
  class(fd) <- "FLOWobj"
  fd
}

# Number of set bits of the integers 0..255
.popcount8 <- function(x) {
  tab <- vapply(0:255, function(v) sum(bitwAnd(bitwShiftR(v, 0:7), 1L)),
                numeric(1))
  tab[x + 1L]
}

# Is the FLOWobj a multiple flow direction (D-infinity) network?
.is_dinf <- function(fd) {
  identical(fd$type, "dinf")
}

# Stop for flow networks with several downstream neighbors per cell
.require_single_flow <- function(fd, fname) {
  if (.is_dinf(fd)) {
    stop("'", fname, "' needs a single downstream neighbor per cell and does ",
         "not accept a D-infinity FLOWobj. Use FLOWobj(dem, method = ",
         "\"d8\").", call. = FALSE)
  }
  invisible(fd)
}
