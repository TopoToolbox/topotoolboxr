#' Fill sinks in a DEM
#'
#'@description Fill sinks (depressions) in the digital elevation model (DEM)
#'
#' @param dem SpatRaster
#'
#' Digital elevation model
#'
#' @param bc numeric array | numeric matrix, optional
#'
#' Boundary conditions for sink filling. `bc` should match the shape of the DEM.
#' Values of 1 indicate pixels that should be fixed to their values in the
#' original DEM and values of 0 indicate pixels that should be filled.
#'
#' @param hybrid logical, optional
#'
#' Should hybrid reconstruction algorithm be used to fill sinks? Defaults to
#' True. Hybrid reconstruction is faster but requires additional memory be
#' allocated for a queue.
#'
#' @return SpatRaster
#'
#' Filled digital elevation model
#'
#' @examples
#'
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' DEM <- fillsinks(DEM)
#'
#' @export

fillsinks <- function(dem,
                      bc = NULL,
                      hybrid = TRUE) {
  # Input validation
  dem <- check_grid(dem, "dem")

  # Extract DEM data for further checks
  d <- get_grid_data(dem)

  # Check requirements for bc provided by user
  if (!is.null(bc)) {
    if (!(is.matrix(bc) && all(bc %in% c(0, 1)))) {
      stop("Input 'bc' must be NULL or a matrix of 0s and 1s.", call. = FALSE)
    }
    if (!identical(dim(bc), as.integer(dim(dem)[1:2]))) {
      stop("'dem' and 'bc' dimensions do not match.", call. = FALSE)
    }
    bc <- t(bc) # libtopotoolbox expects row-major order
  } else { # If the user does not provide bcs they are manually created
    bc <- matrix(0, d$dims[1], d$dims[2])
    # Missing data and borders are fixed to their original value
    bc[is.na(terra::values(dem))] <- 1
    bc[1, ] <- 1
    bc[, 1] <- 1
    bc[nrow(bc), ] <- 1
    bc[, ncol(bc)] <- 1
  }
  if (!is.logical(hybrid)) {
    stop("'hybrid' must be logical.")
  }

  # Handling missing data
  fill_value <- min(d$z, na.rm = TRUE) - 999
  nans <- is.na(d$z)
  d$z[nans] <- fill_value

  # Fill sinks using libtopotoolbox
  output <- single(length(d$z))
  if (hybrid) {
    result <- .C(
      "wrap_fillsinks_hybrid",
      outputR = as.single(output), # float
      as.single(d$z), # float
      as.integer(bc), # uint8_t
      as.integer(d$dims) # ptrdiff_t
    )$outputR
  } else {
    result <- .C(
      "wrap_fillsinks",
      outputR = as.single(output), # float
      as.single(d$z), # float
      as.integer(bc), # uint8_t
      as.integer(d$dims) # ptrdiff_t
    )$outputR
  }

  # Reintroducing missing data
  result[nans] <- NaN

  # Overwrite DEM with filled values
  terra::values(dem) <- result
  dem
}