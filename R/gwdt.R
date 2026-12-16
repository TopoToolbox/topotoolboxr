#' gwdt
#'
#' Perform the grey-weighted distance transform (GWDT) on the DEM. The function
#' is for internal use and calculates the auxiliary topography in topographic
#' sinks and flats that is required to derive flow directions. 
#' 
#' gwdt fills topographic sinks, identifies flat areas and sill pixels, and
#' then calculates the gray-weighted distance transform on flat areas seeded
#' at sill pixels.
#'
#' @param dem SpatRaster
#'
#' Digital elevation model
#'
#' @return SpatRaster
#'
#' GWDT distances for each grid cell.
#'
#' @export

gwdt <- function(dem) {
  # Input validation and value extraction
  dem <- check_grid(dem, "dem")

  demf <- fillsinks(dem)
  flats <- identifyflats(demf)
  costs <- gwdt_computecosts(flats, dem, demf)

  fl <- get_grid_data(flats)
  co <- get_grid_data(costs)

  # Compute costs using libtopotoolbox
  outputs <- single(length(co$z))
  result <- .C(
    "wrap_gwdt",
    distR = as.single(outputs), # float
    costsR = as.single(co$z), # float
    flatsR = as.integer(fl$z), # int32_t
    dimsR = as.integer(fl$dims), # ptrdiff_t
    NAOK = TRUE
  )$distR

  # Write results into grid
  dist <- dem
  terra::values(dist) <- result
  dist
}