#' Costs for the grey-weighted distance transform
#'
#' Compute the cost array used in the gradient-weighted distance
#' transform (GWDT) algorithm.
#'
#' @param flats SpatRaster
#'
#' Flat pixels as returned by identifyflats()
#'
#' @param original_dem SpatRaster
#'
#' Raw digital elevation model
#'
#' @param filled_dem SpatRaster
#'
#' Processed digital elevation model
#'
#' @return SpatRaster
#'
#' Costs corresponding to each grid cell in the DEM
#'
#' @export

gwdt_computecosts <- function(flats, original_dem, filled_dem) {

  # Input validation
  flats <- check_grid(flats, "flats")
  original_dem <- check_grid(original_dem, "original_dem")
  filled_dem <- check_grid(filled_dem, "filled_dem")

  if (!validatealignment(flats, original_dem, filled_dem)) {
    stop("All inputs must have the same dimensions.")
  }
  if (!all(unique(terra::values(flats)) %in% c(0, 1, 2, 5))){
    stop("'flats' contains invalid values.")
  }

  fl <- get_grid_data(flats)
  dr <- get_grid_data(original_dem)
  df <- get_grid_data(filled_dem)

  # Compute costs using libtopotoolbox
  outputs <- single(length(fl$z))
  results <- .C("wrap_gwdt_computecosts",
                costsR = as.single(outputs),
                flatsR = as.integer(fl$z),
                original_demR = as.single(dr$z),
                filled_demR = as.single(df$z),
                dimsR = as.integer(fl$dims),
                NAOK = TRUE)

  # Write results into SpatRaster
  costs <- flats
  terra::values(costs) <- results$costsR
  costs
}
