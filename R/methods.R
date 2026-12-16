#' Get grid data
#'
#' @description
#' `get_grid_data` retrieves the values, cellsize and dimension of a provided
#' SpatRaster.
#'
#' @param dem SpatRaster
#'
#' Object for which to retrieve grid data
#'
#' @returns list
#'
#' A list with the components 'z', a vector containing the grid data in
#' row-major order, 'cellsize', the horizontal resolution of the grid, and
#' 'dims' a two-element vector with the number of columns and rows of the grid.
get_grid_data <- function(dem) {
  if (inherits(dem, "SpatRaster")) {
    list(z = terra::values(dem, mat = FALSE),
         cellsize = terra::xres(dem),
         dims = dim_cr(dem))
  } else {
    stop("Input must be of class 'SpatRaster'.")
  }
}
