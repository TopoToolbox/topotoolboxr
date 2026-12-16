#' Check that a grid can be used with topotoolboxr
#'
#' @description
#' \code{check_grid} checks that a \code{SpatRaster} fulfills the requirements
#' of the functions in topotoolboxr and returns it, ready to use. All
#' functions of the package that take a grid call it internally, so it is not
#' necessary to call it before using them. It is useful to find out early
#' whether a raster can be used.
#'
#' The requirements are:
#' \itemize{
#'   \item The raster has a single layer.
#'   \item The cells are square: the resolutions in x and y direction are
#'   identical (within a relative tolerance of 1e-6).
#'   \item The coordinate reference system, if there is one, is projected
#'   (not longitude and latitude), so that the cell size has a length unit.
#'   \item The values are held in memory. A raster that is stored in a file is
#'   read into memory.
#' }
#'
#' @param grid SpatRaster
#'
#' The grid to check. A \code{PackedSpatRaster}, such as the example data set
#' \code{srtm_bigtujunga30m_utm11}, is unwrapped.
#'
#' @param name character, optional
#'
#' The name of the argument that is used in error messages. Defaults to
#' \code{"grid"}.
#'
#' @return SpatRaster
#'
#' The checked grid, held in memory. Stops with an error that tells what is
#' wrong if a requirement is not fulfilled.
#'
#' @details
#' Rasters that do not fulfill the requirements can usually be prepared with
#' terra, for example with \code{terra::project()} to a projected coordinate
#' system with identical resolutions in x and y direction, or with
#' \code{terra::subset()} to select a single layer.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- check_grid(srtm_bigtujunga30m_utm11)
#' DEM
#'
#' # Cells that are not square are rejected
#' r <- terra::rast(nrows = 10, ncols = 20, xmin = 0, xmax = 200,
#'                  ymin = 0, ymax = 25, crs = "EPSG:25833")
#' try(check_grid(r))
#'
#' @export
check_grid <- function(grid, name = "grid") {
  if (inherits(grid, "PackedSpatRaster")) {
    grid <- terra::unwrap(grid)
  }
  if (!inherits(grid, "SpatRaster")) {
    stop("'", name, "' must be a SpatRaster. Got class: '",
         paste(class(grid), collapse = "', '"), "'.", call. = FALSE)
  }
  if (terra::nlyr(grid) != 1) {
    stop("'", name, "' must have a single layer. Found: ",
         terra::nlyr(grid), " layers.", call. = FALSE)
  }
  if (!terra::hasValues(grid)) {
    stop("'", name, "' has no values.", call. = FALSE)
  }
  xres <- terra::xres(grid)
  yres <- terra::yres(grid)
  if (!isTRUE(all.equal(xres, yres, tolerance = 1e-6))) {
    stop(sprintf(paste0("The cells of '%s' must be square. Found: xres = ",
                        "%.6g, yres = %.6g."), name, xres, yres),
         call. = FALSE)
  }
  if (nzchar(terra::crs(grid)) && isTRUE(terra::is.lonlat(grid))) {
    stop("'", name, "' must use a projected coordinate reference system, ",
         "not longitude and latitude.", call. = FALSE)
  }
  if (!terra::inMemory(grid)) {
    # Read the values of a file-backed raster into memory
    in_memory <- terra::rast(grid)
    terra::values(in_memory) <- terra::values(grid, mat = FALSE)
    names(in_memory) <- names(grid)
    grid <- in_memory
  }
  grid
}
