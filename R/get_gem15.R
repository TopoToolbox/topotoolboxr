#' Download Google GEM-15 elevation data
#'
#' @description
#' \code{get_gem15} downloads elevation data from GEM-15, Google's near-global
#' elevation models with a cell size of 15 m, for an extent given in longitude
#' and latitude. The result can be used directly with the functions in
#' topotoolboxr. The function requires an internet connection, but no account
#' and no API key.
#'
#' @param xmin,xmax numeric
#'
#' Western and eastern limit of the extent (longitude in decimal degrees,
#' WGS 84).
#'
#' @param ymin,ymax numeric
#'
#' Southern and northern limit of the extent (latitude in decimal degrees,
#' WGS 84).
#'
#' @param layer character, optional
#'
#' The layer to download. One of
#' \itemize{
#'   \item \code{"dtm"} (default): digital terrain model (bare earth),
#'   \item \code{"dsm"}: digital surface model, which includes buildings and
#'   vegetation,
#'   \item \code{"dsm_percentile_5"}, \code{"dsm_percentile_50"},
#'   \code{"dsm_percentile_95"}: percentiles of the surface elevations within
#'   each cell,
#'   \item \code{"dsm_std"}: standard deviation of the surface elevations
#'   within each cell.
#' }
#'
#' @param filename character, optional
#'
#' Name of a file, e.g. \code{"dem.tif"}, to which the grid is written. An
#' existing file is overwritten.
#'
#' @param url character, optional
#'
#' Address of the folder that contains the tiles. The default is version 1.1
#' of the data. A path to a local copy with the same folder structure works,
#' too.
#'
#' @return SpatRaster
#'
#' A single-layer grid with a cell size of 15 m. Elevations are in meters above
#' the EGM2008 geoid. Cells outside the extent are \code{NA}.
#'
#' @details
#' GEM-15 is stored in tiles of 1 by 1 degree, each in its UTM zone. The
#' function reads only the required part of each tile. The grid has the
#' coordinate reference system of the tile closest to the center of the extent.
#' Data from other UTM zones are projected to it with bilinear interpolation.
#'
#' The data cover the land between 60 degrees south and 84 degrees north, except
#' Russia, China, Mongolia, Greenland and Antarctica. Water bodies, snow and
#' ice, and some areas of dense forest have no data and are \code{NA}. A
#' warning is issued for each tile that does not exist or cannot be read.
#' Extents that cross the 180 degree meridian are not supported.
#'
#' Google labels the data as experimental. They are licensed under CC BY 4.0
#' and require the attribution "This dataset is produced by Google".
#'
#' @references
#' Batchu, V. V., Neumann, M., Li, T., Allen, B., Zhang, J., Van Arsdale, C.
#' (2026): GEM-15: Global surface and terrain elevation models (15 meters) from
#' sub-meter optical stereo imagery. EarthArXiv (preprint).
#' \doi{10.31223/X55N75}
#'
#' @seealso \code{\link{check_grid}}
#'
#' @examples
#' \dontrun{
#' # Part of the Harz Mountains, Germany
#' DEM <- get_gem15(xmin = 10.5, xmax = 10.7, ymin = 51.7, ymax = 51.9)
#' imageschs(DEM)
#'
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' plot(S, add = TRUE)
#' }
#'
#' @export
get_gem15 <- function(xmin, xmax, ymin, ymax,
                      layer = c("dtm", "dsm", "dsm_percentile_5",
                                "dsm_percentile_50", "dsm_percentile_95",
                                "dsm_std"),
                      filename = NULL,
                      url = paste0("https://storage.googleapis.com/",
                                   "climate-and-sustainability/",
                                   "gem-15_v1.1.0")) {
  layer <- match.arg(layer)
  limits <- list(xmin, xmax, ymin, ymax)
  if (!all(vapply(limits, function(x) {
    is.numeric(x) && length(x) == 1 && is.finite(x)
  }, logical(1)))) {
    stop("'xmin', 'xmax', 'ymin' and 'ymax' must be single numbers.",
         call. = FALSE)
  }
  if (xmin >= xmax || ymin >= ymax) {
    stop("'xmin' must be less than 'xmax', and 'ymin' less than 'ymax'.",
         call. = FALSE)
  }
  if (xmin < -180 || xmax > 180 || ymin < -90 || ymax > 90) {
    stop("The extent must be given in degrees longitude and latitude.",
         call. = FALSE)
  }

  if (grepl("^https?://", url)) {
    url <- paste0("/vsicurl/", url)
    # Do not search for sidecar files on the server
    option <- "GDAL_DISABLE_READDIR_ON_OPEN"
    old <- terra::getGDALconfig(option)
    terra::setGDALconfig(option, "EMPTY_DIR")
    on.exit(terra::setGDALconfig(option, old), add = TRUE)
  }

  files <- file.path(url, gem15_tiles(xmin, xmax, ymin, ymax, layer))
  box <- terra::as.polygons(terra::ext(xmin, xmax, ymin, ymax),
                            crs = "EPSG:4326")
  # Edges of the extent are curved in projected coordinates
  box <- terra::densify(box, 1000)

  template <- NULL
  parts <- list()
  for (f in files) {
    tile <- tryCatch(suppressWarnings(terra::rast(f)),
                     error = function(e) NULL)
    if (is.null(tile)) {
      warning("Tile does not exist or cannot be read: ",
              sub("^/vsicurl/", "", f), call. = FALSE)
      next
    }
    tile <- gem15_layer(tile, layer)
    box_tile <- terra::project(box, terra::crs(tile))
    if (is.null(template)) {
      e <- terra::align(terra::ext(box_tile), tile, snap = "out")
      template <- terra::rast(e, resolution = terra::res(tile),
                              crs = terra::crs(tile))
    }
    # Some extra cells for the interpolation
    window <- terra::extend(terra::ext(box_tile), 4 * terra::xres(tile))
    if (is.null(terra::intersect(terra::ext(tile), window))) {
      next
    }
    part <- terra::crop(tile, window)
    if (terra::same.crs(part, template) &&
          isTRUE(all.equal(terra::origin(part), terra::origin(template)))) {
      # Same grid: no interpolation needed
      part <- terra::crop(terra::extend(part, template), template)
    } else {
      part <- terra::project(part, template, method = "bilinear")
    }
    parts[[length(parts) + 1]] <- part
  }
  if (length(parts) == 0) {
    stop("No GEM-15 data found. Either there are no data for this extent, or ",
         "the server cannot be reached.", call. = FALSE)
  }

  out <- if (length(parts) == 1) {
    parts[[1]]
  } else {
    terra::merge(terra::sprc(parts))
  }
  out <- terra::mask(out, terra::project(box, terra::crs(out)))
  names(out) <- layer
  if (!is.null(filename)) {
    out <- terra::writeRaster(out, filename, overwrite = TRUE)
  }
  out
}

# Paths of the GEM-15 tiles that cover an extent, the tile closest to the center
# of the extent first. Tiles are named by the longitude and latitude of their
# lower left corner, in folders of 10 by 10 degrees named by latitude and
# longitude. "m" stands for minus, e.g. "p40_p0/w6s45" and "m10_m100/wm91sm1".
gem15_tiles <- function(xmin, xmax, ymin, ymax, layer) {
  cells <- expand.grid(lon = seq(floor(xmin), ceiling(xmax) - 1),
                       lat = seq(floor(ymin), ceiling(ymax) - 1))
  d <- (cells$lon + 0.5 - (xmin + xmax) / 2)^2 +
    (cells$lat + 0.5 - (ymin + ymax) / 2)^2
  cells <- cells[order(d), ]
  label <- function(x, plus = "") paste0(ifelse(x < 0, "m", plus), abs(x))
  ten <- function(x) label(floor(x / 10) * 10, plus = "p")
  sprintf("%s_%s/w%ss%s/%s/zall/mosaic.tif", ten(cells$lat), ten(cells$lon),
          label(cells$lon), label(cells$lat),
          if (layer == "dtm") "dtm" else "dsm")
}

# Select a layer of a GEM-15 tile by its name, or by its position if the layers
# in the file are not named
gem15_layer <- function(tile, layer) {
  if (layer %in% names(tile)) {
    return(tile[[layer]])
  }
  tile[[switch(layer,
               dtm = 1,
               dsm = 1,
               dsm_percentile_5 = 2,
               dsm_percentile_50 = 3,
               dsm_percentile_95 = 4,
               dsm_std = 5)]]
}
