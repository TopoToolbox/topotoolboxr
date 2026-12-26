#' Download Google GEM-15 elevation data
#'
#' @description
#' \code{get_gem15} downloads elevation data from GEM-15, Google's near-global
#' elevation models with a cell size of 15 m. The extent is given by limits in
#' longitude and latitude, or derived from a spatial object. The result can be
#' used directly with the functions in topotoolboxr. The function requires an
#' internet connection, but no account and no API key.
#'
#' @param x SpatRaster, SpatVector or SpatExtent, optional
#'
#' Object from which the extent is derived:
#' \itemize{
#'   \item \code{SpatRaster}: the extent of the grid,
#'   \item \code{SpatVector}: the bounding box of all geometries,
#'   \item \code{SpatExtent}: the extent itself, which must be in longitude and
#'   latitude, because a \code{SpatExtent} has no coordinate reference system.
#' }
#' Grids and vector data in other coordinate reference systems are projected to
#' longitude and latitude. Packed objects, such as the example data set
#' \code{srtm_bigtujunga30m_utm11}, are unwrapped. If \code{x} is given,
#' \code{xmin}, \code{xmax}, \code{ymin} and \code{ymax} must not be used.
#'
#' @param xmin,xmax numeric, optional
#'
#' Western and eastern limit of the extent (longitude in decimal degrees,
#' WGS 84). Required, together with \code{ymin} and \code{ymax}, if \code{x} is
#' not given.
#'
#' @param ymin,ymax numeric, optional
#'
#' Southern and northern limit of the extent (latitude in decimal degrees,
#' WGS 84).
#'
#' @param buffer numeric, optional
#'
#' Distance in decimal degrees by which the extent is enlarged on all sides.
#' Defaults to 0. One degree of latitude is about 111 km. One degree of
#' longitude is shorter by the cosine of the latitude.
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
#' The extent is a rectangle in longitude and latitude. If it is derived from a
#' projected grid, it encloses the grid completely and is slightly larger. Use
#' \code{terra::project(DEM, x)} to obtain elevations with the geometry of the
#' grid \code{x}.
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
#'
#' # The area of another grid, with a margin of 0.01 degrees
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- get_gem15(srtm_bigtujunga30m_utm11, buffer = 0.01)
#'
#' # The surroundings of a point
#' p <- terra::vect(cbind(10.62, 51.80), crs = "EPSG:4326")
#' DEM <- get_gem15(p, buffer = 0.05)
#' }
#'
#' @export
get_gem15 <- function(x = NULL, xmin = NULL, xmax = NULL, ymin = NULL,
                      ymax = NULL, buffer = 0,
                      layer = c("dtm", "dsm", "dsm_percentile_5",
                                "dsm_percentile_50", "dsm_percentile_95",
                                "dsm_std"),
                      filename = NULL,
                      url = paste0("https://storage.googleapis.com/",
                                   "climate-and-sustainability/",
                                   "gem-15_v1.1.0")) {
  layer <- match.arg(layer)
  limits <- list(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax)
  e <- gem15_extent(x, limits, buffer)
  xmin <- e[1]
  xmax <- e[2]
  ymin <- e[3]
  ymax <- e[4]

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

# Extent in longitude and latitude, c(xmin, xmax, ymin, ymax), from a spatial
# object or from a list with the four limits, enlarged by a buffer
gem15_extent <- function(x, limits, buffer) {
  is_number <- function(v) is.numeric(v) && length(v) == 1 && is.finite(v)
  if (!is_number(buffer) || buffer < 0) {
    stop("'buffer' must be a single non-negative number.", call. = FALSE)
  }

  if (is.null(x)) {
    if (!all(vapply(limits, is_number, logical(1)))) {
      stop("'xmin', 'xmax', 'ymin' and 'ymax' must be single numbers, unless ",
           "the extent is given by 'x'.", call. = FALSE)
    }
    e <- unlist(limits, use.names = FALSE)
    if (e[1] >= e[2] || e[3] >= e[4]) {
      stop("'xmin' must be less than 'xmax', and 'ymin' less than 'ymax'.",
           call. = FALSE)
    }
  } else {
    if (is.numeric(x)) {
      stop("'x' must be a spatial object. Use the argument names to give ",
           "limits: get_gem15(xmin = , xmax = , ymin = , ymax = ).",
           call. = FALSE)
    }
    if (!all(vapply(limits, is.null, logical(1)))) {
      stop("Use either 'x' or 'xmin', 'xmax', 'ymin' and 'ymax', not both.",
           call. = FALSE)
    }
    e <- gem15_lonlat_extent(x)
  }

  if (e[1] < -180 || e[2] > 180 || e[3] < -90 || e[4] > 90) {
    stop("The extent must be given in degrees longitude and latitude.",
         call. = FALSE)
  }
  e <- e + c(-1, 1, -1, 1) * buffer
  if (e[1] >= e[2] || e[3] >= e[4]) {
    stop("The extent of 'x' has no area. Use 'buffer' to enlarge it.",
         call. = FALSE)
  }
  c(max(e[1], -180), min(e[2], 180), max(e[3], -90), min(e[4], 90))
}

# Extent of a spatial object in longitude and latitude
gem15_lonlat_extent <- function(x) {
  if (inherits(x, c("PackedSpatRaster", "PackedSpatVector"))) {
    x <- terra::unwrap(x)
  }
  if (inherits(x, "SpatRaster")) {
    # Outline with additional vertices, because straight edges are curved in
    # longitude and latitude
    crs <- terra::crs(x)
    e <- as.vector(terra::ext(x))
    s <- seq(0, 1, length.out = 101)
    lon <- e[1] + s * (e[2] - e[1])
    lat <- e[3] + s * (e[4] - e[3])
    x <- terra::vect(rbind(cbind(lon, e[3]), cbind(lon, e[4]),
                           cbind(e[1], lat), cbind(e[2], lat)), crs = crs)
  } else if (inherits(x, "SpatVector")) {
    if (nrow(x) == 0) {
      stop("'x' has no geometries.", call. = FALSE)
    }
  } else if (!inherits(x, "SpatExtent")) {
    stop("'x' must be a SpatRaster, SpatVector or SpatExtent. Got class: '",
         paste(class(x), collapse = "', '"), "'.", call. = FALSE)
  }
  if (inherits(x, "SpatVector")) {
    if (!nzchar(terra::crs(x))) {
      stop("'x' has no coordinate reference system.", call. = FALSE)
    }
    x <- terra::project(x, "EPSG:4326")
  }
  e <- as.vector(terra::ext(x))
  if (!all(is.finite(e))) {
    stop("The extent of 'x' cannot be converted to longitude and latitude.",
         call. = FALSE)
  }
  unname(e)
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
