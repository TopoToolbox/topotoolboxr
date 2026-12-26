# The tests use synthetic tiles in a temporary folder and do not need an
# internet connection. Elevations are a linear function of longitude and
# latitude. The cell size is 240 m to keep the files small.
elevation <- function(lon, lat) 100 + 50 * lon + 20 * lat

write_tile <- function(path, lon, lat, epsg, product = "dtm") {
  utm <- paste0("EPSG:", epsg)
  center <- terra::project(cbind(lon + 0.5, lat + 0.5), "EPSG:4326", utm)
  center <- round(center / 240) * 240
  half <- 256 * 240
  r <- terra::rast(xmin = center[1] - half, xmax = center[1] + half,
                   ymin = center[2] - half, ymax = center[2] + half,
                   resolution = 240, crs = utm)
  ll <- terra::project(terra::crds(r, na.rm = FALSE), utm, "EPSG:4326")
  terra::values(r) <- elevation(ll[, 1], ll[, 2])
  if (product == "dsm") {
    # Layers without names that differ by a constant
    r <- c(r, r + 1000, r + 2000, r + 3000, r + 4000)
    names(r) <- paste0("band", 1:5)
  }
  folder <- file.path(path, product, "zall")
  dir.create(folder, recursive = TRUE)
  terra::writeRaster(r, file.path(folder, "mosaic.tif"))
}

from_limits <- function(xmin, xmax, ymin, ymax, ...) {
  get_gem15(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, ...)
}

expect_elevations <- function(out, offset = 0) {
  ll <- terra::project(terra::crds(out, na.rm = FALSE), terra::crs(out),
                       "EPSG:4326")
  z <- terra::values(out, mat = FALSE)
  e <- elevation(ll[, 1], ll[, 2]) + offset
  expect_lt(max(abs(z - e), na.rm = TRUE), 0.5)
}

test_that("gem15_tiles returns the paths of the tiles", {
  expect_equal(gem15_tiles(6.8, 6.9, 45.1, 45.2, "dtm"),
               "p40_p0/w6s45/dtm/zall/mosaic.tif")
  expect_equal(gem15_tiles(-90.6, -90.4, -0.6, -0.4, "dsm_std"),
               "m10_m100/wm91sm1/dsm/zall/mosaic.tif")
  # Limits on whole degrees do not add tiles
  expect_length(gem15_tiles(6, 7, 45, 46, "dtm"), 1)
  # The tile closest to the center comes first
  tiles <- gem15_tiles(9.9, 11.5, 45.1, 45.2, "dtm")
  expect_equal(tiles[1], "p40_p10/w10s45/dtm/zall/mosaic.tif")
  expect_length(tiles, 3)
  expect_true("p40_p0/w9s45/dtm/zall/mosaic.tif" %in% tiles)
})

test_that("get_gem15 merges tiles across UTM zones", {
  url <- tempfile("gem15")
  write_tile(file.path(url, "p40_p10/w11s47"), 11, 47, 32632)
  write_tile(file.path(url, "p40_p10/w12s47"), 12, 47, 32633)
  write_tile(file.path(url, "p40_p10/w11s46"), 11, 46, 32632)
  write_tile(file.path(url, "p40_p10/w12s46"), 12, 46, 32633)
  out <- from_limits(11.7, 12.2, 46.9, 47.2, url = url)
  expect_s4_class(check_grid(out), "SpatRaster")
  expect_equal(names(out), "dtm")
  expect_true(terra::same.crs(out, "EPSG:32632"))
  expect_elevations(out)
  # No gaps along the edges of the tiles
  pts <- as.matrix(expand.grid(seq(11.71, 12.19, 0.01),
                               seq(46.91, 47.19, 0.01)))
  pts <- terra::project(pts, "EPSG:4326", terra::crs(out))
  expect_false(anyNA(terra::extract(out, pts)[[1]]))
  # The result can be used for flow routing
  expect_s3_class(FLOWobj(out), "FLOWobj")

  # Values of a single tile are not interpolated
  tile <- terra::rast(file.path(url, "p40_p10/w11s47/dtm/zall/mosaic.tif"))
  out <- from_limits(11.3, 11.4, 47.3, 47.4, url = url)
  xy <- terra::crds(out)
  expect_identical(terra::extract(out, xy)[[1]],
                   terra::extract(tile, xy)[[1]])

  # The grid is written to a file
  f <- tempfile(fileext = ".tif")
  from_limits(11.3, 11.4, 47.3, 47.4, filename = f, url = url)
  expect_equal(terra::values(terra::rast(f)), terra::values(out))

  # Missing tiles
  expect_warning(out <- from_limits(11.3, 11.4, 47.9, 48.05, url = url),
                 "w11s48")
  expect_elevations(out)
})

test_that("get_gem15 returns the layers of the surface model", {
  url <- tempfile("gem15")
  write_tile(file.path(url, "m10_m100/wm91sm1"), -91, -1, 32715, "dsm")
  layers <- c("dsm", "dsm_percentile_5", "dsm_percentile_50",
              "dsm_percentile_95", "dsm_std")
  for (i in seq_along(layers)) {
    out <- from_limits(-90.6, -90.4, -0.6, -0.4, layer = layers[i], url = url)
    expect_equal(names(out), layers[i])
    expect_elevations(out, offset = (i - 1) * 1000)
  }
})

test_that("gem15_layer prefers the names of the layers", {
  r <- mat2rast(matrix(1, 2, 2))
  r <- c(r, r + 1)
  names(r) <- c("dsm", "dsm_std")
  expect_equal(terra::values(gem15_layer(r, "dsm_std"), mat = FALSE),
               rep(2, 4))
})

test_that("get_gem15 rejects invalid input", {
  expect_error(from_limits(11, 10, 46, 47), "less than")
  expect_error(from_limits(10, 11, 47, 46), "less than")
  expect_error(from_limits(500000, 510000, 46, 47), "degrees")
  expect_error(from_limits("10", 11, 46, 47), "single numbers")
  expect_error(from_limits(10, 11, 46, 47, layer = "dem"), "should be one of")
  expect_error(suppressWarnings(
    from_limits(10.1, 10.2, 46.1, 46.2, url = tempfile("gem15"))
  ), "No GEM-15 data found")
})

test_that("gem15_extent derives the extent from spatial objects", {
  none <- list(xmin = NULL, xmax = NULL, ymin = NULL, ymax = NULL)
  extent <- function(x, buffer = 0) gem15_extent(x, none, buffer)
  e <- c(10.5, 10.7, 51.7, 51.9)

  # Limits
  limits <- list(xmin = 10.5, xmax = 10.7, ymin = 51.7, ymax = 51.9)
  expect_equal(gem15_extent(NULL, limits, 0), e)
  expect_equal(gem15_extent(NULL, limits, 0.1), c(10.4, 10.8, 51.6, 52))

  # SpatExtent
  expect_equal(extent(terra::ext(e)), e)
  expect_equal(extent(terra::ext(e), 0.1), c(10.4, 10.8, 51.6, 52))

  # Grids in longitude and latitude, and projected grids
  r <- terra::rast(terra::ext(e), resolution = 0.01, crs = "EPSG:4326")
  expect_equal(extent(r), e)
  utm <- terra::rast(xmin = 6e5, xmax = 7e5, ymin = 57e5, ymax = 58e5,
                     resolution = 1000, crs = "EPSG:32632")
  b <- extent(utm)
  ll <- terra::project(terra::crds(terra::as.points(terra::ext(utm))),
                       "EPSG:32632", "EPSG:4326")
  expect_true(all(ll[, 1] >= b[1] - 1e-9 & ll[, 1] <= b[2] + 1e-9))
  expect_true(all(ll[, 2] >= b[3] - 1e-9 & ll[, 2] <= b[4] + 1e-9))
  expect_equal(b[1:2], range(ll[, 1]), tolerance = 1e-6)

  # Vector data: bounding box of all geometries
  p <- terra::vect(cbind(c(10.5, 10.7, 10.6), c(51.8, 51.7, 51.9)),
                   crs = "EPSG:4326")
  expect_equal(extent(p), e)
  expect_equal(extent(terra::project(p, "EPSG:32632")), e, tolerance = 1e-8)
  expect_equal(extent(terra::wrap(p)), e)
  # A single point needs a buffer
  expect_error(extent(p[1]), "buffer")
  expect_equal(extent(p[1], 0.1), c(10.4, 10.6, 51.7, 51.9))

  # The buffer does not exceed the valid range
  expect_equal(extent(terra::ext(-179.9, -179, 83, 89.9), 0.5),
               c(-180, -178.5, 82.5, 90))
})

test_that("get_gem15 accepts spatial objects", {
  url <- tempfile("gem15")
  write_tile(file.path(url, "p40_p10/w11s47"), 11, 47, 32632)
  e <- terra::ext(11.3, 11.4, 47.3, 47.4)
  ref <- get_gem15(xmin = 11.3, xmax = 11.4, ymin = 47.3, ymax = 47.4,
                   url = url)
  expect_equal(terra::values(get_gem15(e, url = url)), terra::values(ref))
  v <- terra::as.polygons(e, crs = "EPSG:4326")
  expect_equal(terra::values(get_gem15(v, url = url)), terra::values(ref))
  # The result covers the grid from which the extent is derived
  r <- terra::rast(terra::ext(ref), resolution = 240, crs = "EPSG:32632")
  out <- get_gem15(r, buffer = 0.01, url = url)
  expect_false(anyNA(terra::extract(out, terra::crds(r, na.rm = FALSE))[[1]]))
})

test_that("get_gem15 rejects invalid extents", {
  e <- terra::ext(10, 11, 46, 47)
  expect_error(get_gem15(), "single numbers")
  expect_error(get_gem15(xmin = 10, xmax = 11), "single numbers")
  expect_error(get_gem15(10, 11, 46, 47), "argument names")
  expect_error(get_gem15(e, xmin = 10), "not both")
  expect_error(get_gem15("dem.tif"), "must be a SpatRaster, SpatVector")
  expect_error(get_gem15(terra::ext(5e5, 6e5, 52e5, 53e5)), "degrees")
  expect_error(get_gem15(mat2rast(matrix(1, 2, 2), crs = "")),
               "no coordinate reference system")
  expect_error(get_gem15(e, buffer = -1), "'buffer' must be")
  expect_error(get_gem15(e, buffer = c(1, 2)), "'buffer' must be")
})
