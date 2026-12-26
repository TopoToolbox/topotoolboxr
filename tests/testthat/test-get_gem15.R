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
  out <- get_gem15(11.7, 12.2, 46.9, 47.2, url = url)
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
  out <- get_gem15(11.3, 11.4, 47.3, 47.4, url = url)
  xy <- terra::crds(out)
  expect_identical(terra::extract(out, xy)[[1]],
                   terra::extract(tile, xy)[[1]])

  # The grid is written to a file
  f <- tempfile(fileext = ".tif")
  get_gem15(11.3, 11.4, 47.3, 47.4, filename = f, url = url)
  expect_equal(terra::values(terra::rast(f)), terra::values(out))

  # Missing tiles
  expect_warning(out <- get_gem15(11.3, 11.4, 47.9, 48.05, url = url),
                 "w11s48")
  expect_elevations(out)
})

test_that("get_gem15 returns the layers of the surface model", {
  url <- tempfile("gem15")
  write_tile(file.path(url, "m10_m100/wm91sm1"), -91, -1, 32715, "dsm")
  layers <- c("dsm", "dsm_percentile_5", "dsm_percentile_50",
              "dsm_percentile_95", "dsm_std")
  for (i in seq_along(layers)) {
    out <- get_gem15(-90.6, -90.4, -0.6, -0.4, layer = layers[i], url = url)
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
  expect_error(get_gem15(11, 10, 46, 47), "less than")
  expect_error(get_gem15(10, 11, 47, 46), "less than")
  expect_error(get_gem15(500000, 510000, 46, 47), "degrees")
  expect_error(get_gem15("10", 11, 46, 47), "single numbers")
  expect_error(get_gem15(10, 11, 46, 47, layer = "dem"), "should be one of")
  expect_error(suppressWarnings(
    get_gem15(10.1, 10.2, 46.1, 46.2, url = tempfile("gem15"))
  ), "No GEM-15 data found")
})
