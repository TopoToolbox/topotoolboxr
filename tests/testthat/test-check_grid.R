small_dem <- function() {
  mat2rast(matrix(c(5, 4, 3, 6, 5, 4, 7, 6, 5), 3, 3, byrow = TRUE))
}

test_that("check_grid returns a valid SpatRaster unchanged", {
  r <- small_dem()
  out <- check_grid(r)
  expect_s4_class(out, "SpatRaster")
  expect_equal(terra::values(out, mat = FALSE), terra::values(r, mat = FALSE))
  expect_equal(as.vector(terra::ext(out)), as.vector(terra::ext(r)))
  expect_equal(terra::crs(out), terra::crs(r))
})

test_that("check_grid unwraps a PackedSpatRaster", {
  data(srtm_bigtujunga30m_utm11)
  out <- check_grid(srtm_bigtujunga30m_utm11)
  expect_s4_class(out, "SpatRaster")
  expect_equal(dim(out)[1:2], c(643, 1197))
})

test_that("check_grid accepts a grid without a coordinate reference system", {
  r <- mat2rast(matrix(1:6, 2, 3), crs = "")
  expect_s4_class(check_grid(r), "SpatRaster")
})

test_that("check_grid rejects input that is not a SpatRaster", {
  expect_error(check_grid(matrix(1:4, 2, 2)), "must be a SpatRaster")
  expect_error(check_grid("dem.tif"), "must be a SpatRaster")
  expect_error(check_grid(list(raster = small_dem())), "must be a SpatRaster")
  expect_error(check_grid(NULL), "must be a SpatRaster")
})

test_that("check_grid requires a single layer", {
  r <- c(small_dem(), small_dem())
  expect_error(check_grid(r), "single layer.*2 layers")
  expect_s4_class(check_grid(r[[1]]), "SpatRaster")
})

test_that("check_grid requires square cells", {
  r <- terra::rast(nrows = 10, ncols = 20, xmin = 0, xmax = 200, ymin = 0,
                   ymax = 25, crs = "EPSG:25833")
  terra::values(r) <- seq_len(200)
  expect_error(check_grid(r), "must be square.*xres = 10, yres = 2.5")
  # A tiny difference caused by rounding of the extent is tolerated
  r2 <- terra::rast(ncols = 7, nrows = 7, xmin = 0.1, xmax = 0.8,
                    ymin = 0.2, ymax = 0.9, crs = "EPSG:25833")
  terra::values(r2) <- seq_len(49)
  expect_false(terra::xres(r2) == terra::yres(r2))
  expect_s4_class(check_grid(r2), "SpatRaster")
  # A clear difference is not
  r3 <- terra::rast(ncols = 7, nrows = 7, xmin = 0, xmax = 0.7, ymin = 0,
                    ymax = 0.707, crs = "EPSG:25833")
  terra::values(r3) <- seq_len(49)
  expect_error(check_grid(r3), "must be square")
})

test_that("check_grid requires a projected coordinate reference system", {
  r <- terra::rast(nrows = 10, ncols = 20, xmin = 0, xmax = 2, ymin = 40,
                   ymax = 41, crs = "EPSG:4326")
  terra::values(r) <- seq_len(200)
  expect_error(check_grid(r), "projected coordinate reference system")
})

test_that("check_grid requires values", {
  r <- terra::rast(nrows = 3, ncols = 3, crs = "EPSG:25833")
  expect_error(check_grid(r), "has no values")
})

test_that("check_grid reads file-backed rasters into memory", {
  r <- small_dem()
  names(r) <- "elevation"
  f <- tempfile(fileext = ".tif")
  terra::writeRaster(r, f)
  on.exit(unlink(f))
  fb <- terra::rast(f)
  expect_false(terra::inMemory(fb))
  out <- check_grid(fb)
  expect_true(terra::inMemory(out))
  expect_equal(terra::values(out, mat = FALSE), terra::values(r, mat = FALSE))
  expect_equal(names(out), "elevation")
  expect_equal(terra::crs(out), terra::crs(r))
  expect_equal(as.vector(terra::ext(out)), as.vector(terra::ext(r)))
})

test_that("error messages name the argument", {
  expect_error(check_grid(1, name = "dem"), "'dem' must be a SpatRaster")
  expect_error(fillsinks("a"), "'dem' must be a SpatRaster")
  expect_error(gwdt_computecosts(small_dem(), small_dem(), 1),
               "'filled_dem' must be a SpatRaster")
})

test_that("every function that takes a grid enforces the requirements", {
  nonsquare <- terra::rast(nrows = 6, ncols = 12, xmin = 0, xmax = 120,
                           ymin = 0, ymax = 15, crs = "EPSG:25833")
  terra::values(nonsquare) <- runif(72)
  multilayer <- c(small_dem(), small_dem())
  lonlat <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 4, ymin = 40,
                        ymax = 44, crs = "EPSG:4326")
  terra::values(lonlat) <- runif(16)

  functions <- list(
    fillsinks = fillsinks,
    gradient8 = gradient8,
    hillshade = hillshade,
    identifyflats = identifyflats,
    gwdt = gwdt,
    excesstopography = function(x) excesstopography(x, 0.5),
    FLOWobj = FLOWobj,
    flow_routing_d8_carve = flow_routing_d8_carve,
    flow_routing_d8_edgelist = flow_routing_d8_edgelist,
    gwdt_computecosts = function(x) gwdt_computecosts(x, x, x),
    randomize = randomize,
    info = info,
    plotdem = plotdem
  )
  for (name in names(functions)) {
    for (bad in list(nonsquare, multilayer, lonlat)) {
      expect_error(functions[[name]](bad), "must be square|single layer|projected",
                   info = name)
    }
  }
})

test_that("functions accept the packed example data and return a SpatRaster", {
  data(srtm_bigtujunga30m_utm11)
  expect_s4_class(fillsinks(srtm_bigtujunga30m_utm11), "SpatRaster")
  expect_s4_class(FLOWobj(srtm_bigtujunga30m_utm11)$raster, "SpatRaster")
})

test_that("functions return the same type for file-backed input", {
  f <- tempfile(fileext = ".tif")
  terra::writeRaster(small_dem(), f)
  on.exit(unlink(f))
  out <- gradient8(terra::rast(f))
  expect_s4_class(out, "SpatRaster")
  expect_equal(dim(out)[1:2], c(3, 3))
})
