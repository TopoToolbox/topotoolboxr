test_that("Tests excesstopography", {
  dem <- terra::rast(system.file("ex/elev.tif", package = "terra"))
  dem <- terra::project(dem, "EPSG:32632", res = 90.0)
  expect_silent(dem_ext <- excesstopography(dem, tan(20 * pi / 180)))
  expect_true(inherits(dem_ext, "SpatRaster"))
  expect_true(all(terra::values(dem_ext) <= terra::values(dem), na.rm=TRUE))

  ts <- dem
  terra::values(ts) <- runif(terra::size(ts))
  expect_silent(dem_ext <- excesstopography(dem, ts))
  expect_true(all(terra::values(dem_ext) <= terra::values(dem), na.rm=TRUE))
})

# A profile that is constant along the rows reduces the eikonal equation to
# one dimension, for which the solution is known: the lowest surface that
# is nowhere above the DEM and has a slope of at most s is
# min over j of (z_j + s * cellsize * |i - j|)
test_that("both methods agree with the one-dimensional solution", {
  prof <- c(80, 75, 100, 130, 90, 60, 61, 120, 200, 20, 15, 70, 150, 90)
  cs <- 10
  s <- 0.8
  dem <- mat2rast(matrix(rep(prof, each = 6), 6, length(prof)), cs)
  ref <- vapply(seq_along(prof), function(i) {
    min(prof + s * cs * abs(i - seq_along(prof)))
  }, numeric(1))
  for (method in c("fsm2d", "fmm2d")) {
    u <- excesstopography(dem, s, method = method)
    m <- matrix(terra::values(u, mat = FALSE), 6, byrow = TRUE)
    expect_equal(m, matrix(rep(ref, each = 6), 6), tolerance = 1e-5,
                 info = method)
  }
  # method names can be abbreviated, if the abbreviation is unique
  expect_equal(terra::values(excesstopography(dem, s, "fs")),
               terra::values(excesstopography(dem, s, "fsm2d")))
  expect_error(excesstopography(dem, s, "fmm"), "method")
})

test_that("fast sweeping and fast marching give the same surface", {
  set.seed(5)
  dem <- mat2rast(matrix(runif(30 * 40, 0, 300), 30, 40), 10)
  # Constant and variable threshold slopes
  expect_equal(terra::values(excesstopography(dem, 0.7, "fsm2d")),
               terra::values(excesstopography(dem, 0.7, "fmm2d")),
               tolerance = 1e-5)
  ts <- mat2rast(matrix(runif(30 * 40, 0.2, 1), 30, 40), 10)
  a <- excesstopography(dem, ts, "fsm2d")
  b <- excesstopography(dem, ts, "fmm2d")
  expect_equal(terra::values(a), terra::values(b), tolerance = 1e-5)
  # (the output is single precision, hence the tolerance)
  expect_true(all(terra::values(a) <= terra::values(dem) + 1e-4))
  # A steeper threshold gives a surface that is closer to the DEM
  expect_true(all(terra::values(excesstopography(dem, 0.2)) <=
                    terra::values(excesstopography(dem, 0.7)) + 1e-4))
  # Missing values stay missing, and they do not spread
  z <- matrix(runif(30 * 40, 0, 300), 30, 40)
  z[5, 7] <- NA
  for (method in c("fsm2d", "fmm2d")) {
    u <- terra::values(excesstopography(mat2rast(z, 10), 0.7, method),
                       mat = FALSE)
    expect_equal(sum(is.na(u)), 1, info = method)
    expect_true(is.na(u[(5 - 1) * 40 + 7]), info = method)
  }
})

test_that("the lithology changes the threshold slope with elevation", {
  # One row: the lowest cell is at 0 and all others at 500. In the weak
  # layer (top at 45) the threshold slope is 1, above it 0.25. The cells
  # at 10, 20, 30 and 40 m lie in the lower layer; the proposal for the next
  # cell (50 m) lies above the layer, so that the slope of the upper layer
  # is used from there: 40 + 2.5 * (1, 2, 3, ...)
  expected <- c(10 * (0:4), 40 + 2.5 * (1:7))
  slopes <- c(1, 0.25)
  dem_row <- mat2rast(matrix(c(0, rep(500, 11)), 1), 10)
  lith_row <- c(dem_row * 0 + 45, dem_row * 0 + 1000)
  u <- excesstopography(dem_row, slopes, "fmm3d", lith_row)
  expect_equal(terra::values(u, mat = FALSE), expected, tolerance = 1e-5)
  # The same along a column, which detects mixed up rows and columns
  dem_col <- mat2rast(matrix(c(0, rep(500, 11)), 12, 1), 10)
  lith_col <- c(dem_col * 0 + 45, dem_col * 0 + 1000)
  u <- excesstopography(dem_col, slopes, "fmm3d", lith_col)
  expect_equal(terra::values(u, mat = FALSE), expected, tolerance = 1e-5)
})

test_that("fmm3d reduces to the two-dimensional method in simple cases", {
  set.seed(5)
  dem <- mat2rast(matrix(runif(30 * 40, 0, 300), 30, 40), 10)
  ref <- terra::values(excesstopography(dem, 0.7, "fmm2d"))
  # Equal slopes in all layers
  L <- c(dem - 100, dem)
  expect_equal(terra::values(excesstopography(dem, c(0.7, 0.7), "fmm3d", L)),
               ref, tolerance = 1e-5)
  # The first layer reaches above the surface: only its slope is used
  L <- c(dem + 1000, dem + 2000)
  expect_equal(terra::values(excesstopography(dem, c(0.7, 0.2), "fmm3d", L)),
               ref, tolerance = 1e-5)
  # The first layer lies far below the surface: only the second slope is used
  L <- c(dem - 1000, dem + 2000)
  expect_equal(terra::values(excesstopography(dem, c(0.7, 0.2), "fmm3d", L)),
               terra::values(excesstopography(dem, 0.2, "fmm2d")),
               tolerance = 1e-5)
  # A mixture lies between the surfaces of the two slopes
  L <- c(dem * 0 + 150, dem * 0 + 400)
  mix <- terra::values(excesstopography(dem, c(0.7, 0.2), "fmm3d", L))
  lo <- terra::values(excesstopography(dem, 0.2, "fmm2d"))
  expect_true(all(lo <= mix + 1e-4) && all(mix <= ref + 1e-4))
})

test_that("wrong input gives clear errors", {
  dem <- mat2rast(matrix(runif(20), 4, 5), 10)
  L <- c(dem, dem + 1)
  expect_error(excesstopography(dem, 0.5, "fsm3d"), "method")
  expect_error(excesstopography(dem, "a"), "single number or a SpatRaster")
  expect_error(excesstopography(dem, c(0.5, 0.6)), "single number or a SpatRaster")
  shifted <- terra::shift(dem, dx = 100)
  expect_error(excesstopography(dem, shifted), "aligned")
  expect_error(excesstopography(dem, c(0.5, 0.6), "fmm3d"), "required")
  expect_error(excesstopography(dem, 0.5, "fmm3d", L), "one value per layer")
  expect_error(excesstopography(dem, c(0.5, 0.6), "fmm3d", L[[1]]),
               "one value per layer")
  expect_error(excesstopography(dem, c(0.5, 0.6), "fmm3d",
                                c(shifted, shifted)), "aligned")
  expect_error(excesstopography(dem, 0.5, "fmm2d", lithstack = L),
               "only be used")
  expect_error(excesstopography(dem, c(0.5, 0.6), "fmm3d", lithstack = 1),
               "SpatRaster")
})

test_that("each method calls its own routine", {
  expect_equal(topotoolboxr:::.excesstopography_routine("fsm2d"),
               "wrap_excesstopography")
  expect_equal(topotoolboxr:::.excesstopography_routine("fmm2d"),
               "wrap_excesstopography_fmm2d")
})
