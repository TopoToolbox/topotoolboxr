# Coordinates of the cell centers of a grid, as matrices
cell_xy <- function(r) {
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  list(x = matrix(xy[, 1], terra::nrow(r), byrow = TRUE),
       y = matrix(xy[, 2], terra::nrow(r), byrow = TRUE))
}

layer_mat <- function(g, name) {
  matrix(terra::values(g[[name]], mat = FALSE), terra::nrow(g), byrow = TRUE)
}

test_that("the gradient of a plane is exact, also at the borders", {
  r <- mat2rast(matrix(0, 9, 14), cellsize = 30)
  xy <- cell_xy(r)
  # Elevation increases to the east and to the north
  z <- 2 * xy$x + 3 * xy$y
  dem <- r
  terra::values(dem) <- c(t(z))
  g <- gradient_secondorder(dem)
  expect_equal(names(g), c("dzdx", "dzdy"))
  expect_true(terra::compareGeom(g, dem, stopOnError = FALSE))
  expect_equal(layer_mat(g, "dzdx"), matrix(2, 9, 14), tolerance = 1e-5)
  expect_equal(layer_mat(g, "dzdy"), matrix(3, 9, 14), tolerance = 1e-5)
  # The sign flips if the elevation decreases to the east and to the south
  terra::values(dem) <- c(t(-2 * xy$x - 3 * xy$y))
  g <- gradient_secondorder(dem)
  expect_equal(layer_mat(g, "dzdx"), matrix(-2, 9, 14), tolerance = 1e-5)
  expect_equal(layer_mat(g, "dzdy"), matrix(-3, 9, 14), tolerance = 1e-5)
})

test_that("second-order differences are exact for a quadratic surface", {
  r <- mat2rast(matrix(0, 8, 11), cellsize = 10)
  xy <- cell_xy(r)
  # Measure the coordinates from the center of the grid, so that the values
  # stay small and single precision is enough
  x <- xy$x - 55
  y <- xy$y - 40
  dem <- r
  terra::values(dem) <- c(t(0.01 * x^2 - 0.02 * x * y + 0.03 * y^2))
  g <- gradient_secondorder(dem)
  expect_equal(layer_mat(g, "dzdx"), 0.02 * x - 0.02 * y, tolerance = 1e-4,
               ignore_attr = TRUE)
  expect_equal(layer_mat(g, "dzdy"), -0.02 * x + 0.06 * y, tolerance = 1e-4,
               ignore_attr = TRUE)
})

test_that("the error of a smooth surface falls with the square of the cell size", {
  err <- function(cs) {
    n <- round(300 / cs)
    r <- mat2rast(matrix(0, n, n), cellsize = cs)
    xy <- cell_xy(r)
    dem <- r
    terra::values(dem) <- c(t(sin(xy$x / 60) * cos(xy$y / 90)))
    g <- gradient_secondorder(dem)
    ex <- cos(xy$x / 60) / 60 * cos(xy$y / 90)
    ey <- -sin(xy$x / 60) * sin(xy$y / 90) / 90
    max(abs(layer_mat(g, "dzdx") - ex), abs(layer_mat(g, "dzdy") - ey))
  }
  # Halving the cell size cuts the error by about four
  ratio <- err(20) / err(10)
  expect_gt(ratio, 3)
  expect_lt(ratio, 5)
})

test_that("wrong input gives a clear error", {
  expect_error(gradient_secondorder(matrix(1, 3, 3)), "SpatRaster")
})
