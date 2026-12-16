test_that("aggregate_grid aggregates a grid to a coarser grid", {
  z <- matrix(as.numeric(1:36), 6, 6, byrow = TRUE)
  fine <- mat2rast(z)
  coarse <- terra::rast(terra::ext(fine), resolution = 2,
                        crs = terra::crs(fine))
  for (fun in c("mean", "median", "min", "max", "sum", "sd")) {
    expected <- terra::aggregate(fine, fact = 2, fun = fun)
    out <- aggregate_grid(coarse, grid1 = fine, aggfun = fun)
    expect_equal(terra::values(out, mat = FALSE),
                 terra::values(expected, mat = FALSE), info = fun)
  }
  out <- aggregate_grid(coarse, grid1 = fine)
  expect_equal(dim(out)[1:2], c(3, 3))
  expect_equal(as.vector(terra::ext(out)), as.vector(terra::ext(coarse)))
  expect_equal(terra::crs(out), terra::crs(coarse))
  # Top left coarse cell: mean of 1, 2, 7, 8
  expect_equal(terra::values(out)[1], mean(c(1, 2, 7, 8)))
})

test_that("aggregate_grid ignores missing values of the fine grid", {
  z <- matrix(as.numeric(1:16), 4, 4, byrow = TRUE)
  z[1, 1] <- NA
  fine <- mat2rast(z)
  coarse <- terra::rast(terra::ext(fine), resolution = 2,
                        crs = terra::crs(fine))
  out <- aggregate_grid(coarse, grid1 = fine)
  expect_equal(terra::values(out)[1], mean(c(2, 5, 6)))
})

test_that("aggregate_grid aggregates points", {
  coarse <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 20, ymin = 0,
                        ymax = 20, crs = "EPSG:25833")
  pts <- data.frame(x = c(2, 4, 15), y = c(18, 16, 3), z = c(10, 20, 5))
  out <- aggregate_grid(coarse, xyz = pts)
  # Cells in row-major order: upper left, upper right, lower left, lower right
  expect_equal(terra::values(out, mat = FALSE), c(15, NA, NA, 5))
  expect_equal(terra::values(aggregate_grid(coarse, xyz = pts,
                                            aggfun = "max"), mat = FALSE),
               c(20, NA, NA, 5))
  expect_equal(terra::values(aggregate_grid(coarse, xyz = pts,
                                            aggfun = "count"), mat = FALSE),
               c(2, NA, NA, 1))
  # Without z values, the result marks cells that contain points
  out <- aggregate_grid(coarse, xy = pts[, 1:2])
  expect_equal(terra::values(out, mat = FALSE), c(1, 0, 0, 1))
  expect_equal(terra::crs(out), terra::crs(coarse))
})

test_that("aggregate_grid validates its input", {
  coarse <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 20, ymin = 0,
                        ymax = 20, crs = "EPSG:25833")
  pts <- data.frame(x = 2, y = 18, z = 1)
  expect_error(aggregate_grid(coarse), "Exactly one")
  expect_error(aggregate_grid(coarse, xyz = pts, xy = pts[, 1:2]),
               "Exactly one")
  expect_error(aggregate_grid(1, xyz = pts), "must be a SpatRaster")
  expect_error(aggregate_grid(coarse, grid1 = 1), "must be a SpatRaster")
  expect_error(aggregate_grid(coarse, xyz = pts[, 1:2]), "three columns")
})
