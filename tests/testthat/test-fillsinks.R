test_that("Tests fillsinks missing data handling against reference.", {
  # Tests on functioning
  dem <- terra::rast(system.file("ex/elev.tif", package = "terra"))
  dem <- terra::project(dem, "EPSG:32632", res = 90.0)
  expect_silent(fd <- fillsinks(GRIDobj(dem)))
  expect_true(inherits(fd, "GRIDobj"))
  expect_silent(fd <- fillsinks(dem))
  expect_true(inherits(fd, "SpatRaster"))
  expect_equal(terra::values(fillsinks(dem, hybrid = TRUE)),
               terra::values(fillsinks(dem, hybrid = FALSE)))
  vals <- terra::values(fd)
  expect_equal(c(min(vals, na.rm = TRUE),
                 mean(vals, na.rm = TRUE),
                 max(vals, na.rm = TRUE)),
               c(141.0609, 349.0915, 546.6021),
               tolerance = 1e-6)
})

test_that("fillsinks reads a user 'bc' matrix in the right orientation", {
  z <- matrix(10, 5, 7)
  z[2, 5] <- 1 # a pit, off the diagonal of a non-square grid
  dem <- GRIDobj(z, 1)
  bc <- matrix(0, 5, 7)
  bc[c(1, 5), ] <- 1
  bc[, c(1, 7)] <- 1
  value <- function(g) terra::as.matrix(g$raster, wide = TRUE)[2, 5]

  for (hybrid in c(TRUE, FALSE)) {
    expect_equal(value(fillsinks(dem, bc = bc, hybrid = hybrid)), 10)
    fixed <- bc
    fixed[2, 5] <- 1 # fixing the pit must preserve it
    expect_equal(value(fillsinks(dem, bc = fixed, hybrid = hybrid)), 1)
  }
  expect_error(fillsinks(dem, bc = t(bc)), "dimensions do not match")
  expect_error(fillsinks(dem, bc = bc * 2), "0s and 1s")
})
