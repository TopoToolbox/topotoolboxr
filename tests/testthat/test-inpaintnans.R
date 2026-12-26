z_of <- function(r) terra::as.matrix(r, wide = TRUE)

test_that("inpaintnans solves the Laplace equation", {
  set.seed(1)
  z <- matrix(runif(20 * 30, 100, 200), 20, 30)
  full <- z
  z[5:12, 6:14] <- NA
  z[8, 15:22] <- NA
  z[15, 20] <- NA
  void <- is.na(z)
  out <- z_of(inpaintnans(mat2rast(z)))
  expect_false(anyNA(out))
  # Valid cells do not change
  expect_equal(out[!void], full[!void])
  # Each filled cell is the mean of its four neighbors
  ix <- which(void, arr.ind = TRUE)
  neighbors <- (out[cbind(ix[, 1] - 1, ix[, 2])] +
                  out[cbind(ix[, 1] + 1, ix[, 2])] +
                  out[cbind(ix[, 1], ix[, 2] - 1)] +
                  out[cbind(ix[, 1], ix[, 2] + 1)]) / 4
  expect_equal(out[void], neighbors)
})

test_that("inpaintnans reconstructs a plane", {
  z <- outer(1:15, 1:25, function(i, j) 3 * i - 2 * j + 100)
  zn <- z
  zn[4:11, 5:20] <- NA
  expect_equal(z_of(inpaintnans(mat2rast(zn))), z, ignore_attr = TRUE)
})

test_that("inpaintnans does not fill voids connected to the edges", {
  z <- matrix(1, 10, 10)
  z[1:3, 4] <- NA      # touches the upper edge
  z[4, 5] <- NA        # connected to it by a diagonal
  z[7, 7] <- NA        # enclosed
  z[6:8, 10] <- NA     # right edge
  z[10, 2] <- NA       # lower edge
  out <- z_of(inpaintnans(mat2rast(z)))
  expected <- z
  expected[7, 7] <- 1
  expect_equal(is.na(out), is.na(expected), ignore_attr = TRUE)
  expect_equal(out[7, 7], 1)
  # Nothing to interpolate from
  r <- mat2rast(matrix(NA_real_, 5, 5))
  expect_true(all(is.na(terra::values(inpaintnans(r)))))
})

test_that("inpaintnans fills voids with up to k cells", {
  z <- matrix(1, 12, 12)
  z[3, 3:5] <- NA      # 3 cells
  z[7, 7] <- NA        # 2 cells with conn = 8, 1 + 1 with conn = 4
  z[8, 8] <- NA
  count <- function(...) {
    sum(is.na(terra::values(inpaintnans(mat2rast(z), ...))))
  }
  expect_equal(count(), 0)
  expect_equal(count(k = 3), 0)
  expect_equal(count(k = 2), 3)
  expect_equal(count(k = 1), 5)
  expect_equal(count(k = 1, conn = 4), 3)
  expect_equal(count(k = 0), 5)
})

test_that("inpaintnans keeps the geometry and handles grids without voids", {
  r <- mat2rast(matrix(as.numeric(1:20), 4, 5), cellsize = 30)
  names(r) <- "dem"
  expect_equal(terra::values(inpaintnans(r)), terra::values(r))
  r[2, 3] <- NaN
  out <- inpaintnans(r)
  expect_true(terra::compareGeom(out, r))
  expect_equal(names(out), "dem")
  expect_equal(z_of(out)[2, 3], 10)
})

test_that("inpaintnans rejects invalid input", {
  r <- mat2rast(matrix(1, 3, 3))
  expect_error(inpaintnans(matrix(1, 3, 3)), "must be a SpatRaster")
  expect_error(inpaintnans(r, k = -1), "'k' must be")
  expect_error(inpaintnans(r, k = "a"), "'k' must be")
  expect_error(inpaintnans(r, conn = 6), "'conn' must be 4 or 8")
})
