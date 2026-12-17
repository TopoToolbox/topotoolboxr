# Independent reference: loop over the neighborhood of every cell. A
# structuring element of nr x nc cells has its center in the upper left of
# the central cells if the size is even, i.e. at (n + 1) %/% 2 (1-based).
ref_filter <- function(z, se, fun) {
  nr <- nrow(z); nc <- ncol(z)
  cr <- (nrow(se) + 1) %/% 2
  cc <- (ncol(se) + 1) %/% 2
  out <- z
  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    if (is.na(z[i, j])) next
    vals <- numeric(0)
    for (a in seq_len(nrow(se))) for (b in seq_len(ncol(se))) {
      if (se[a, b] == 0) next
      ii <- i + a - cr
      jj <- j + b - cc
      if (ii < 1 || ii > nr || jj < 1 || jj > nc) next
      if (is.na(z[ii, jj])) next
      vals <- c(vals, z[ii, jj])
    }
    out[i, j] <- fun(vals)
  }
  out
}

filter_mat <- function(r) {
  matrix(terra::values(r, mat = FALSE), nrow = terra::nrow(r), byrow = TRUE)
}

# A non-square grid with distinct integer values, so that mixing up rows
# and columns is detected. The values are exact in single precision.
set.seed(10)
z0 <- matrix(sample(1000, 12 * 17), 12, 17)

test_that("square windows agree with the reference, also for even widths", {
  dem <- mat2rast(z0)
  for (w in c(1, 2, 3, 4, 5, 8)) {
    se <- matrix(1, w, w)
    expect_equal(filter_mat(min_filter(dem, w)), ref_filter(z0, se, min),
                 info = paste("min, width", w))
    expect_equal(filter_mat(max_filter(dem, w)), ref_filter(z0, se, max),
                 info = paste("max, width", w))
  }
})

test_that("structuring elements of any shape agree with the reference", {
  dem <- mat2rast(z0)
  # Asymmetric shapes detect transposed or mirrored elements
  shapes <- list(
    matrix(1, 1, 3),
    matrix(1, 3, 1),
    matrix(c(1, 0, 0,
             1, 1, 0,
             1, 1, 1), 3, 3, byrow = TRUE),
    matrix(c(0, 1, 0, 1,
             1, 1, 0, 0), 2, 4, byrow = TRUE),
    matrix(c(1, 1, 1, 1, 0), 1, 5)
  )
  for (k in seq_along(shapes)) {
    se <- shapes[[k]]
    expect_equal(filter_mat(min_filter(dem, se)), ref_filter(z0, se, min),
                 info = paste("min, shape", k))
    expect_equal(filter_mat(max_filter(dem, se)), ref_filter(z0, se, max),
                 info = paste("max, shape", k))
  }
  # A logical element is the same as a numeric one
  se <- shapes[[3]]
  expect_equal(filter_mat(min_filter(dem, se == 1)),
               filter_mat(min_filter(dem, se)))
})

test_that("the fast square filter agrees with the general filter", {
  dem <- mat2rast(z0)
  for (w in c(2, 3, 6)) {
    expect_equal(filter_mat(min_filter(dem, w)),
                 filter_mat(min_filter(dem, matrix(1, w, w))))
    expect_equal(filter_mat(max_filter(dem, w)),
                 filter_mat(max_filter(dem, matrix(1, w, w))))
  }
})

test_that("missing values stay missing and are ignored in neighborhoods", {
  z <- z0
  z[c(3, 40, 100, 150, 200)] <- NA
  dem <- mat2rast(z)
  se <- matrix(1, 3, 3)
  expect_equal(filter_mat(min_filter(dem, 3)), ref_filter(z, se, min))
  expect_equal(filter_mat(max_filter(dem, 3)), ref_filter(z, se, max))
  expect_equal(is.na(filter_mat(min_filter(dem, se))), is.na(z))
})

test_that("filters keep the grid and have the expected properties", {
  dem <- mat2rast(z0, cellsize = 30)
  lo <- min_filter(dem, 5)
  hi <- max_filter(dem, 5)
  expect_true(terra::compareGeom(lo, dem, stopOnError = FALSE))
  expect_true(all(terra::values(lo) <= terra::values(dem)))
  expect_true(all(terra::values(hi) >= terra::values(dem)))
  # Opening is anti-extensive, closing is extensive
  expect_true(all(terra::values(max_filter(lo, 5)) <= terra::values(dem)))
  expect_true(all(terra::values(min_filter(hi, 5)) >= terra::values(dem)))
  # A window of 1 changes nothing
  expect_equal(filter_mat(min_filter(dem, 1)), z0)
})

test_that("wrong input gives clear errors", {
  dem <- mat2rast(z0)
  expect_error(min_filter(dem, 0), "kernel")
  expect_error(min_filter(dem, 2.5), "kernel")
  expect_error(max_filter(dem, 300), "kernel")
  expect_error(max_filter(dem, "a"), "kernel")
  expect_error(min_filter(dem, matrix(0, 3, 3)), "non-zero")
  expect_error(min_filter(dem, matrix(NA_real_, 3, 3)), "missing")
  expect_error(min_filter(matrix(1, 3, 3), 3), "SpatRaster")
})
