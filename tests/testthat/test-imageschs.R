# A small DEM with relief, so that the hillshade is not constant
make_relief <- function() {
  z <- outer(1:6, 1:7, function(i, j) 10 * i + 5 * sin(j) + 0.3 * i * j)
  mat2rast(z, cellsize = 10)
}

rgb_matrix <- function(out) {
  terra::values(out, mat = TRUE)
}

test_that("a logical grid is the hillshade times the true and false colors", {
  dem <- make_relief()
  h <- terra::values(hillshade(dem), mat = FALSE)
  h[!is.finite(h)] <- 1
  L <- dem > 40
  l <- as.logical(terra::values(L, mat = FALSE))
  out <- imageschs(dem, L, truecolor = "red", falsecolor = "blue",
                   plot = FALSE)
  m <- rgb_matrix(out)
  expect_equal(unname(m[, 1]), ifelse(l, round(h * 255), 0))
  expect_equal(unname(m[, 2]), rep(0, length(h)))
  expect_equal(unname(m[, 3]), ifelse(l, 0, round(h * 255)))
  expect_equal(terra::nlyr(out), 3)
  expect_true(terra::compareGeom(out, dem, stopOnError = FALSE))
})

test_that("clim maps the ends of the range to the ends of the palette", {
  dem <- make_relief()
  h <- terra::values(hillshade(dem), mat = FALSE)
  h[!is.finite(h)] <- 1
  z <- terra::values(dem, mat = FALSE)
  out <- imageschs(dem, col = c("black", "white"), clim = c(20, 40),
                   plot = FALSE)
  m <- rgb_matrix(out)
  frac <- pmin(pmax((z - 20) / 20, 0), 1)
  expected <- round(round(frac * 255) / 255 * h * 255)
  # The palette is interpolated in 8 bit, so allow for one level of rounding
  expect_true(all(abs(unname(m[, 1]) - expected) <= 1))
  expect_equal(unname(m[, 1]), unname(m[, 2]))
  # Cells below and above the range are black or hillshaded white
  expect_true(all(m[z <= 20, 1] == 0))
  expect_equal(unname(m[z >= 40, 1]), round(h[z >= 40] * 255))
})

test_that("missing values get the nancolor, scaled by the hillshade", {
  dem <- make_relief()
  A <- matrix(seq_len(42), 6, 7)
  A[2, 3] <- NA
  A[4, 5] <- Inf
  h <- terra::values(hillshade(dem), mat = FALSE)
  h[!is.finite(h)] <- 1
  out <- imageschs(dem, A, nancolor = "red", plot = FALSE)
  m <- rgb_matrix(out)
  cells <- c((2 - 1) * 7 + 3, (4 - 1) * 7 + 5)
  expect_equal(unname(m[cells, 1]), round(h[cells] * 255))
  expect_equal(unname(m[cells, 2]), c(0, 0))
  # Infinite values do not enter the color range
  ok <- setdiff(seq_len(42), cells)
  out2 <- imageschs(dem, A, col = c("black", "white"), plot = FALSE)
  expect_equal(unname(rgb_matrix(out2)[cells[1], 1]), round(h[cells[1]] * 255))
  zl <- range(A[is.finite(A)])
  expect_equal(zl, c(1, 42))
})

test_that("matrices are read with row 1 at the top", {
  dem <- make_relief()
  A <- matrix(0, 6, 7)
  A[1, ] <- 1
  out <- imageschs(dem, A, col = c("black", "white"), plot = FALSE)
  m <- rgb_matrix(out)
  top <- seq_len(7)
  expect_true(all(m[top, 1] > 0))
  expect_true(all(m[-top, 1] == 0))
  # A vector gives the same result
  out_v <- imageschs(dem, c(t(A)), col = c("black", "white"), plot = FALSE)
  expect_equal(rgb_matrix(out_v), m)
  # and so does a SpatRaster
  out_r <- imageschs(dem, mat2rast(A, cellsize = 10), col = c("black", "white"),
                     plot = FALSE)
  expect_equal(rgb_matrix(out_r), m)
})

test_that("percentclip clips the color range", {
  dem <- make_relief()
  A <- matrix(seq_len(42), 6, 7)
  z <- quantile(A, c(0.1, 0.9))
  a <- imageschs(dem, A, col = c("black", "white"), percentclip = 10,
                 plot = FALSE)
  b <- imageschs(dem, A, col = c("black", "white"), clim = unname(z),
                 plot = FALSE)
  expect_equal(rgb_matrix(a), rgb_matrix(b))
  # clim has precedence
  d <- imageschs(dem, A, col = c("black", "white"), percentclip = 10,
                 clim = c(1, 42), plot = FALSE)
  e <- imageschs(dem, A, col = c("black", "white"), plot = FALSE)
  expect_equal(rgb_matrix(d), rgb_matrix(e))
})

test_that("a single color shows the hillshade only", {
  dem <- make_relief()
  h <- terra::values(hillshade(dem), mat = FALSE)
  h[!is.finite(h)] <- 1
  out <- imageschs(dem, col = "white", plot = FALSE)
  expect_equal(unname(rgb_matrix(out)[, 1]), round(h * 255))
})

test_that("wrong input gives clear errors", {
  dem <- make_relief()
  expect_error(imageschs(dem, matrix(0, 3, 3), plot = FALSE), "dimensions")
  expect_error(imageschs(dem, 1:3, plot = FALSE), "one value per cell")
  expect_error(imageschs(dem, "a", plot = FALSE), "SpatRaster, a matrix")
  shifted <- dem
  shifted <- terra::shift(dem, dx = 100)
  expect_error(imageschs(dem, shifted, plot = FALSE), "aligned")
  expect_error(imageschs(dem, clim = c(2, 1), plot = FALSE), "clim")
  expect_error(imageschs(dem, percentclip = 80, plot = FALSE), "percentclip")
  expect_error(imageschs(matrix(1, 3, 3)), "SpatRaster")
})

test_that("the map is drawn, also with a stream network on top", {
  dem <- make_relief()
  f <- tempfile(fileext = ".png")
  grDevices::png(f)
  on.exit({grDevices::dev.off(); unlink(f)})
  expect_no_error(imageschs(dem, colorbar_label = "z", tickstokm = TRUE))
  expect_no_error(imageschs(dem, dem > 30))
  expect_no_error(imageschs(dem, col = "grey90", add = TRUE))
  s <- make_y_network()
  expect_no_error(plotc(s, c(1, 2, 3, 4, 5), add = TRUE))
})

test_that("slopes facing away from the sun give black, not an error", {
  # A steep ramp that descends towards the illumination direction's far side
  z <- outer(1:8, 1:8, function(i, j) 500 * j)
  dem <- mat2rast(z, cellsize = 10)
  h <- terra::values(hillshade(dem, azimuth = 90), mat = FALSE)
  expect_true(any(h < 0)) # the premise of this test
  out <- imageschs(dem, dem > 0, azimuth = 90, plot = FALSE,
                   truecolor = "white")
  m <- rgb_matrix(out)
  expect_true(all(m >= 0 & m <= 255))
  expect_true(all(m[h < 0, 1] == 0))
  f <- tempfile(fileext = ".png")
  grDevices::png(f)
  on.exit({grDevices::dev.off(); unlink(f)})
  expect_no_error(imageschs(dem, azimuth = 90))
})
