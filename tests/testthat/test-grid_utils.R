test_that("and combines conditions", {
  r <- mat2rast(matrix(c(1, 2, 3, 4), 2, 2))
  out <- and(r > 1, r < 4)
  expect_s4_class(out, "SpatRaster")
  expect_equal(as.logical(terra::values(out, mat = FALSE)),
               c(FALSE, TRUE, TRUE, FALSE))
  expect_equal(as.logical(terra::values(and(r > 0, r > 1, r > 2),
                                        mat = FALSE)),
               c(FALSE, TRUE, FALSE, TRUE)) # r > 2, values in row-major order
  expect_error(and(r > 1), "Less than two")
  expect_error(and(r > 1, TRUE), "not a SpatRaster")
})

test_that("grids2pm builds a predictor matrix without missing values", {
  a <- mat2rast(matrix(c(1, 2, NA, 4, 5, 6), 2, 3, byrow = TRUE))
  b <- mat2rast(matrix(c(10, 20, 30, NA, 50, 60), 2, 3, byrow = TRUE))
  p <- grids2pm(a = a, b = b)
  expect_equal(p$ix, c(1, 2, 5, 6)) # row-major positions without NA
  expect_equal(p$X, cbind(a = c(1, 2, 5, 6), b = c(10, 20, 50, 60)))
  expect_equal(p$txt, c("a", "b"))
  # A single grid works as well
  expect_equal(nrow(grids2pm(a = a)$X), 5)
  expect_error(grids2pm(a = a, b = terra::aggregate(a, 2)), "do not match")
  expect_error(grids2pm(a = a, b = 1), "not a SpatRaster")
  expect_error(grids2pm(), "No grids")
})

test_that("randomize returns random numbers on the geometry of the input", {
  r <- mat2rast(matrix(0, 4, 5))
  set.seed(1)
  out <- randomize(r)
  expect_s4_class(out, "SpatRaster")
  expect_equal(dim(out), dim(r))
  v <- terra::values(out, mat = FALSE)
  expect_true(all(v >= 0 & v <= 1))
  expect_equal(length(unique(v)), 20)
  v2 <- terra::values(randomize(r, min = 10, max = 11), mat = FALSE)
  expect_true(all(v2 >= 10 & v2 <= 11))
})

test_that("info prints metadata and statistics", {
  r <- mat2rast(matrix(1:6, 2, 3), cellsize = 10)
  expect_output(info(r), "Cellsize: 10")
  expect_output(info(r), "Mean: 3.5")
  expect_output(info(r, show_crs = TRUE), "CRS:")
  invisible(capture.output(res <- info(r)))
  expect_null(res)
})

test_that("plotdem draws a static map", {
  data(srtm_bigtujunga30m_utm11)
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plotdem(srtm_bigtujunga30m_utm11))
  expect_no_error(plotdem(srtm_bigtujunga30m_utm11, col = "Viridis", n = 10,
                          legend = FALSE, axes = FALSE))
  expect_no_error(plotdem(srtm_bigtujunga30m_utm11, zlim = c(500, 1500)))
  expect_no_error(plot(terra::unwrap(srtm_bigtujunga30m_utm11)))
  expect_null(plotdem(srtm_bigtujunga30m_utm11))
})

test_that("plotdem n is used for the number of colors", {
  r <- mat2rast(matrix(seq_len(25), 5, 5))
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plotdem(r, n = 5))
})

test_that("plotdem creates an interactive plot", {
  skip_if_not_installed("plotly")
  data(srtm_bigtujunga30m_utm11)
  fig <- plotdem(srtm_bigtujunga30m_utm11, interactive = TRUE, agg = 20,
                 exa = 2)
  expect_s3_class(fig, "plotly")
  built <- plotly::plotly_build(fig)
  surf <- built$x$data[[1]]
  expect_equal(surf$type, "surface")
  # The surface is aggregated and exaggerated
  expect_equal(dim(surf$z), c(33, 60))
  raw <- terra::values(terra::aggregate(
    terra::unwrap(srtm_bigtujunga30m_utm11), 20), mat = FALSE)
  expect_equal(max(surf$z, na.rm = TRUE), 2 * max(raw, na.rm = TRUE),
               tolerance = 1e-6)
})
