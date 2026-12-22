# A path of n nodes in one row, flowing to the east, with the outlet in the
# last node. Cell size 10, so the distance from the outlet is 10 * (n - i).
make_path <- function(n) {
  r <- terra::rast(nrows = 1, ncols = n, xmin = 0, xmax = 10 * n, ymin = 0,
                   ymax = 10, crs = "EPSG:25833")
  s <- list(IXgrid = seq_len(n), source = 0:(n - 2), target = 1:(n - 1),
            raster = r, cellsize = 10)
  class(s) <- "STREAMobj"
  s
}

# The regularization of the least squares problem, written with dense
# matrices and loops. d is the distance from the outlet, in node order.
dense_smooth <- function(z, d, K, cs, w = NULL) {
  n <- length(z)
  # interior nodes of the path: node i has the neighbors i - 1 (upstream)
  # and i + 1 (downstream)
  rows <- 2:(n - 1)
  A <- matrix(0, length(rows), n)
  for (k in seq_along(rows)) {
    i <- rows[k]
    d1 <- d[i + 1]; d2 <- d[i]; d3 <- d[i - 1]
    A[k, i + 1] <- 2 / ((d2 - d1) * (d3 - d1))
    A[k, i] <- -2 / ((d3 - d2) * (d2 - d1))
    A[k, i - 1] <- 2 / ((d3 - d2) * (d3 - d1))
  }
  Fm <- K * sqrt(n / nrow(A)) * cs^2
  C <- rbind(diag(n), Fm * A)
  b <- c(z, rep(0, nrow(A)))
  if (!is.null(w)) {
    wd <- c(w / sum(w) * n, rep(1, nrow(A)))
    C <- wd * C
    b <- wd * b
  }
  qr.solve(C, b)
}

test_that("a straight profile is not changed", {
  n <- 15
  s <- make_path(n)
  d <- stream_distance(s)
  z <- 50 + 0.3 * d
  for (K in c(0.1, 10, 1e4)) {
    expect_equal(smooth(s, z, K = K), z, tolerance = 1e-6, info = K)
  }
  # also in a curved network: a plane in the distance
  y <- make_y_network()
  zy <- 20 - 0.5 * stream_distance(y)
  expect_equal(smooth(y, zy), zy, tolerance = 1e-6)
})

test_that("regularization agrees with a dense solution", {
  set.seed(3)
  n <- 25
  s <- make_path(n)
  d <- stream_distance(s)
  z <- 100 + 0.2 * d + rnorm(n, 0, 2)
  for (K in c(0.5, 10, 300)) {
    expect_equal(smooth(s, z, K = K), dense_smooth(z, d, K, 10),
                 tolerance = 1e-6, info = K)
  }
  # with weights
  w <- runif(n, 0.2, 2)
  expect_equal(smooth(s, z, K = 10, weights = w),
               dense_smooth(z, d, 10, 10, w), tolerance = 1e-6)
})

test_that("the limits of the stiffness are the data and the best line", {
  set.seed(4)
  n <- 30
  s <- make_path(n)
  d <- stream_distance(s)
  z <- 100 + 0.2 * d + rnorm(n, 0, 2)
  expect_equal(smooth(s, z, K = 1e-9), z, tolerance = 1e-4)
  # very stiff: least squares line
  fit <- unname(fitted(lm(z ~ d)))
  expect_equal(smooth(s, z, K = 1e3), fit, tolerance = 1e-3)
  # the weights multiply the residuals
  w <- runif(n, 0.2, 2)
  fitw <- unname(fitted(lm(z ~ d, weights = w^2)))
  expect_equal(smooth(s, z, K = 1e3, weights = w), fitw, tolerance = 1e-3)
  # smoothing is monotonic in K: the variation of the second differences shrinks
  rough <- function(x) sum(diff(x, differences = 2)^2)
  expect_gt(rough(z), rough(smooth(s, z, K = 1)))
  expect_gt(rough(smooth(s, z, K = 1)), rough(smooth(s, z, K = 100)))
})

test_that("missing values are interpolated and a grid can be smoothed", {
  n <- 20
  s <- make_path(n)
  d <- stream_distance(s)
  z <- 5 + 0.4 * d
  z[c(5, 6, 12, 20)] <- NA
  zs <- smooth(s, z)
  expect_equal(zs, 5 + 0.4 * d, tolerance = 1e-6)
  # all missing
  expect_error(smooth(s, rep(NA_real_, n)), "no values")
  # a grid
  r <- terra::rast(s$raster)
  terra::values(r) <- 5 + 0.4 * d
  expect_equal(smooth(s, r), 5 + 0.4 * d, tolerance = 1e-6)
})

test_that("breaks allow a kink", {
  n <- 21
  s <- make_path(n)
  d <- stream_distance(s)
  # a profile with a kink at node 11
  z <- ifelse(d > d[11], 3 * (d - d[11]) , 0.5 * (d - d[11])) + 100
  expect_gt(max(abs(smooth(s, z, K = 1e6) - z)), 1)
  expect_equal(smooth(s, z, K = 1e6, breaks = s$IXgrid[11]), z, tolerance = 1e-4)
})

test_that("stiffness is relaxed at the confluences of short tributaries", {
  # The main stream is the row 2 of a grid with 4 x 8 cells, and flows to the
  # east. A tributary of one node (cell 4, in the first row) joins it
  # diagonally in the cell 13.
  r <- terra::rast(nrows = 4, ncols = 8, xmin = 0, xmax = 80, ymin = 0,
                   ymax = 40, crs = "EPSG:25833")
  main <- 9:15
  ig <- sort(c(main, 4L))
  idx <- function(cells) match(cells, ig) - 1L
  s <- list(IXgrid = ig,
            source = c(idx(main[-7]), idx(4L)),
            target = c(idx(main[-1]), idx(13L)),
            raster = r, cellsize = 10)
  # the edge of the tributary must come before the edges downstream of its
  # target
  o <- order(c(1:6, 3))
  s$source <- s$source[o]
  s$target <- s$target[o]
  class(s) <- "STREAMobj"
  d <- stream_distance(s)
  z <- 100 + 0.3 * d
  trib <- match(4L, ig)
  z[trib] <- z[trib] + 40
  zs <- smooth(s, z, K = 100)
  # the tributary is not stiff, the line of the main stream is not changed
  expect_equal(zs[trib], z[trib], tolerance = 1e-6)
  expect_equal(zs[-trib], z[-trib], tolerance = 1e-6)
  # with the stiffness at the confluence, the outlier is pulled to the line
  zs2 <- smooth(s, z, K = 100, nstribs = FALSE)
  expect_lt(zs2[trib], z[trib] - 5)
})

test_that("a custom distance is used", {
  set.seed(5)
  n <- 12
  s <- make_path(n)
  d <- cumsum(c(0, runif(n - 1, 5, 20)))
  d <- rev(d) # outlet at the last node with the distance 0
  z <- 30 + 0.2 * d
  expect_equal(smooth(s, z, distance = d), z, tolerance = 1e-6)
  zn <- z + rnorm(n)
  expect_equal(smooth(s, zn, distance = d, K = 3),
               dense_smooth(zn, d, 3, 10), tolerance = 1e-6)
  expect_error(smooth(s, z, distance = rev(d)), "distances")
})

test_that("movmean is a three-point average", {
  # path with 6 nodes: forward gradient g[i] = (z[i] - z[i + 1]) / 10
  s <- make_path(6)
  z <- c(10, 8, 9, 3, 4, 0)
  g <- c((z[1:5] - z[2:6]) / 10, 0)
  want <- numeric(6)
  for (i in 1:6) {
    gup <- if (i > 1) g[i - 1] else 0 # one upstream neighbor
    want[i] <- (3 * z[i] - g[i] * 10 + gup * 10) / 3
  }
  expect_equal(smooth(s, z, method = "movmean"), want, tolerance = 1e-6)
  # at a confluence the gradients of the upstream neighbors are averaged
  y <- make_y_network()
  zy <- c(5, 7, 4, 3, 1)
  gy <- stream_gradient(y, zy)
  wantc <- (3 * zy[3] - gy[3] * 10 + mean(gy[1:2]) * 10) / 3
  expect_equal(smooth(y, zy, method = "movmean")[3], wantc, tolerance = 1e-6)
  # a straight line is not changed, except at the channelhead and the outlet
  # where one of the neighbors is missing
  zl <- 4 + 0.5 * stream_distance(s)
  expect_equal(smooth(s, zl, method = "movmean")[2:5], zl[2:5],
               tolerance = 1e-6)
})

test_that("a Tujunga stream is smoothed", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  s <- trunk(klargestconncomps(STREAMobj(FLOWobj(dem), threshold = 1000)))
  z <- terra::values(dem, mat = FALSE)[s$IXgrid]
  zs <- smooth(s, z, K = 100)
  expect_length(zs, length(z))
  expect_false(anyNA(zs))
  rough <- function(x) sum(diff(x, differences = 2)^2)
  expect_lt(rough(zs), rough(z))
  # smoothing keeps the elevations of the stream close to the data
  expect_lt(mean(abs(zs - z)), 15)
  # a whole network
  s2 <- STREAMobj(FLOWobj(dem), threshold = 1000)
  z2 <- terra::values(dem, mat = FALSE)[s2$IXgrid]
  zs2 <- smooth(s2, z2, K = 10)
  expect_false(anyNA(zs2))
  expect_equal(length(zs2), length(z2))
})

test_that("smooth passes other objects on to stats::smooth", {
  x <- c(1, 5, 2, 8, 3, 9, 4)
  expect_equal(smooth(x), stats::smooth(x))
  expect_s3_class(smooth(x), "tukeysmooth")
})

test_that("arguments are checked", {
  s <- make_path(6)
  z <- c(1, 2, 3, 4, 5, 6)
  expect_error(smooth(s), "'z' is missing")
  expect_error(smooth(s, z, 5), "must be named")
  expect_error(smooth(s, z, K = -1), "positive")
  expect_error(smooth(s, z, nstribs = NA), "TRUE or FALSE")
  expect_error(smooth(s, z, weights = c(-1, rep(1, 5))), "weights")
  expect_error(smooth(s, z, method = "spline"), "should be one of")
  expect_error(smooth(s, 1:3), "one value per node")
  # tiny networks are returned as they are
  expect_equal(smooth(make_path(2), c(1, 2)), c(1, 2))
})

test_that("the log transform keeps values positive and preserves exponentials", {
  n <- 20
  s <- make_path(n)
  d <- stream_distance(s)
  # a profile that is linear in the logarithm is not changed
  z <- exp(1 + 0.01 * d)
  for (K in c(0.1, 10, 100)) {
    expect_equal(smooth(s, z, K = K, transform = "log"), z, tolerance = 1e-6)
  }
  # it is the logarithm that is smoothed
  set.seed(8)
  zn <- exp(rnorm(n, 0, 1))
  expect_equal(smooth(s, zn, transform = "log"),
               exp(smooth(s, log(zn))), tolerance = 1e-9)
  # an offset is added and removed again
  zo <- zn - 1.5 # some values are negative, all are greater than -2
  expect_equal(smooth(s, zo, transform = "log", offset = 2),
               exp(smooth(s, log(zo + 2))) - 2, tolerance = 1e-9)
  # a spike next to values close to zero undershoots without the transform
  zs <- rep(0.05, n)
  zs[10] <- 5
  expect_lt(min(smooth(s, zs, K = 5)), 0)
  expect_gt(min(smooth(s, zs, K = 5, transform = "log")), 0)
  # also with movmean
  expect_gt(min(smooth(s, zs, method = "movmean", transform = "log")), 0)
})

test_that("values that cannot be logged are treated as missing", {
  n <- 12
  s <- make_path(n)
  d <- stream_distance(s)
  z <- exp(1 + 0.01 * d)
  z[5] <- 0
  expect_warning(zs <- smooth(s, z, transform = "log"), "treated as missing")
  expect_equal(zs, exp(1 + 0.01 * d), tolerance = 1e-6)
  z[6] <- -3
  expect_warning(smooth(s, z, transform = "log"), "2 values")
  expect_error(smooth(s, exp(d / 100), transform = "log", offset = "a"),
               "single number")
  expect_error(smooth(s, exp(d / 100), transform = "sqrt"), "should be one of")
})
