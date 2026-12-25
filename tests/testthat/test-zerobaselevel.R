test_that("elevations are relative to the outlet", {
  y <- make_y_network()
  z <- c(120, 130, 105, 102, 100)
  z0 <- zerobaselevel(y, z)
  expect_equal(as.vector(z0), c(20, 30, 5, 2, 0))
  expect_equal(attr(z0, "base"), rep(100, 5))
  expect_equal(as.vector(z0) + attr(z0, "base"), z)
})

test_that("each tree has its own base level", {
  s <- make_y_network()
  s$IXgrid <- c(2L, 4L, 6L, 9L, 12L, 15L, 18L, 21L)
  s$source <- c(0L, 1L, 2L, 4L, 3L, 5L)
  s$target <- c(3L, 3L, 4L, 6L, 5L, 7L)
  # trees: A, B, C, D, E (nodes 1, 2, 4, 6, 8) and F, G, H (nodes 3, 5, 7)
  z <- c(12, 14, 50, 11, 45, 10.5, 40, 10)
  z0 <- zerobaselevel(s, z)
  expect_equal(attr(z0, "base"), c(10, 10, 40, 10, 40, 10, 40, 10))
  expect_equal(as.vector(z0), z - c(10, 10, 40, 10, 40, 10, 40, 10))
})

test_that("grids, zero and negative elevations and missing values work", {
  y <- make_y_network()
  r <- terra::rast(y$raster)
  terra::values(r) <- seq_len(terra::ncell(r))
  z0 <- zerobaselevel(y, r)
  expect_equal(as.vector(z0), c(2, 4, 9, 15, 21) - 21)
  # base level of zero and below
  expect_equal(as.vector(zerobaselevel(y, c(3, 2, 1, 0.5, 0))), c(3, 2, 1, 0.5, 0))
  expect_equal(attr(zerobaselevel(y, c(3, 2, 1, -1, -2)), "base"), rep(-2, 5))
  # a missing outlet elevation makes all nodes of the tree missing
  zm <- zerobaselevel(y, c(3, 2, 1, 0.5, NA))
  expect_true(all(is.na(zm)))
  # a missing value elsewhere stays there
  zn <- zerobaselevel(y, c(NA, 2, 1, 0.5, 0))
  expect_equal(is.na(zn), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  # network without edges
  s0 <- y
  s0$source <- integer(0)
  s0$target <- integer(0)
  expect_equal(as.vector(zerobaselevel(s0, c(1, 2, 3, 4, 5))), rep(0, 5))
  expect_error(zerobaselevel(1, 1), "STREAMobj")
})

test_that("it agrees with a walk to the outlet on a real network", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  s <- STREAMobj(FLOWobj(dem), threshold = 500)
  z <- ezgetnal(s, dem)
  nn <- length(z)
  nxt <- integer(nn)
  nxt[s$source + 1L] <- s$target + 1L
  # pointer jumping: the outlet of each node
  p <- ifelse(nxt > 0, nxt, seq_len(nn))
  for (i in 1:20) p <- p[p]
  expect_true(all(nxt[p] == 0))
  z0 <- zerobaselevel(s, z)
  expect_equal(as.vector(z0), z - z[p])
  expect_equal(attr(z0, "base"), z[p])
  # outlets are zero, and nothing is negative if the profile is conditioned
  expect_equal(as.vector(z0)[nxt == 0], rep(0, sum(nxt == 0)))
  expect_equal(as.vector(z0), as.vector(zerobaselevel(s, dem)))
})
