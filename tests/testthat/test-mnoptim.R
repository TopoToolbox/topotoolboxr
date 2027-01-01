# Independent oracle: explicit leave-one-basin-out loop with lm.fit
mnoptim_oracle <- function(s, z, area, mn, crossval = TRUE) {
  z0 <- as.numeric(zerobaselevel(s, z))
  chi <- chitransform(s, area, mn = mn)
  cc <- conncomps(s)
  ok <- cc > 0
  ids <- sort(unique(cc[ok]))
  if (!crossval) {
    b <- sum(z0[ok] * chi[ok]) / sum(chi[ok]^2)
    return(sqrt(mean((z0[ok] - b * chi[ok])^2)))
  }
  err <- numeric(0)
  for (k in ids) {
    tr <- ok & cc != k
    va <- cc == k
    fit <- lm.fit(matrix(chi[tr], ncol = 1), z0[tr])
    err <- c(err, z0[va] - fit$coefficients[1] * chi[va])
  }
  sqrt(mean(err^2))
}

make_basins <- function() {
  data("srtm_bigtujunga30m_utm11", package = "topotoolboxr", envir = environment())
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem)
  a <- flowacc(fd)
  s <- STREAMobj(fd, threshold = 3000)
  list(dem = dem, a = a, s = s)
}

test_that("the loss curve equals an explicit leave-one-basin-out loop", {
  skip_on_cran()
  b <- make_basins()
  expect_gt(length(unique(conncomps(b$s))), 2)
  res <- mnoptim(b$s, b$dem, b$a)
  area <- ezgetnal(b$s, b$a)
  idx <- unique(round(seq(1, nrow(res$curve), length.out = 6)))
  for (i in idx) {
    expect_equal(res$curve$loss[i],
                 mnoptim_oracle(b$s, b$dem, area, res$curve$mn[i]),
                 tolerance = 1e-8)
  }
  # without cross-validation
  res2 <- mnoptim(b$s, b$dem, b$a, crossval = FALSE)
  for (i in idx[c(1, 3, 5)]) {
    expect_equal(res2$curve$loss[i],
                 mnoptim_oracle(b$s, b$dem, area, res2$curve$mn[i], FALSE),
                 tolerance = 1e-8)
  }
})

test_that("nodes without an outlet are ignored", {
  skip_on_cran()
  data("srtm_bigtujunga30m_utm11", package = "topotoolboxr", envir = environment())
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem)
  a <- flowacc(fd)
  s <- STREAMobj(fd, threshold = 1000)
  expect_gt(sum(conncomps(s) == 0), 0)
  res <- mnoptim(s, dem, a, ngrid = 5)
  area <- ezgetnal(s, a)
  for (i in c(1, 3, 5)) {
    expect_equal(res$curve$loss[i],
                 mnoptim_oracle(s, dem, area, res$curve$mn[i]),
                 tolerance = 1e-8)
  }
})

test_that("the optimum is the minimum of the curve and the curve is sorted", {
  skip_on_cran()
  b <- make_basins()
  res <- mnoptim(b$s, b$dem, b$a, mnrange = c(0.2, 0.9), ngrid = 8)
  expect_equal(res$mn, res$curve$mn[which.min(res$curve$loss)])
  expect_equal(res$loss, min(res$curve$loss))
  expect_false(is.unsorted(res$curve$mn))
  expect_true(all(res$curve$mn >= 0.2 & res$curve$mn <= 0.9))
  expect_true(all(seq(0.2, 0.9, length.out = 8) %in% res$curve$mn))
  expect_gt(nrow(res$curve), 8)
  expect_equal(res$nbasins, length(setdiff(unique(conncomps(b$s)), 0)))
  expect_true(res$crossval)
  # the refinement improves on the grid
  expect_lte(res$loss, min(res$curve$loss[seq_len(8)]))
})

test_that("a known ratio is recovered, independent of a0, units and slope", {
  skip_on_cran()
  b <- make_basins()
  a <- ezgetnal(b$s, b$a)
  for (mn0 in c(0.3, 0.5, 0.75)) {
    z <- 3 * chitransform(b$s, a, mn = mn0)
    res <- mnoptim(b$s, z, a)
    expect_equal(res$mn, mn0, tolerance = 0.01)
    expect_lt(res$loss, 0.5)
  }
  z <- 3 * chitransform(b$s, a, mn = 0.5)
  r1 <- mnoptim(b$s, z, a, a0 = 1e6)
  r2 <- mnoptim(b$s, z, a, a0 = 1e4)
  expect_equal(r1$mn, r2$mn, tolerance = 1e-3)
  # scaling the elevations scales the loss, not the ratio
  r3 <- mnoptim(b$s, 10 * z, a)
  expect_equal(r3$mn, r1$mn, tolerance = 1e-3)
  expect_equal(r3$loss, 10 * r1$loss, tolerance = 1e-3)
  # a constant added to the elevations (different base level) changes nothing
  r4 <- mnoptim(b$s, z + 500, a)
  expect_equal(r4$mn, r1$mn, tolerance = 1e-3)
})

test_that("a single basin needs crossval = FALSE", {
  s <- make_y_network()
  a <- c(1, 1, 3, 4, 5)
  z <- 2 * chitransform(s, a, mn = 0.4)
  expect_error(mnoptim(s, z, a), "only one basin")
  res <- mnoptim(s, z, a, crossval = FALSE)
  expect_equal(res$mn, 0.4, tolerance = 0.01)
  expect_false(res$crossval)
  expect_equal(res$nbasins, 1)
  expect_equal(res$curve$loss[which.min(abs(res$curve$mn - 0.4))] < 0.01, TRUE)
})

test_that("mnoptim validates its input", {
  s <- make_y_network()
  a <- c(1, 1, 3, 4, 5)
  z <- c(20, 20, 10, 5, 0)
  expect_error(mnoptim(1, z, a), "STREAMobj")
  expect_error(mnoptim(s, z, a, mnrange = c(1, 0.1)), "mnrange")
  expect_error(mnoptim(s, z, a, mnrange = c(-1, 1)), "mnrange")
  expect_error(mnoptim(s, z, a, mnrange = 0.5), "mnrange")
  expect_error(mnoptim(s, z, a, crossval = NA), "crossval")
  expect_error(mnoptim(s, z, a, crossval = FALSE, ngrid = 2), "ngrid")
  expect_error(mnoptim(s, c(NA, 20, 10, 5, 0), a, crossval = FALSE),
               "missing values")
  expect_error(mnoptim(s, rep(3, 5), a, crossval = FALSE), "no relief")
})
