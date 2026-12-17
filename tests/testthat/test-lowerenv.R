# Independent reference 1: the algorithm of the pure MATLAB branch of
# STREAMobj/lowerenv, which does not use libtopotoolbox
matlab_lowerenv <- function(s, z, kn) {
  nrc <- length(s$IXgrid)
  ix <- s$source + 1L
  ixc <- s$target + 1L
  d <- stream_distance(s, "from_outlet")
  trib <- streampoi(s, "confluences")
  ixcix <- integer(nrc)
  ixcix[ix] <- seq_along(ix)
  onenvelope <- rep(TRUE, nrc)
  allpred <- function(start, startix) {
    I <- logical(nrc)
    I[start] <- TRUE
    for (r in startix:1) {
      I[ix[r]] <- I[ix[r]] | (I[ixc[r]] & !kn[ixc[r]])
    }
    which(I)
  }
  for (r in length(ixc):1) {
    from <- ix[r]
    to <- ixc[r]
    if (onenvelope[from] || trib[to]) {
      cand <- allpred(from, r)
      if (length(cand) == 0) next
      dd <- d[cand] - d[to]
      gg <- (z[cand] - z[to]) / dd
      o <- order(gg, -dd)
      first <- cand[o[1]]
      g <- gg[o[1]]
      t <- first
      ixcix[to] <- 0
      while (ixcix[t] != 0) {
        t2 <- ixc[ixcix[t]]
        z[t2] <- z[t] - g * (d[t] - d[t2])
        onenvelope[t2] <- FALSE
        ixcix[t] <- 0
        t <- t2
      }
    }
  }
  z
}

# Independent reference 2: the lower convex hull of a single profile
lower_hull <- function(d, z) {
  o <- order(d)
  d <- d[o]
  z <- z[o]
  hull <- integer(0)
  for (i in seq_along(d)) {
    while (length(hull) >= 2) {
      a <- hull[length(hull) - 1]
      b <- hull[length(hull)]
      # remove b if it lies on or above the line from a to i
      if ((z[b] - z[a]) * (d[i] - d[a]) >= (z[i] - z[a]) * (d[b] - d[a])) {
        hull <- hull[-length(hull)]
      } else {
        break
      }
    }
    hull <- c(hull, i)
  }
  ze <- approx(d[hull], z[hull], xout = d)$y
  out <- numeric(length(d))
  out[o] <- ze
  out
}

test_network <- function(trunk_only = FALSE) {
  data(srtm_bigtujunga30m_utm11, package = "topotoolboxr")
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem)
  s <- klargestconncomps(STREAMobj(fd, threshold = 1000), 1)
  if (trunk_only) s <- trunk(s)
  list(s = s, z = imposemin(s, dem))
}

test_that("the envelope of a single profile is its lower convex hull", {
  tn <- test_network(trunk_only = TRUE)
  d <- stream_distance(tn$s, "from_outlet")
  ze <- lowerenv(tn$s, tn$z)
  expect_equal(ze, lower_hull(d, tn$z), tolerance = 1e-5)
  # The profile is a single line without confluences
  expect_equal(sum(streampoi(tn$s, "confluences")), 0)
  expect_true(all(ze <= tn$z + 1e-3))
  # The outlet and the channel head are on the envelope
  expect_equal(ze[which.min(d)], tn$z[which.min(d)], tolerance = 1e-5)
  expect_equal(ze[which.max(d)], tn$z[which.max(d)], tolerance = 1e-5)
})

test_that("the envelope of a network agrees with the MATLAB algorithm", {
  tn <- test_network()
  s <- tn$s
  n <- length(tn$z)
  expect_gt(sum(streampoi(s, "confluences")), 10)
  ze <- lowerenv(s, tn$z)
  expect_equal(ze, matlab_lowerenv(s, tn$z, rep(FALSE, n)), tolerance = 1e-5)

  # The envelope is nowhere above the profile and convex along every flow
  # path: the slope never decreases in upstream direction
  expect_true(all(ze <= tn$z + 1e-2))
  d <- stream_distance(s, "from_outlet")
  slope <- (ze[s$source + 1L] - ze[s$target + 1L]) /
    (d[s$source + 1L] - d[s$target + 1L])
  # For the edge that ends in a node, compare with the edges that start there
  for (v in which(tabulate(s$target + 1L, n) > 0 &
                    tabulate(s$source + 1L, n) > 0)[1:200]) {
    down <- slope[s$source + 1L == v]
    up <- slope[s$target + 1L == v]
    expect_true(all(outer(up, down, ">=") | abs(outer(up, down, "-")) < 1e-4))
  }
})

test_that("knickpoints allow the envelope to be non-convex", {
  tn <- test_network()
  s <- tn$s
  n <- length(tn$z)
  set.seed(2)
  idx <- sort(sample(n, 15))
  kn <- rep(FALSE, n)
  kn[idx] <- TRUE
  ze <- lowerenv(s, tn$z, kn)
  expect_equal(ze, matlab_lowerenv(s, tn$z, kn), tolerance = 1e-5)
  # Indices and a logical vector are equivalent
  expect_equal(lowerenv(s, tn$z, idx), ze)
  # Knickpoints change the result
  expect_gt(max(abs(ze - lowerenv(s, tn$z))), 1)
  # The envelope is still nowhere above the profile
  expect_true(all(ze <= tn$z + 1e-2))
})

test_that("a grid of elevations is the same as the node attribute list", {
  tn <- test_network(trunk_only = TRUE)
  g <- STREAMobj2SpatRaster(tn$s, tn$z)
  expect_equal(lowerenv(tn$s, g), lowerenv(tn$s, tn$z))
})

test_that("wrong input gives clear errors", {
  tn <- test_network(trunk_only = TRUE)
  n <- length(tn$z)
  expect_error(lowerenv(1, tn$z), "STREAMobj")
  expect_error(lowerenv(tn$s, c(NA, tn$z[-1])), "missing")
  expect_error(lowerenv(tn$s, tn$z, n + 1), "knickpoints")
  expect_error(lowerenv(tn$s, tn$z, "a"), "knickpoints")
})
