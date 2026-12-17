# Straight chains on a grid with `nrows` rows of `n` cells (cell size 10). Node
# k of row r is cell (r - 1) * n + k, flow goes from k = 1 (head) to k = n
# (outlet). The distance from the outlet of node k is 10 * (n - k).
make_chains <- function(n, nrows = 1) {
  r <- terra::rast(nrows = nrows, ncols = n, xmin = 0, xmax = n * 10,
                   ymin = 0, ymax = nrows * 10, crs = "EPSG:25833")
  src <- unlist(lapply(seq_len(nrows) - 1L, function(i) i * n + seq_len(n - 1) - 1L))
  s <- list(IXgrid = seq_len(n * nrows), source = as.integer(src),
            target = as.integer(src + 1L), raster = r, cellsize = 10)
  class(s) <- "STREAMobj"
  s
}

# Elevations from the outlet upstream: d = 0, 10, ..., 60.
#  chain 1: 0 10 20 70 80 90 100  -> lower convex hull through (0,0), (20,20),
#           (60,100); offsets 30, 20, 10 at d = 30, 40, 50.
#  chain 2: 0 20 40 80 100 120 140 -> hull through (0,0), (20,40), (60,140);
#           offsets 15, 10, 5 at d = 30, 40, 50.
z_chain1 <- c(100, 90, 80, 70, 20, 10, 0)
z_chain2 <- c(140, 120, 100, 80, 40, 20, 0)

test_that("a single chain: knickpoint and envelope worked out by hand", {
  s <- make_chains(7)
  res <- knickpointfinder(s, z_chain1, tol = 25)
  expect_equal(nrow(res$kp), 1)
  expect_equal(res$kp$node, 4L)
  expect_equal(res$kp$dz, 30, tolerance = 1e-4)
  expect_equal(res$kp$z, 70)
  expect_equal(res$kp$distance, 30)
  expect_equal(res$kp$IXgrid, 4L)
  expect_equal(res$kp$order, 1L)
  expect_equal(res$kp$x, 35)
  expect_equal(res$kp$y, 5)
  expect_equal(res$nal, seq_len(7) == 4)
  # below the knickpoint the envelope is the profile, above it too
  expect_equal(res$zk, z_chain1, tolerance = 1e-4)

  # same knickpoint for a smaller tolerance, the other offsets vanish
  res <- knickpointfinder(s, z_chain1, tol = 15)
  expect_equal(res$kp$node, 4L)
  expect_equal(res$zk, z_chain1, tolerance = 1e-4)

  # tolerance above the largest offset: no knickpoints, zk is the hull
  res <- knickpointfinder(s, z_chain1, tol = 35)
  expect_equal(nrow(res$kp), 0)
  expect_false(any(res$nal))
  expect_equal(res$zk, c(100, 80, 60, 40, 20, 10, 0), tolerance = 1e-4)
  expect_equal(res$zk, lowerenv(s, z_chain1), tolerance = 1e-6)
  # an infinite tolerance returns the lower envelope as well
  expect_equal(knickpointfinder(s, z_chain1, tol = Inf)$zk, res$zk)
})

test_that("the order of the knickpoints of two basins depends on split", {
  s <- make_chains(7, nrows = 2)
  z <- c(z_chain1, z_chain2)
  res <- knickpointfinder(s, z, tol = 10)
  expect_equal(sort(res$kp$node), c(4L, 11L))
  expect_equal(res$kp$order, c(1L, 1L))
  expect_equal(res$kp$dz[order(res$kp$node)], c(30, 15), tolerance = 1e-4)
  expect_equal(res$zk, z, tolerance = 1e-4)

  res2 <- knickpointfinder(s, z, tol = 10, split = FALSE)
  # the global maximum (chain 1) goes first, the other basin follows
  expect_equal(res2$kp$node, c(4L, 11L))
  expect_equal(res2$kp$order, c(1L, 2L))
  expect_equal(res2$zk, res$zk)
  expect_equal(res2$nal, res$nal)
})

test_that("only the largest offset of each part per iteration becomes a knickpoint", {
  s <- make_chains(7)
  # offsets 30, 20, 10 exceed tol = 5, but only the largest one is found first;
  # pinning it removes the others
  res <- knickpointfinder(s, z_chain1, tol = 5)
  expect_equal(nrow(res$kp), 1)
  expect_equal(res$kp$node, 4L)
})

test_that("elevations are made to decrease downstream first", {
  s <- make_chains(7)
  z <- z_chain1
  z[6] <- 40  # a pit-like bump above the outlet, imposemin lowers it to 0
  ref <- knickpointfinder(s, imposemin(s, z), tol = 25)
  res <- knickpointfinder(s, z, tol = 25)
  expect_equal(res$kp, ref$kp)
  expect_equal(res$zk, ref$zk)
  expect_true(all(res$kp$z == imposemin(s, z)[res$kp$node]))
})

test_that(".cut_components labels the parts of the Y network", {
  s <- make_y_network()  # A, B -> C -> D -> E
  expect_equal(topotoolboxr:::.cut_components(s, rep(FALSE, 5)), rep(5L, 5))
  # cutting the confluence C leaves {A}, {B}, {C} and {D, E}
  expect_equal(topotoolboxr:::.cut_components(s, seq_len(5) == 3),
               c(1L, 2L, 3L, 5L, 5L))
  # cutting D separates the outlet
  expect_equal(topotoolboxr:::.cut_components(s, seq_len(5) == 4),
               c(3L, 3L, 3L, 4L, 5L))
})

# --- oracle: the MATLAB loop of knickpointfinder, written plainly ------------
# Connected parts by label propagation over the undirected edges (does not use
# the edge order), and the maximum of every part by a plain search.
oracle_kpf <- function(s, z, tol, split = TRUE) {
  nn <- length(s$IXgrid)
  src <- s$source + 1L
  tgt <- s$target + 1L
  z <- imposemin(s, z)
  kn <- rep(FALSE, nn)
  nodes <- integer(0); orders <- integer(0); dzs <- numeric(0)
  counter <- 0
  repeat {
    counter <- counter + 1
    zs <- lowerenv(s, z, kn)
    ok <- !(kn[src] | kn[tgt])
    lab <- seq_len(nn)
    a <- src[ok]; b <- tgt[ok]
    repeat {
      new <- lab
      m <- pmin(lab[a], lab[b])
      new[a] <- pmin(new[a], m)              # every source has one edge only
      o <- order(m, decreasing = TRUE)       # the smallest label is assigned last
      new[b[o]] <- pmin(new[b[o]], m[o])
      if (identical(new, lab)) break
      lab <- new
    }
    dz <- z - zs
    if (counter == 1 && !split) {
      ix <- which.max(dz)
      pick <- ix[dz[ix] >= tol]
    } else {
      pick <- integer(0)
      for (members in split(seq_len(nn), lab)) {
        members <- members[!kn[members]]
        if (!length(members)) next
        ix <- members[which.max(dz[members])]
        if (dz[ix] >= tol) pick <- c(pick, ix)
      }
    }
    if (!length(pick)) break
    kn[pick] <- TRUE
    nodes <- c(nodes, pick); dzs <- c(dzs, dz[pick])
    orders <- c(orders, rep(counter, length(pick)))
  }
  srt <- order(orders, nodes)
  list(zk = zs, node = nodes[srt], order = orders[srt], dz = dzs[srt], nal = kn)
}

big_tujunga_network <- function() {
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem)
  list(dem = dem, s = klargestconncomps(STREAMobj(fd, threshold = 1000)))
}

test_that("results agree with an independent port of the MATLAB loop", {
  b <- big_tujunga_network()
  z <- imposemin(b$s, b$dem)
  for (tol in c(50, 20)) {
    ref <- oracle_kpf(b$s, z, tol)
    res <- knickpointfinder(b$s, b$dem, tol = tol)
    expect_gt(nrow(res$kp), 5)
    expect_equal(res$kp$node, ref$node)
    expect_equal(res$kp$order, ref$order)
    expect_equal(res$kp$dz, ref$dz, tolerance = 1e-6)
    expect_equal(res$zk, ref$zk)
    expect_equal(res$nal, ref$nal)
  }
  ref <- oracle_kpf(b$s, z, 20, split = FALSE)
  res <- knickpointfinder(b$s, b$dem, tol = 20, split = FALSE)
  expect_equal(res$kp$node, ref$node)
  expect_equal(res$kp$order, ref$order)
})

test_that("the result fulfils the defining properties", {
  b <- big_tujunga_network()
  s <- b$s
  z <- imposemin(s, b$dem)
  res <- knickpointfinder(s, b$dem, tol = 20, verbose = FALSE)
  kp <- res$kp
  nn <- length(s$IXgrid)

  expect_equal(nrow(kp), sum(res$nal))
  expect_false(anyDuplicated(kp$node) > 0)
  expect_equal(kp$IXgrid, s$IXgrid[kp$node])
  expect_equal(kp$z, z[kp$node])
  expect_equal(kp$distance, stream_distance(s)[kp$node])
  expect_true(all(kp$dz >= 20 - 1e-4))
  expect_true(all(kp$order >= 1))

  # the envelope lies below the profile and touches it at the knickpoints
  expect_true(all(res$zk <= z + 1e-3))
  expect_equal(res$zk[kp$node], z[kp$node], tolerance = 1e-4)
  # no offset reaches the tolerance in any part left between knickpoints
  dz <- z - res$zk
  dz[res$nal] <- 0
  expect_true(max(dz) < 20)
  # the envelope is convex along the flow paths except where it is relaxed
  dist <- stream_distance(s)
  src <- s$source + 1L
  tgt <- s$target + 1L
  g <- numeric(nn)
  g[src] <- (res$zk[src] - res$zk[tgt]) / (dist[src] - dist[tgt])
  has_out <- seq_len(nn) %in% src
  conv <- g[src] - g[tgt] >= -1e-4 | !has_out[tgt] | res$nal[tgt]
  expect_true(all(conv))

  # a vector tolerance equal everywhere gives the scalar result
  resv <- knickpointfinder(s, b$dem, tol = rep(20, nn))
  expect_equal(resv$kp, kp)
  # more knickpoints for a smaller tolerance, none for an enormous one
  expect_gt(nrow(knickpointfinder(s, b$dem, tol = 10)$kp), nrow(kp))
  expect_equal(nrow(knickpointfinder(s, b$dem, tol = 1e6)$kp), 0)
})

test_that("outformat, plot and verbose work", {
  s <- make_chains(7, nrows = 2)
  z <- c(z_chain1, z_chain2)
  v <- knickpointfinder(s, z, tol = 10, outformat = "SpatVector")$kp
  expect_s4_class(v, "SpatVector")
  expect_equal(nrow(v), 2)
  expect_equal(terra::crs(v), terra::crs(s$raster))
  expect_equal(sort(terra::crds(v)[, 1]), c(35, 35))
  expect_equal(sort(terra::crds(v)[, 2]), c(5, 15))
  expect_message(knickpointfinder(s, z, tol = 10, verbose = TRUE), "Iteration")
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(knickpointfinder(s, z, tol = 10, plot = TRUE))
  expect_no_error(knickpointfinder(s, z, tol = 1e6, plot = TRUE))
})

test_that("arguments are validated", {
  s <- make_chains(7)
  expect_error(knickpointfinder(1:7, z_chain1), "STREAMobj")
  expect_error(knickpointfinder(s, c(NA, z_chain1[-1])), "missing")
  expect_error(knickpointfinder(s, z_chain1, tol = 0), "positive")
  expect_error(knickpointfinder(s, z_chain1, tol = -1), "positive")
  expect_error(knickpointfinder(s, z_chain1, tol = c(1, 2)), "positive")
  expect_error(knickpointfinder(s, z_chain1, tol = NA_real_), "positive")
  expect_error(knickpointfinder(s, z_chain1, outformat = "sf"))
})
