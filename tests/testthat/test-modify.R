# Y network: A (cell 2, row 1, col 2) and B (cell 4, row 1, col 4) flow
# south into C (cell 9), then D (15) and E (21, the outlet). Flowing south,
# A is on the right (west) and B is on the left (east).
nodes_of <- function(s, lg) which(lg)

two_trees <- function() {
  s <- make_y_network()
  s$IXgrid <- c(2L, 4L, 6L, 9L, 12L, 15L, 18L, 21L)
  s$source <- c(0L, 1L, 2L, 4L, 3L, 5L)
  s$target <- c(3L, 3L, 4L, 6L, 5L, 7L)
  s
}

test_that("nal_streamorder compares the Strahler order", {
  y <- make_y_network()
  expect_equal(nal_streamorder(y, 2), c(FALSE, FALSE, TRUE, TRUE, TRUE))
  expect_equal(nal_streamorder(y, 2, ">="), c(FALSE, FALSE, TRUE, TRUE, TRUE))
  expect_equal(nal_streamorder(y, 1, "=="), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(nal_streamorder(y, 2, ">"), rep(FALSE, 5))
  expect_equal(nal_streamorder(y, 2, "<"), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(nal_streamorder(y, 2, "<="), rep(TRUE, 5))
  expect_equal(nal_streamorder(y, 1, "!="), c(FALSE, FALSE, TRUE, TRUE, TRUE))
  expect_error(nal_streamorder(y, "a"), "single number")
  expect_error(nal_streamorder(y, 1, "~"), "should be one of")
  expect_error(nal_streamorder(1, 1), "STREAMobj")
})

test_that("nal_distance selects by distance from the outlet or channelheads", {
  y <- make_y_network()
  # distances from the outlet: A, B 10 * sqrt(2) + 20, C 20, D 10, E 0
  expect_equal(nal_distance(y, 10), c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(nal_distance(y, 10, 20), c(FALSE, FALSE, TRUE, TRUE, FALSE))
  expect_equal(nal_distance(y, upper = 10), c(FALSE, FALSE, FALSE, TRUE, TRUE))
  # distances from the channelheads: A, B 0, C 10 * sqrt(2), D and E 10 and
  # 20 more
  expect_equal(nal_distance(y, 10, kind = "max_from_ch"),
               c(FALSE, FALSE, TRUE, TRUE, TRUE))
  expect_equal(nal_distance(y, upper = 15, kind = "min_from_ch"),
               c(TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_error(nal_distance(y, 20, 10), "must not be greater")
  expect_error(nal_distance(y, "a"), "single numbers")
  expect_error(nal_distance(y, kind = "x"), "should be one of")
})

test_that("nal_upstream_of and nal_downstream_of take nodes or cells", {
  y <- make_y_network()
  expect_equal(nal_upstream_of(y, 15), c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(nal_upstream_of(y, c(F, F, F, T, F)),
               c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(nal_downstream_of(y, 2), c(TRUE, FALSE, TRUE, TRUE, TRUE))
  expect_equal(nal_downstream_of(y, c(1, 0, 0, 0, 0)),
               c(TRUE, FALSE, TRUE, TRUE, TRUE))
  # a grid
  r <- terra::rast(y$raster)
  terra::values(r) <- 0
  r[9] <- 1
  expect_equal(nal_upstream_of(y, r), c(TRUE, TRUE, TRUE, FALSE, FALSE))
  # they agree with the functions that return networks
  expect_equal(upstreamto(y, c(F, F, F, T, F))$IXgrid,
               y$IXgrid[nal_upstream_of(y, c(F, F, F, T, F))])
  expect_equal(downstreamto(y, c(T, F, F, F, F))$IXgrid,
               y$IXgrid[nal_downstream_of(y, c(T, F, F, F, F))])
})

test_that("tribdir tells from which side streams enter", {
  y <- make_y_network()
  expect_equal(tribdir(y), c(1, -1, 0, 0, 0))
  # mirror the network: east and west are swapped
  m <- y
  m$IXgrid <- c(5L, 3L, 8L, 14L, 20L) # A at col 5, B at col 3, C at col 2.
  m$IXgrid <- c(5L, 3L, 9L, 15L, 21L)
  expect_equal(tribdir(m), c(-1, 1, 0, 0, 0))
  # the direction is passed on upstream: A has a longer stream above it
  z <- y
  z$IXgrid <- c(2L, 4L, 9L, 15L, 21L, 1L)
  z$source <- c(5L, 0L, 1L, 2L, 3L)
  z$target <- c(0L, 2L, 2L, 3L, 4L)
  # cell 1 is not above cell 2 but the network is still a tree
  expect_equal(tribdir(z), c(1, -1, 0, 0, 0, 1))
  # a confluence at the outlet: the direction is relative to the line from A
  # to B. A is west of B, as before
  o <- y
  o$IXgrid <- y$IXgrid[1:3]
  o$source <- 0:1
  o$target <- c(2L, 2L)
  expect_equal(tribdir(o), c(1, -1, 0))
  # network without confluences
  p <- make_y_network()
  p$IXgrid <- p$IXgrid[3:5]
  p$source <- 0:1
  p$target <- 1:2
  expect_equal(tribdir(p), c(0, 0, 0))
  expect_error(tribdir(1), "STREAMobj")
})

test_that("nal_tributary_to selects tributaries and their receiving nodes", {
  y <- make_y_network()
  # the main stream is A - C - D - E, B is a tributary
  s2 <- subgraph(y, c(1, 0, 1, 1, 1))
  expect_equal(nal_tributary_to(y, s2), c(FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(nal_tributary_to(y, s2, include_receiving = FALSE),
               c(FALSE, TRUE, FALSE, FALSE, FALSE))
  # B is a left tributary
  expect_equal(nal_tributary_to(y, s2, "left"),
               c(FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(nal_tributary_to(y, s2, "right"), rep(FALSE, 5))
  # and the other way round
  s3 <- subgraph(y, c(0, 1, 1, 1, 1))
  expect_equal(nal_tributary_to(y, s3, "right"),
               c(TRUE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(nal_tributary_to(y, s3, "left"), rep(FALSE, 5))
  # a stream that is not on the network has no tributaries
  s4 <- subgraph(y, c(0, 0, 0, 1, 1))
  expect_equal(nal_tributary_to(y, s4, include_receiving = FALSE),
               c(TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_error(nal_tributary_to(y, 1), "STREAMobj")
  expect_error(nal_tributary_to(y, s2, include_receiving = NA), "TRUE or FALSE")
  expect_error(nal_tributary_to(y, s2, side = "up"), "should be one of")
  other <- s2
  other$raster <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 40,
                              ymin = 0, ymax = 40, crs = "EPSG:25833")
  expect_error(nal_tributary_to(y, other), "same grid")
})

test_that("nal_clip works with polygons, vectors and rasters", {
  y <- make_y_network()
  # rows 1 and 2 (y > 30): A, B and C
  poly <- cbind(c(0, 60, 60, 0), c(30, 30, 50, 50))
  want <- c(TRUE, TRUE, TRUE, FALSE, FALSE)
  expect_equal(nal_clip(y, poly), want)
  # the polygon may be closed already
  expect_equal(nal_clip(y, rbind(poly, poly[1, ])), want)
  # a SpatVector, also in another coordinate system
  v <- terra::vect(cbind(id = 1, part = 1, rbind(poly, poly[1, ])),
                   type = "polygons", crs = "EPSG:25833")
  expect_equal(nal_clip(y, v), want)
  expect_equal(nal_clip(y, terra::project(v, "EPSG:4326")), want)
  # a mask on the same grid, and on a finer one
  r <- terra::rast(y$raster)
  terra::values(r) <- 0
  r[c(2, 9)] <- 1
  expect_equal(nal_clip(y, r), c(TRUE, FALSE, TRUE, FALSE, FALSE))
  fine <- terra::rast(nrows = 50, ncols = 60, xmin = 0, xmax = 60, ymin = 0,
                      ymax = 50, crs = "EPSG:25833")
  terra::values(fine) <- as.numeric(terra::yFromCell(fine, 1:terra::ncell(fine)) < 30)
  expect_equal(nal_clip(y, fine), c(FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_error(nal_clip(y, 3), "matrix")
  expect_error(nal_clip(y, poly[1:2, ]), "three vertices")
  expect_error(nal_clip(y, terra::vect(cbind(10, 10), type = "points")),
               "polygons")
})

test_that("nal_in_stream and nal_conncomps", {
  y <- make_y_network()
  s2 <- subgraph(y, c(1, 0, 1, 0, 1))
  expect_equal(nal_in_stream(y, s2), c(TRUE, FALSE, TRUE, FALSE, TRUE))
  expect_equal(nal_in_stream(y, subgraph(y, rep(FALSE, 5))), rep(FALSE, 5))
  t2 <- two_trees()
  # trees: Y with the longest path 34.1 and 2 channelheads, a path with 20 and 1
  big <- c(T, T, F, T, F, T, F, T)
  expect_equal(nal_conncomps(t2), rep(TRUE, 8))
  expect_equal(nal_conncomps(t2, min_length = 25), big)
  expect_equal(nal_conncomps(t2, min_length = 10), rep(TRUE, 8))
  expect_equal(nal_conncomps(t2, min_length = 35), rep(FALSE, 8))
  expect_equal(nal_conncomps(t2, min_channelheads = 1), big)
  expect_equal(nal_conncomps(t2, min_channelheads = 0), rep(TRUE, 8))
  expect_equal(nal_conncomps(t2, min_length = 25, min_channelheads = 2),
               rep(FALSE, 8))
  expect_error(nal_conncomps(t2, min_length = "a"), "single numbers")
})

test_that("modify cuts the network and returns the node indices", {
  y <- make_y_network()
  m <- modify(y, nal_streamorder(y, 2, ">="))
  expect_s3_class(m, "STREAMobj")
  expect_equal(m$IXgrid, c(9L, 15L, 21L))
  expect_equal(attr(m, "nodes"), 3:5)
  expect_equal(m$source, c(0L, 1L))
  expect_equal(m$target, c(1L, 2L))
  # the same as subgraph
  s <- subgraph(y, nal_streamorder(y, 2, ">="))
  attr(m, "nodes") <- NULL
  expect_equal(m, s)
  # missing values count as false, numeric nal are kept where positive
  m2 <- modify(y, c(NA, 1, 0, 2, -1))
  expect_equal(m2$IXgrid, c(4L, 15L))
  expect_equal(attr(m2, "nodes"), c(2L, 4L))
  # criteria are combined with logical operators
  m3 <- modify(y, nal_distance(y, 10) & !nal_streamorder(y, 1))
  expect_equal(m3$IXgrid, c(9L, 15L))
  expect_error(modify(1, TRUE), "STREAMobj")
})

test_that("the selectors agree with independent computations on a real network", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  s <- STREAMobj(FLOWobj(dem), threshold = 500)
  nn <- length(s$IXgrid)
  nxt <- integer(nn)
  nxt[s$source + 1L] <- s$target + 1L

  # trunk of the biggest tree
  st <- trunk(klargestconncomps(s))
  intr <- s$IXgrid %in% st$IXgrid

  # Tributaries: walk downstream. A node that is not on the trunk is a
  # tributary if its path reaches the trunk
  reaches <- function(v) {
    while (v > 0 && !intr[v]) v <- nxt[v]
    v > 0
  }
  want <- vapply(seq_len(nn), reaches, logical(1)) & !intr
  expect_equal(nal_tributary_to(s, st, include_receiving = FALSE), want)

  # receiving nodes: trunk nodes with an inflow from outside the trunk
  rec <- logical(nn)
  e <- intr[s$target + 1L] & !intr[s$source + 1L]
  rec[s$target[e] + 1L] <- TRUE
  expect_equal(nal_tributary_to(s, st), want | rec)
  expect_true(sum(rec) > 5)

  # sides: disjoint and complete, and the first node of the tributary
  # lies on the side that the geometry gives
  l <- nal_tributary_to(s, st, "left", include_receiving = FALSE)
  r <- nal_tributary_to(s, st, "right", include_receiving = FALSE)
  expect_false(any(l & r))
  expect_equal(l | r, want)
  xy <- node_coordinates(s)
  e <- which(e & nxt[s$source + 1L] > 0)
  a <- s$source[e] + 1L
  j <- s$target[e] + 1L
  down <- nxt[j]
  ok <- down > 0 & intr[down]
  cr <- (xy[down, 1] - xy[j, 1]) * (xy[a, 2] - xy[j, 2]) -
    (xy[down, 2] - xy[j, 2]) * (xy[a, 1] - xy[j, 1])
  # cr < 0: the inflow is to the right of the flow direction
  sure <- ok & cr != 0
  expect_true(sum(sure) > 5)
  expect_equal(unname(r[a][sure]), unname(cr[sure] < 0))

  # tribdir: for confluences with two inflows, one is left, the other right
  d <- tribdir(s)
  indeg <- tabulate(s$target + 1L, nbins = nn)
  src <- s$source + 1L
  tgt <- s$target + 1L
  e2 <- which(indeg[tgt] == 2L & nxt[tgt] > 0)
  down <- nxt[tgt[e2]]
  cr <- (xy[down, 1] - xy[tgt[e2], 1]) * (xy[src[e2], 2] - xy[tgt[e2], 2]) -
    (xy[down, 2] - xy[tgt[e2], 2]) * (xy[src[e2], 1] - xy[tgt[e2], 1])
  # junctions where both inflows have the same geometry cannot be told
  # apart (as in MATLAB), they take the direction of the stream downstream
  tied <- as.logical(ave(cr, tgt[e2], FUN = function(x) rep(x[1] == x[2], 2)))
  sums <- tapply(d[src[e2]], tgt[e2], sum)
  tied_j <- tapply(tied, tgt[e2], any)
  expect_true(all(sums[!tied_j] == 0))
  expect_true(all(d[src[e2]][!tied] != 0))
  expect_true(sum(!tied_j) > 300)
  # and it agrees with the geometry if the two inflows are on different sides
  other_sign <- ave(sign(cr), tgt[e2], FUN = function(x) rev(x))
  clear <- sign(cr) != 0 & sign(cr) == -other_sign
  expect_true(sum(clear) > 100)
  expect_equal(unname(d[src[e2]][clear]), unname(-sign(cr)[clear]))
  # directions are passed upstream
  e3 <- which(indeg[tgt] == 1L & d[tgt] != 0)
  expect_equal(d[src[e3]], d[tgt[e3]])

  # distance and stream order
  dmax <- stream_distance(s, "max_from_ch")
  s_short <- modify(s, nal_distance(s, 1000, kind = "max_from_ch"))
  expect_true(all(dmax[attr(s_short, "nodes")] >= 1000))
  expect_equal(length(attr(s_short, "nodes")), sum(dmax >= 1000))
  so <- streamorder(s)
  s3 <- modify(s, nal_streamorder(s, 3, ">="))
  expect_equal(streamorder(s)[attr(s3, "nodes")], so[so >= 3])

  # node attributes can be carried over
  z <- ezgetnal(s, dem)
  expect_equal(z[attr(s3, "nodes")], ezgetnal(s3, dem))

  # clip with a polygon equals a manual test of the coordinates
  e <- as.vector(terra::ext(dem))
  poly <- cbind(e[1] + c(0.2, 0.7, 0.7, 0.2) * (e[2] - e[1]),
                e[3] + c(0.1, 0.1, 0.6, 0.6) * (e[4] - e[3]))
  inside <- xy[, 1] > poly[1, 1] & xy[, 1] < poly[2, 1] &
    xy[, 2] > poly[1, 2] & xy[, 2] < poly[3, 2]
  expect_equal(nal_clip(s, poly), inside)
  expect_true(sum(inside) > 100 && sum(!inside) > 100)

  # connected components
  cc <- conncomps(s)
  dist <- stream_distance(s, "from_outlet")
  maxd <- tapply(dist[cc > 0], cc[cc > 0], max)
  want <- cc > 0 & maxd[as.character(pmax(cc, 1))] > 3000
  expect_equal(nal_conncomps(s, min_length = 3000), as.vector(want))
})
