# Y network on a 5 x 6 grid with cell size 10. Node centres (x, y):
#   A (15, 45)  B (35, 45)  C (25, 35)  D (25, 25)  E (25, 15)
# C is the confluence, A and B are channel heads and E is the outlet.

test_that("locations are snapped to the nearest node", {
  s <- make_y_network()
  xy <- rbind(c(17, 47), c(27, 40), c(24, 14))
  out <- snap2stream(s, xy)
  expect_equal(out$node, c(1L, 3L, 5L))
  expect_equal(out$cell, c(2L, 9L, 21L))
  expect_equal(out$x, c(15, 25, 25))
  expect_equal(out$y, c(45, 35, 15))
  expect_equal(out$distance, c(sqrt(8), sqrt(4 + 25), sqrt(1 + 1)))
  expect_true(all(out$inrange))
  expect_equal(out$x_orig, xy[, 1])
  expect_equal(out$y_orig, xy[, 2])
  expect_equal(out$id, 1:3)
  # A point that lies on a node has distance zero
  expect_equal(snap2stream(s, cbind(25, 25))$distance, 0)
  # data.frame input
  expect_equal(snap2stream(s, data.frame(a = xy[, 1], b = xy[, 2])), out)
})

test_that("snapto restricts the nodes", {
  s <- make_y_network()
  p <- cbind(28, 38) # nearest overall: C (distance sqrt(18))
  expect_equal(snap2stream(s, p)$node, 3L)
  # nearest channel head: B (distance sqrt(98)), nearest outlet: E
  expect_equal(snap2stream(s, p, snapto = "channelhead")$node, 2L)
  expect_equal(snap2stream(s, p, snapto = "outlet")$node, 5L)
  expect_equal(snap2stream(s, cbind(25, 15), snapto = "confluence")$node, 3L)
  expect_equal(snap2stream(s, p, snapto = "chan")$node, 2L) # abbreviation
  expect_error(snap2stream(s, p, snapto = "river"), "snapto")
})

test_that("maxdist leaves distant locations unsnapped", {
  s <- make_y_network()
  out <- snap2stream(s, rbind(c(17, 47), c(100, 100)), maxdist = 10)
  expect_equal(out$inrange, c(TRUE, FALSE))
  expect_true(all(is.na(unlist(out[2, c("x", "y", "cell", "node")]))))
  expect_equal(out$distance[2], sqrt(65^2 + 55^2)) # B; distance is kept
  expect_equal(out$x_orig[2], 100)
  # A distance equal to maxdist is in range
  expect_true(snap2stream(s, cbind(15, 55), maxdist = 10)$inrange)
})

test_that("areas decide between nodes at the same distance", {
  s <- make_y_network()
  p <- cbind(20, 40) # A and C are both sqrt(50) away
  expect_equal(snap2stream(s, p)$node, 1L) # tie: first node
  area <- c(1, 1, 2, 3, 4)
  # A location with an upslope area of 2 belongs to C (area 2), not to A
  out <- snap2stream(s, p, nalarea = area, pointarea = 2, maxdist = 30)
  expect_equal(out$node, 3L)
  expect_equal(out$distance, sqrt(50))
  # D is nearest to (20, 22) but its area (100) differs a lot from the area
  # of the location (4): E, with the same area, is chosen although it is
  # farther away
  area2 <- c(1, 1, 2, 100, 4)
  expect_equal(snap2stream(s, cbind(20, 22))$node, 4L)
  far <- snap2stream(s, cbind(20, 22), nalarea = area2, pointarea = 4,
                     maxdist = 30)
  expect_equal(far$node, 5L)
  # The area difference enters with its square root: D (distance 3, area
  # difference 9, cost 3 + 3) wins over E (distance 7, same area, cost 7)
  sq <- snap2stream(s, cbind(25, 22), nalarea = c(1, 1, 2, 13, 4),
                    pointarea = 4, maxdist = 30)
  expect_equal(sq$node, 4L)
  # Only nodes within maxdist are candidates
  out <- snap2stream(s, cbind(20, 42), nalarea = area, pointarea = 4,
                     maxdist = 5)
  expect_false(out$inrange)
  expect_error(snap2stream(s, p, nalarea = area, pointarea = 2),
               "finite 'maxdist'")
  expect_error(snap2stream(s, p, nalarea = area, maxdist = 5), "together")
  expect_error(snap2stream(s, p, nalarea = area, pointarea = 1:2,
                           maxdist = 5), "one value per location")
})

test_that("input in another coordinate system is reprojected", {
  s <- make_y_network()
  nodes <- rbind(c(15, 45), c(25, 25)) + 0 # A and D
  v <- terra::vect(nodes, crs = "EPSG:25833")
  v_ll <- terra::project(v, "EPSG:4326")
  out <- snap2stream(s, v_ll)
  expect_equal(out$node, c(1L, 4L))
  expect_equal(out$distance, c(0, 0), tolerance = 1e-3)
  expect_equal(out$x_orig, nodes[, 1], tolerance = 1e-6)
  # A SpatVector in the same CRS is used as is
  expect_equal(snap2stream(s, v)$node, c(1L, 4L))
  expect_error(snap2stream(s, terra::vect("POLYGON ((0 0, 1 0, 1 1, 0 0))")),
               "points")
})

test_that("missing coordinates and the SpatVector output work", {
  s <- make_y_network()
  out <- snap2stream(s, rbind(c(17, 47), c(NA, 3), c(24, 14)))
  expect_equal(out$inrange, c(TRUE, FALSE, TRUE))
  expect_true(is.na(out$node[2]))
  v <- snap2stream(s, rbind(c(17, 47), c(NA, 3), c(24, 14)),
                   outformat = "SpatVector")
  expect_s4_class(v, "SpatVector")
  expect_equal(nrow(v), 2)
  expect_equal(terra::crds(v), cbind(x = c(15, 25), y = c(45, 15)),
               ignore_attr = TRUE)
  expect_equal(v$id, c(1, 3))
  expect_equal(v$node, c(1, 5))
})

test_that("the nearest node agrees with a brute force search on a real DEM", {
  data(srtm_bigtujunga30m_utm11, package = "topotoolboxr")
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem)
  s <- STREAMobj(fd, threshold = 1000)
  nxy <- node_coordinates(s)
  set.seed(7)
  # More points than fit in one chunk of the search
  cells <- sample(terra::ncell(dem), 600)
  xy <- terra::xyFromCell(dem, cells) + runif(1200, -15, 15)
  out <- snap2stream(s, xy)
  ref <- vapply(seq_len(nrow(xy)), function(i) {
    min(sqrt((nxy[, 1] - xy[i, 1])^2 + (nxy[, 2] - xy[i, 2])^2))
  }, numeric(1))
  expect_equal(out$distance, ref, tolerance = 1e-9)
  # The snapped node really lies at that distance
  d_node <- sqrt((nxy[out$node, 1] - xy[, 1])^2 + (nxy[out$node, 2] - xy[, 2])^2)
  expect_equal(d_node, ref, tolerance = 1e-9)
  expect_equal(out$cell, s$IXgrid[out$node])
  expect_equal(cbind(out$x, out$y), nxy[out$node, ], ignore_attr = TRUE)

  # Snapping to outlets only: compare with the brute force search again
  o <- which(streampoi(s, "outlets"))
  ref_o <- vapply(seq_len(40), function(i) {
    which.min((nxy[o, 1] - xy[i, 1])^2 + (nxy[o, 2] - xy[i, 2])^2)
  }, integer(1))
  out_o <- snap2stream(s, xy[1:40, ], snapto = "outlet")
  expect_equal(out_o$node, o[ref_o])
})

test_that("alongflow moves locations to the first node on their flow path", {
  data(srtm_bigtujunga30m_utm11, package = "topotoolboxr")
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem)
  s <- STREAMobj(fd, threshold = 1000)
  set.seed(11)
  cells <- sample(terra::ncell(dem), 300)
  xy <- terra::xyFromCell(dem, cells)
  out <- snap2stream(s, xy, alongflow = fd)

  # Reference: follow the flow path cell by cell
  nc <- terra::ncol(dem)
  down <- rep(NA_integer_, terra::ncell(dem))
  down[fd$source + 1L] <- fd$target + 1L
  is_node <- logical(terra::ncell(dem))
  is_node[s$IXgrid] <- TRUE
  ref_cell <- ref_dist <- rep(NA_real_, length(cells))
  for (i in seq_along(cells)) {
    u <- cells[i]
    d <- 0
    repeat {
      if (is_node[u]) { ref_cell[i] <- u; ref_dist[i] <- d; break }
      v <- down[u]
      if (is.na(v)) break
      dr <- abs((v - 1L) %/% nc - (u - 1L) %/% nc)
      dc <- abs((v - 1L) %% nc - (u - 1L) %% nc)
      d <- d + terra::xres(dem) * sqrt(dr^2 + dc^2)
      u <- v
    }
  }
  expect_equal(out$cell, as.integer(ref_cell))
  expect_equal(out$distance, ref_dist, tolerance = 1e-6)
  expect_equal(out$inrange, !is.na(ref_cell))
  # Both kinds of locations occur in this test
  expect_true(any(out$inrange) && any(!out$inrange))
  expect_equal(out$node, match(out$cell, s$IXgrid))

  # maxdist applies to the flow distance
  lim <- snap2stream(s, xy, alongflow = fd, maxdist = 500)
  expect_equal(lim$inrange, !is.na(ref_cell) & ref_dist <= 500)

  # Locations outside of the grid are not snapped
  e <- as.vector(terra::ext(dem))
  outside <- snap2stream(s, rbind(xy[1, ], c(e[1] - 1000, e[3] - 1000)),
                         alongflow = fd)
  expect_equal(outside$inrange[2], FALSE)

  # Only confluences as targets: a path stops at the first confluence
  cf <- snap2stream(s, xy, alongflow = fd, snapto = "confluence")
  conf_cells <- s$IXgrid[streampoi(s, "confluences")]
  expect_true(all(cf$cell[cf$inrange] %in% conf_cells))
  expect_error(snap2stream(s, xy, alongflow = fd, nalarea = 1, pointarea = 1,
                           maxdist = 5), "cannot be combined")
  expect_error(snap2stream(s, xy, alongflow = 1), "FLOWobj")
})

test_that("wrong input gives clear errors", {
  s <- make_y_network()
  expect_error(snap2stream(1, cbind(1, 1)), "STREAMobj")
  expect_error(snap2stream(s, 1:3), "two columns")
  expect_error(snap2stream(s, cbind("a", "b")), "numeric")
  expect_error(snap2stream(s, cbind(1, 1), maxdist = -1), "maxdist")
  expect_error(snap2stream(s, cbind(1, 1), outformat = "sf"), "outformat")
})

test_that("plot = TRUE draws without error", {
  s <- make_y_network()
  f <- tempfile(fileext = ".png")
  grDevices::png(f)
  on.exit({grDevices::dev.off(); unlink(f)})
  expect_no_error(snap2stream(s, rbind(c(17, 47), c(100, 100)), maxdist = 20,
                              plot = TRUE))
})
