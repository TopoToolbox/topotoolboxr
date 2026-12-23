d_diag <- 10 * sqrt(2)

test_that("distances on a hand-made network are correct", {
  s <- make_y_network()
  expect_equal(node_to_node_distance(s), c(d_diag, d_diag, 10, 10))
  expect_equal(stream_distance(s),
               c(20 + d_diag, 20 + d_diag, 20, 10, 0), tolerance = 1e-6)
  expect_equal(stream_distance(s, "max_from_ch"),
               c(0, 0, d_diag, 10 + d_diag, 20 + d_diag), tolerance = 1e-6)
  expect_equal(stream_distance(s, "min_from_ch"),
               c(0, 0, d_diag, 10 + d_diag, 20 + d_diag), tolerance = 1e-6)
  expect_equal(stream_distance(s, "node_to_node"),
               c(d_diag, d_diag, 10, 10, 0), tolerance = 1e-6)
  expect_error(stream_distance(s, "nonsense"), "not supported")
})

test_that("points of interest, order and components are correct", {
  s <- make_y_network()
  expect_equal(streampoi(s, "channelheads"), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(streampoi(s, "outlets"), c(FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_equal(streampoi(s, "confluences"), c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(streampoi(s, "bconfluences"), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_error(streampoi(s, "nonsense"), "not supported")
  expect_equal(streamorder(s), c(1, 1, 2, 2, 2))
  expect_equal(streamorder(s, "shreve"), c(1, 1, 2, 2, 2))
  expect_error(streamorder(s, "nonsense"), "Invalid method")
  expect_equal(conncomps(s), rep(1L, 5))
})

test_that("indices and coordinates use the documented conventions", {
  s <- make_y_network()
  expect_equal(dim_cr(s), c(6, 5))
  expect_equal(unname(node_indices(s)),
               cbind(c(0, 0, 1, 2, 3), c(1, 3, 2, 2, 2)))
  expect_equal(unname(source_indices(s)), unname(node_indices(s))[1:4, ])
  expect_equal(unname(target_indices(s)), unname(node_indices(s))[c(3, 3, 4, 5), ])
  # Cell centers; y decreases with the row number
  expect_equal(unname(node_coordinates(s)),
               cbind(c(15, 35, 25, 25, 25), c(45, 45, 35, 25, 15)))
})

test_that("ezgetnal extracts node values from grids in the right orientation", {
  s <- make_y_network()
  m <- matrix(seq_len(30), 5, 6, byrow = TRUE) # value = row * 6 + col + 1
  expect_equal(ezgetnal(s, m), c(2, 4, 9, 15, 21))
  r <- s$raster
  terra::values(r) <- c(t(m))
  expect_equal(ezgetnal(s, r), c(2, 4, 9, 15, 21))
  expect_equal(ezgetnal(s, 3), rep(3, 5))
  expect_equal(ezgetnal(s, 1:5), 1:5)
  expect_error(ezgetnal(s, 1:4), "one value per node")
  expect_error(ezgetnal(s, t(m)), "does not match")
})

test_that("gradient, ksn, imposemin and chitransform are correct", {
  s <- make_y_network()
  z <- c(5, 4, 3, 1, 0)
  expect_equal(stream_gradient(s, z),
               c(2 / d_diag, 1 / d_diag, 0.2, 0.1, 0), tolerance = 1e-6)
  # Minima imposition removes the increase in elevation downstream of B
  z_up <- c(5, 2, 3, 1, 0)
  expect_equal(imposemin(s, z_up), c(5, 2, 2, 1, 0), tolerance = 1e-6)
  expect_equal(stream_gradient(s, z_up, impose = TRUE)[2], 0)
  area <- c(1, 1, 3, 4, 5)
  expect_equal(ksn(s, z, area, theta = 0.5),
               stream_gradient(s, z) / (area * 100)^(-0.5), tolerance = 1e-6)
  # Integral of 1 / area along the stream (trapezoidal rule)
  chi <- chitransform(s, area, a0 = 1, mn = 1, correctcellsize = FALSE)
  expected_c <- 0.5 * (1 / 4 + 1 / 5) * 10 + 0.5 * (1 / 3 + 1 / 4) * 10
  expect_equal(chi[5:3], c(0, 0.5 * (1 / 4 + 1 / 5) * 10, expected_c),
               tolerance = 1e-6)
  expect_equal(chi[1], expected_c + 0.5 * (1 + 1 / 3) * d_diag,
               tolerance = 1e-6)
})

test_that("subgraph operations work on a hand-made network", {
  s <- make_y_network()
  sub <- subgraph(s, c(TRUE, FALSE, TRUE, TRUE, TRUE))
  expect_equal(sub$IXgrid, c(2L, 9L, 15L, 21L))
  expect_equal(sub$source, 0:2)
  expect_equal(sub$target, 1:3)

  up <- upstreamto(s, c(FALSE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(up$IXgrid, c(2L, 4L, 9L, 15L))
  down <- downstreamto(s, c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(down$IXgrid, c(2L, 9L, 15L, 21L))

  # Ties between the two tributaries go to the first one
  expect_equal(trunk(s)$IXgrid, c(2L, 9L, 15L, 21L))
  # The tributary can be chosen with a node attribute list
  expect_equal(trunk(s, downstream_distance = c(0, 1, 0, 0, 0))$IXgrid,
               c(4L, 9L, 15L, 21L))

  # Isolated nodes are removed by clean(), and components are ranked by size
  s2 <- s
  s2$IXgrid <- c(s$IXgrid, 30L, 29L, 28L)
  s2$source <- c(s$source, 5L)
  s2$target <- c(s$target, 6L)
  expect_equal(clean(s2)$IXgrid, c(s$IXgrid, 30L, 29L))
  expect_equal(conncomps(s2), c(1, 1, 1, 1, 1, 2, 2, 0))
  expect_equal(klargestconncomps(s2)$IXgrid, s$IXgrid)
  expect_equal(klargestconncomps(s2, 2)$IXgrid, c(s$IXgrid, 30L, 29L))
})

test_that("segments and grids of a hand-made network are correct", {
  s <- make_y_network()
  xy <- STREAMobj2XY(s)
  expect_length(xy, 2)
  expect_equal(unname(xy[[1]]), cbind(c(15, 25, 25, 25), c(45, 35, 25, 15)))
  expect_equal(unname(xy[[2]]), cbind(c(35, 25), c(45, 35)))
  xy <- STREAMobj2XY(s, list(1:5, 5:1))
  expect_equal(unname(xy[[1]]), cbind(c(1, 3, 4, 5), c(5, 3, 2, 1)))
  # matrices and data frames with two columns work as well
  xy2 <- STREAMobj2XY(s, cbind(1:5, 5:1))
  expect_equal(xy2, xy)
  expect_equal(STREAMobj2XY(s, data.frame(a = 1:5, b = 5:1)), xy)
  # a single node attribute list is an error, and not a list of scalars
  expect_error(STREAMobj2XY(s, c(10, 20, 30, 40, 50)), "list of two")
  expect_error(STREAMobj2XY(s, list(1:5)), "list of two")
  expect_error(STREAMobj2XY(s, list(1:5, 5:1, 1:5)), "list of two")

  mask <- terra::as.matrix(STREAMobj2SpatRaster(s), wide = TRUE)
  expect_equal(dim(mask), c(5, 6))
  expect_equal(which(t(mask) == 1), c(2, 4, 9, 15, 21)) # row-major
  expect_equal(sum(mask), 5)
  vals <- terra::as.matrix(STREAMobj2SpatRaster(s, c(10, 20, 30, 40, 50)),
                         wide = TRUE)
  expect_equal(vals[4, 3], 50)
  expect_equal(vals[1, 2], 10)
  expect_equal(sum(!is.na(vals)), 5)
})

test_that("an empty stream network is handled", {
  s <- make_y_network()
  e <- subgraph(s, rep(FALSE, 5))
  expect_length(e$IXgrid, 0)
  expect_length(streampoi(e, "outlets"), 0)
  expect_length(stream_distance(e), 0)
  expect_length(STREAMobj2XY(e), 0)
  expect_output(print(e), "Nodes:         0")
})

# Cross-validated against pytopotoolbox on the Big Tujunga DEM
data(srtm_bigtujunga30m_utm11)
DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
FD <- FLOWobj(DEM)
ACC <- flowacc(FD)
S <- STREAMobj(FD, threshold = 1000)

test_that("STREAMobj reproduces pytopotoolbox on a real DEM", {
  expect_s3_class(S, "STREAMobj")
  expect_length(S$IXgrid, 13691)
  expect_length(S$source, 13656)
  expect_equal(sum(streampoi(S, "channelheads")), 222)
  expect_equal(sum(streampoi(S, "outlets")), 32)
  expect_equal(sum(streampoi(S, "confluences")), 190)
  expect_equal(max(streamorder(S)), 4)
  expect_equal(max(streamorder(S, "shreve")), 102)
  expect_equal(sum(stream_distance(S)), 224591664, tolerance = 1e-5)
  expect_equal(max(stream_distance(S)), 46640.07, tolerance = 1e-5)
  expect_equal(sum(chitransform(S, ACC)), 34223420, tolerance = 1e-5)
  expect_equal(sum(ksn(S, DEM, ACC, impose = TRUE)), 1128620.32,
               tolerance = 1e-5)
  expect_equal(sum(stream_gradient(S, DEM, impose = TRUE)), 1215.2962,
               tolerance = 1e-5)
  expect_length(STREAMobj2XY(S), 222)
})

test_that("derived networks reproduce pytopotoolbox on a real DEM", {
  expect_length(trunk(S)$IXgrid, 4796)
  expect_length(klargestconncomps(S, 2)$IXgrid, 8780)
  expect_length(clean(S)$IXgrid, 13688)
  expect_length(removeedgeeffects(S, FD, DEM)$IXgrid, 11643)
  expect_length(STREAMobj(FD)$IXgrid, 4478)
})

test_that("STREAMobj can be built from several inputs", {
  by_pixels <- STREAMobj(FD, stream_pixels = ACC >= 1000)
  expect_equal(by_pixels$IXgrid, S$IXgrid)
  expect_warning(STREAMobj(FD, stream_pixels = ACC >= 1000, threshold = 5),
                 "ignored")
  by_area <- STREAMobj(FD, units = "m2", threshold = 1000 * 30^2)
  expect_equal(by_area$IXgrid, S$IXgrid)
  # Channel heads given as row and column indices (1-based) or as a grid
  heads <- which(streampoi(S, "channelheads"))[1:20]
  idx <- node_indices(S)[heads, ] + 1
  by_heads <- STREAMobj(FD, channelheads = idx)
  mask <- matrix(0, terra::nrow(DEM), terra::ncol(DEM))
  mask[idx] <- 1
  expect_equal(STREAMobj(FD, channelheads = mask)$IXgrid, by_heads$IXgrid)
  expect_true(all(by_heads$IXgrid %in% S$IXgrid))
  expect_true(all(S$IXgrid[heads] %in% by_heads$IXgrid))
  expect_error(STREAMobj(FD, units = "ha"), "Invalid units")
  expect_error(STREAMobj(FD, channelheads = 1:3), "two-column")
  expect_error(STREAMobj(DEM), "must be a FLOWobj")
})

test_that("STREAMobj can be printed and plotted", {
  expect_output(print(S), "Channel heads: 222")
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plot(S))
  expect_no_error(plot(DEM))
  expect_no_error(plot(S, add = TRUE, col = "red"))
  expect_no_error(plotdz(S, DEM, dunit = "km"))
  expect_error(plotdz(S, DEM, dunit = "mm"), "dunit")
})


test_that("IXgrid holds the cell numbers of the nodes in the grid", {
  s <- make_y_network()
  expect_equal(s$IXgrid, c(2L, 4L, 9L, 15L, 21L))
  cells <- terra::cellFromRowCol(s$raster, c(1, 1, 2, 3, 4), c(2, 4, 3, 3, 3))
  expect_equal(s$IXgrid, cells)
  expect_equal(unname(terra::xyFromCell(s$raster, s$IXgrid)),
               unname(node_coordinates(s)))
  # Subsets keep the cell numbers of the remaining nodes
  sub <- subgraph(s, c(FALSE, TRUE, TRUE, TRUE, TRUE))
  expect_equal(sub$IXgrid, c(4L, 9L, 15L, 21L))
  # ... and the cell numbers can be used to extract values from grids
  r <- s$raster
  terra::values(r) <- seq_len(terra::ncell(r))
  expect_equal(terra::values(r, mat = FALSE)[s$IXgrid], s$IXgrid)
  expect_equal(ezgetnal(s, r), s$IXgrid)
})

test_that("IXgrid of a real DEM are the stream cells in ascending order", {
  data(srtm_bigtujunga30m_utm11)
  DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
  FD <- FLOWobj(DEM)
  S <- STREAMobj(FD, threshold = 1000)
  # Independent definition: all cells with an upslope area of 1000 or more
  A <- terra::values(flowacc(FD), mat = FALSE)
  expect_equal(S$IXgrid, which(A >= 1000))
  expect_type(S$IXgrid, "integer")
  expect_false(is.unsorted(S$IXgrid))
  expect_equal(unname(terra::xyFromCell(DEM, S$IXgrid)),
               unname(node_coordinates(S)))
  # Both conventions agree: the zero-based indices of node_indices
  rc <- node_indices(S)
  expect_equal(S$IXgrid, terra::cellFromRowCol(DEM, rc[, 1] + 1, rc[, 2] + 1))
})
