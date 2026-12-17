test_that("streampoi finds points of interest as node attribute lists", {
  s <- make_y_network()
  # The default is channel heads
  expect_equal(streampoi(s), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(streampoi(s, "channelheads"), streampoi(s))
  expect_equal(streampoi(s, "outlets"), c(FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_equal(streampoi(s, "confluences"), c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(streampoi(s, "bconfluences"), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(streampoi(s, "outlets", "nal"), streampoi(s, "outlets"))
  # Several types are combined with "or"
  expect_equal(streampoi(s, c("channelheads", "outlets")),
               c(TRUE, TRUE, FALSE, FALSE, TRUE))
  expect_equal(streampoi(s, c("channelheads", "confluences", "outlets",
                              "bconfluences")),
               c(TRUE, TRUE, TRUE, FALSE, TRUE))
  # Abbreviations that are unique, as in the MATLAB version
  expect_equal(streampoi(s, "confluence"), streampoi(s, "confluences"))
  expect_equal(streampoi(s, "outlet"), streampoi(s, "outlets"))
  expect_equal(streampoi(s, "chan"), streampoi(s, "channelheads"))
  expect_equal(streampoi(s, "bconf"), streampoi(s, "bconfluences"))
})

test_that("streampoi returns cell numbers and coordinates", {
  s <- make_y_network()
  expect_equal(streampoi(s, "channelheads", "ix"), c(2L, 4L))
  expect_equal(streampoi(s, "outlets", "ix"), 21L)
  expect_equal(streampoi(s, c("channelheads", "outlets"), "ix"),
               c(2L, 4L, 21L))
  expect_type(streampoi(s, "outlets", "ix"), "integer")

  xy <- streampoi(s, "channelheads", "xy")
  expect_equal(colnames(xy), c("x", "y"))
  expect_equal(unname(xy), cbind(c(15, 35), c(45, 45)))
  expect_equal(unname(streampoi(s, "outlets", "xy")), cbind(25, 15))
  # Cell numbers and coordinates describe the same cells
  expect_equal(unname(terra::xyFromCell(s$raster, streampoi(s, "confluence",
                                                           "ix"))),
               unname(streampoi(s, "confluence", "xy")))

  v <- streampoi(s, c("channelheads", "outlets"), "SpatVector")
  expect_s4_class(v, "SpatVector")
  expect_equal(terra::geomtype(v), "points")
  expect_equal(nrow(v), 3)
  expect_equal(terra::crs(v), terra::crs(s$raster))
  expect_equal(unname(terra::crds(v)),
               unname(streampoi(s, c("channelheads", "outlets"), "xy")))
})

test_that("streampoi handles networks without points", {
  e <- subgraph(make_y_network(), rep(FALSE, 5))
  expect_equal(streampoi(e, "outlets"), logical(0))
  expect_equal(streampoi(e, "outlets", "ix"), integer(0))
  expect_equal(dim(streampoi(e, "outlets", "xy")), c(0, 2))
  expect_equal(nrow(streampoi(e, "outlets", "SpatVector")), 0)
})

test_that("streampoi validates its input", {
  s <- make_y_network()
  expect_error(streampoi(1), "must be a STREAMobj")
  expect_error(streampoi(s, "nonsense"), "not supported")
  expect_error(streampoi(s, c("outlets", "nonsense")), "'nonsense' is not")
  # Ambiguous abbreviations
  expect_error(streampoi(s, "c"), "not supported")
  expect_error(streampoi(s, 1), "character vector")
  expect_error(streampoi(s, character(0)), "character vector")
  expect_error(streampoi(s, "outlets", "nonsense"), "'outformat' must be")
  expect_error(streampoi(s, "outlets", c("ix", "xy")), "'outformat' must be")
})

test_that("streampoi reproduces the numbers of pytopotoolbox on a real DEM", {
  data(srtm_bigtujunga30m_utm11)
  DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
  S <- STREAMobj(FLOWobj(DEM), threshold = 1000)
  expect_equal(sum(streampoi(S, "channelheads")), 222)
  expect_equal(sum(streampoi(S, "outlets")), 32)
  expect_equal(sum(streampoi(S, "confluences")), 190)
  expect_equal(length(streampoi(S, "channelheads", "ix")), 222)
  expect_equal(nrow(streampoi(S, "confluences", "xy")), 190)
  expect_equal(nrow(streampoi(S, c("channelheads", "outlets"), "SpatVector")),
               222 + 32)
  ix <- streampoi(S, "outlets", "ix")
  expect_equal(unname(terra::xyFromCell(DEM, ix)),
               unname(streampoi(S, "outlets", "xy")))
  expect_true(all(ix %in% getoutlets(FLOWobj(DEM))))
})
