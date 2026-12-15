# Hand-made Y-shaped network, see test-STREAMobj.R
make_y_network <- function() {
  r <- terra::rast(nrows = 5, ncols = 6, xmin = 0, xmax = 60, ymin = 0,
                   ymax = 50, crs = "EPSG:25833")
  s <- list(stream = c(1L, 3L, 8L, 14L, 20L),
            source = c(0L, 1L, 2L, 3L),
            target = c(2L, 2L, 3L, 4L),
            raster = r,
            cellsize = 10)
  class(s) <- "STREAMobj"
  s
}

test_that("STREAMobj2SpatVector returns one line per segment", {
  s <- make_y_network()
  v <- STREAMobj2SpatVector(s)
  expect_s4_class(v, "SpatVector")
  expect_equal(terra::geomtype(v), "lines")
  expect_equal(nrow(v), 2)
  expect_equal(terra::crs(v), terra::crs(s$raster))
  d_diag <- 10 * sqrt(2)
  expect_equal(v$id, 1:2)
  expect_equal(v$length, c(d_diag + 20, d_diag))
  g <- terra::geom(v)
  expect_equal(g[g[, "geom"] == 1, "x"], c(15, 25, 25, 25))
  expect_equal(g[g[, "geom"] == 1, "y"], c(45, 35, 25, 15))
  expect_equal(g[g[, "geom"] == 2, "x"], c(35, 25))
  expect_equal(sum(terra::perim(v)), sum(v$length), tolerance = 1e-6)
  expect_error(STREAMobj2SpatVector(1), "must be a STREAMobj")
})

test_that("STREAMobj2SpatVector handles networks without edges", {
  s <- make_y_network()
  v <- STREAMobj2SpatVector(subgraph(s, rep(FALSE, 5)))
  expect_s4_class(v, "SpatVector")
  expect_equal(nrow(v), 0)
})

test_that("STREAMobj2SpatVector works on a real DEM", {
  data(srtm_bigtujunga30m_utm11)
  DEM <- GRIDobj(srtm_bigtujunga30m_utm11)
  S <- STREAMobj(FLOWobj(DEM), threshold = 1000)
  v <- STREAMobj2SpatVector(S)
  expect_equal(nrow(v), 222)
  expect_equal(nrow(terra::geom(v)), 13878) # one vertex per segment pixel
  expect_equal(terra::crs(v), terra::crs(DEM$raster))
  # The file round trip keeps the geometries
  f <- tempfile(fileext = ".gpkg")
  terra::writeVector(v, f)
  expect_equal(nrow(terra::vect(f)), 222)
})

test_that("plotc maps values to the ends of the palette", {
  s <- make_y_network()
  palette <- grDevices::hcl.colors(256, "viridis")
  z <- c(10, 10, 20, 30, 40)
  cols <- topotoolboxr:::.stream_edge_colors(s, z, palette, range(z))
  # edges: A-C (mean 15), B-C (15), C-D (25), D-E (35)
  expect_length(cols, 4)
  expect_equal(cols[1], cols[2])
  expect_equal(cols[1], palette[round((15 - 10) / 30 * 255) + 1])
  expect_equal(cols[4], palette[round((35 - 10) / 30 * 255) + 1])
  # zlim clips values outside of the range
  clipped <- topotoolboxr:::.stream_edge_colors(s, z, palette, c(20, 30))
  expect_equal(clipped[1], palette[1])
  expect_equal(clipped[4], palette[256])
  # Missing values get the NA color
  z[3] <- NA
  na <- topotoolboxr:::.stream_edge_colors(s, z, palette, c(10, 40), "red")
  expect_equal(na[c(1, 2, 3)], rep("red", 3))
  expect_false(na[4] == "red")
  # A constant attribute does not divide by zero
  flat <- topotoolboxr:::.stream_edge_colors(s, rep(5, 5), palette, c(5, 5))
  expect_equal(unique(flat), palette[round(0.5 * 255) + 1])
})

test_that("plotc accepts palettes, color vectors and functions", {
  expect_length(topotoolboxr:::.stream_palette("Spectral", 10), 10)
  expect_length(topotoolboxr:::.stream_palette(c("blue", "red"), 10), 10)
  expect_length(topotoolboxr:::.stream_palette(rainbow, 10), 10)
  expect_error(topotoolboxr:::.stream_palette("nonsense", 10), "palette")
  expect_error(topotoolboxr:::.stream_palette("red", 10), "palette")
})

test_that("plotc draws and validates its input", {
  s <- make_y_network()
  pdf(NULL)
  on.exit(dev.off())
  z <- c(5, 4, 3, 1, 0)
  expect_no_error(plotc(s, z))
  expect_no_error(plotc(s, z, add = TRUE, col = "Spectral", lwd = 3,
                        legend_label = "z", zlim = c(0, 10)))
  expect_no_error(plotc(s, rep(1, 5), legend = FALSE))
  expect_no_error(plotc(subgraph(s, rep(FALSE, 5)), numeric(0)))
  expect_identical(plotc(s, z), s)
  expect_error(plotc(s, z, zlim = c(2, 1)), "zlim")
  expect_error(plotc(s, z, zlim = 1), "zlim")
  expect_error(plotc(s, 1:4), "one value per node")
  expect_error(plotc(s, letters[1:5]), "numeric")
  expect_error(plotc(1, z), "must be a STREAMobj")
})
