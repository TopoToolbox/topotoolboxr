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

# Arguments of the title recorded by the graphics device (main, sub, xlab, ylab)
recorded_title <- function() {
  dl <- grDevices::recordPlot()[[1]]
  for (e in rev(dl)) {
    if (is.list(e) && length(e) >= 2 &&
          identical(e[[2]][[1]]$name, "C_title")) {
      a <- as.list(e[[2]])[-1]
      return(list(main = a[[1]], sub = a[[2]], xlab = a[[3]], ylab = a[[4]]))
    }
  }
  NULL
}

test_that("plot, plotc and plotdz accept main, sub, xlab and ylab", {
  s <- make_y_network()
  z <- c(20, 20, 10, 5, 0)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  grDevices::dev.control("enable")

  plot(s, main = "A title", sub = "a sub", xlab = "east", ylab = "north")
  tt <- recorded_title()
  expect_equal(tt$main, "A title")
  expect_equal(tt$sub, "a sub")
  expect_equal(tt$xlab, "east")
  expect_equal(tt$ylab, "north")
  # defaults are kept
  plot(s)
  tt <- recorded_title()
  expect_null(tt$main)
  expect_equal(tt$xlab, "x")
  expect_equal(tt$ylab, "y")

  plotc(s, z, main = "Colored", legend = FALSE)
  expect_equal(recorded_title()$main, "Colored")
  plotdz(s, z, main = "Profile", ylab = "Elevation (m)")
  tt <- recorded_title()
  expect_equal(tt$main, "Profile")
  expect_equal(tt$ylab, "Elevation (m)")
  expect_equal(tt$xlab, "Distance (m)")

  # plot arguments are not passed on to lines() / segments(): no warnings
  expect_no_warning(plot(s, main = "x", col = "red", lwd = 2))
  expect_no_warning(plotc(s, z, main = "x", lend = 1))
  expect_no_warning(plotdz(s, z, main = "x", col = "red"))
  # with add = TRUE the plot arguments are ignored
  plot(s)
  expect_no_warning(plot(s, add = TRUE, main = "ignored", col = "blue"))
  expect_null(recorded_title()$main)
  expect_no_warning(plotc(s, z, add = TRUE, main = "ignored", legend = FALSE))
  expect_no_warning(plotdz(s, z, add = TRUE, main = "ignored"))
})
