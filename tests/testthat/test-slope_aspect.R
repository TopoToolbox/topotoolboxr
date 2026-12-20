# A plane that dips towards the compass bearing `bearing` (degrees clockwise
# from north) with the slope `tan_slope`. Cell size 10, grid 9 x 12.
dipping_plane <- function(bearing, tan_slope, nr = 9, nc = 12) {
  r <- mat2rast(matrix(0, nr, nc), cellsize = 10)
  xy <- terra::xyFromCell(r, seq_len(terra::ncell(r)))
  x <- xy[, 1] - mean(xy[, 1])
  y <- xy[, 2] - mean(xy[, 2])
  b <- bearing * pi / 180
  terra::values(r) <- 100 - tan_slope * (sin(b) * x + cos(b) * y)
  r
}

test_that("slope of a plane is the tangent of its inclination in all units", {
  dem <- dipping_plane(35, 0.4)
  v <- function(u) terra::values(slope(dem, u), mat = FALSE)
  expect_equal(v("tangent"), rep(0.4, terra::ncell(dem)), tolerance = 1e-5)
  expect_equal(v("degree"), rep(atan(0.4) * 180 / pi, terra::ncell(dem)),
               tolerance = 1e-5)
  expect_equal(v("radian"), rep(atan(0.4), terra::ncell(dem)),
               tolerance = 1e-5)
  expect_equal(v("percent"), rep(40, terra::ncell(dem)), tolerance = 1e-5)
  expect_equal(v("sine"), rep(sin(atan(0.4)), terra::ncell(dem)),
               tolerance = 1e-5)
  s <- slope(dem)
  expect_equal(names(s), "slope")
  expect_equal(terra::nlyr(s), 1)
  expect_true(terra::compareGeom(s, dem, stopOnError = FALSE))
})

test_that("slope rejects unknown units and invalid grids", {
  dem <- dipping_plane(0, 0.1)
  expect_error(slope(dem, "gradians"), "should be one of")
  expect_error(slope(1:10), "SpatRaster")
})

test_that("aspect is the compass bearing of the dip direction", {
  for (b in c(0, 45, 90, 135, 180, 225, 270, 315, 10, 200)) {
    a <- terra::values(aspect(dipping_plane(b, 0.3)), mat = FALSE)
    expect_equal(a, rep(b, length(a)), tolerance = 1e-4, info = paste(b))
  }
  expect_equal(names(aspect(dipping_plane(0, 0.3))), "aspect")
})

test_that("aspect agrees with the surface normal formula of TopoToolbox", {
  n <- 20
  z <- outer(seq_len(n), seq_len(n), function(r, c) {
    50 + 3 * sin(c / 4) + 2 * cos(r / 3) + 0.3 * c
  })
  dem <- mat2rast(z, 25)
  g <- gradient_secondorder(dem)
  dzdx <- terra::values(g$dzdx, mat = FALSE)
  dzdy <- terra::values(g$dzdy, mat = FALSE)
  # MATLAB: ASP = mod(90 + cart2pol(Nx, Ny), 360) with the normal
  # (Nx, Ny) = (-dz/dx, dz/dnorth)
  ref <- (90 + atan2(dzdy, -dzdx) * 180 / pi) %% 360
  expect_equal(terra::values(aspect(dem), mat = FALSE), ref, tolerance = 1e-5)
  # and the direction is that of the steepest descent: moving a little in
  # that direction lowers the surface fastest
  a <- terra::values(aspect(dem), mat = FALSE) * pi / 180
  rate <- -(dzdx * sin(a) + dzdy * cos(a))
  expect_equal(rate, sqrt(dzdx^2 + dzdy^2), tolerance = 1e-5)
})

test_that("aspect is NA on flat cells and where the DEM is missing", {
  z <- matrix(5, 7, 7)
  z[4, 4] <- NA
  a <- terra::values(aspect(mat2rast(z)), mat = FALSE)
  expect_true(all(is.na(a)))

  z <- outer(1:7, 1:7, function(r, c) 20 - c)
  z[2, 2] <- NA
  a <- matrix(terra::values(aspect(mat2rast(z)), mat = FALSE), 7, byrow = TRUE)
  expect_true(is.na(a[2, 2]))
  # Cells away from the missing value dip to the east
  expect_equal(a[6, 6], 90, tolerance = 1e-5)
  s <- matrix(terra::values(slope(mat2rast(z)), mat = FALSE), 7, byrow = TRUE)
  expect_true(is.na(s[2, 2]))
  expect_equal(s[6, 6], 1, tolerance = 1e-5)
})

test_that("classified aspect follows the scheme of Gomez-Plaza et al.", {
  bearings <- c(10, 50, 100, 140, 190, 230, 280, 320)
  want <- c(1, 3, 5, 7, 8, 6, 4, 2)
  for (k in seq_along(bearings)) {
    a <- terra::values(aspect(dipping_plane(bearings[k], 0.3),
                              classify = TRUE), mat = FALSE)
    expect_equal(unique(a), want[k], info = paste(bearings[k]))
  }
  # Sector boundaries belong to the sector that starts there
  a <- terra::values(aspect(dipping_plane(90, 0.3), classify = TRUE),
                     mat = FALSE)
  expect_equal(unique(a), 5)
  expect_error(aspect(dipping_plane(0, 0.3), classify = "yes"), "TRUE or FALSE")
})
