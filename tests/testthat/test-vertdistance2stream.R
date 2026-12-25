# Height above nearest drainage

# The first stream cell downstream of each cell, found by pointer jumping
first_stream_cell <- function(fd, s) {
  n <- prod(dim_cr(fd))
  is_stream <- logical(n)
  is_stream[s$IXgrid] <- TRUE
  p <- seq_len(n)
  p[fd$source + 1L] <- fd$target + 1L
  p[is_stream] <- which(is_stream)
  for (i in 1:30) p <- p[p]
  ifelse(is_stream[p], p, NA_integer_)
}

test_that("HAND of a plane is the elevation difference along the rows", {
  # dips to the east, the stream is column 7: z = 100 - c
  z <- outer(1:7, 1:7, function(r, c) 100 - c)
  dem <- mat2rast(z, 10)
  fd <- FLOWobj(dem)
  s <- STREAMobj(fd, stream_pixels = ifelse(col(z) == 7, 1, 0))
  h <- vertdistance2stream(fd, s, dem)
  expect_s4_class(h, "SpatRaster")
  expect_equal(names(h), "hand")
  expect_true(terra::compareGeom(h, dem, stopOnError = FALSE))
  m <- matrix(terra::values(h, mat = FALSE), 7, byrow = TRUE)
  expect_equal(m, outer(1:7, 1:7, function(r, c) 7 - c))
  expect_equal(m[, 7], rep(0, 7))
})

test_that("cells without a stream downstream and missing elevations are NA", {
  z <- outer(1:7, 1:7, function(r, c) 100 - c)
  dem <- mat2rast(z, 10)
  fd <- FLOWobj(dem)
  # stream: upper half of column 7
  s <- STREAMobj(fd, stream_pixels = ifelse(col(z) == 7 & row(z) <= 3, 1, 0))
  m <- matrix(terra::values(vertdistance2stream(fd, s, dem), mat = FALSE), 7,
              byrow = TRUE)
  expect_equal(m[1:3, ], outer(1:3, 1:7, function(r, c) 7 - c))
  expect_true(all(is.na(m[4:7, ])))
  # a missing elevation gives a missing value there only
  d2 <- dem
  d2[2 * 7 + 3] <- NA
  h2 <- matrix(terra::values(vertdistance2stream(fd, s, d2), mat = FALSE), 7,
               byrow = TRUE)
  expect_true(is.na(h2[3, 3]))
  expect_equal(sum(is.na(h2[1:3, ])), 1)
})

test_that("HAND agrees with an independent search on a real DEM", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- fillsinks(terra::unwrap(srtm_bigtujunga30m_utm11))
  fd <- FLOWobj(dem)
  s <- STREAMobj(fd, threshold = 500)
  z <- terra::values(dem, mat = FALSE)
  h <- terra::values(vertdistance2stream(fd, s, dem), mat = FALSE)
  p <- first_stream_cell(fd, s)
  expect_equal(h, z - z[p])
  expect_true(sum(!is.na(h)) > 0.8 * length(h))
  # on a filled DEM, cells are never lower than the stream they drain to
  expect_true(all(h[!is.na(h)] >= 0))
  expect_equal(h[s$IXgrid], rep(0, length(s$IXgrid)))
  # the elevation difference is large far from the streams
  expect_gt(max(h, na.rm = TRUE), 200)
})

test_that("with D-infinity, HAND is the fuzzy version", {
  # Flow is shared between the east and the south east, so the stream
  # elevation is the average over the rows r, r + 1, .., r + (7 - c) with
  # binomial weights. With the slope t per row, HAND = (7 - c) * (1 + t / 2)
  tt <- tan(pi / 8)
  z <- outer(1:7, 1:7, function(r, c) 100 - (c + tt * r))
  dem <- mat2rast(z, 10)
  fdi <- FLOWobj(dem, method = "dinf")
  s <- STREAMobj(FLOWobj(dem), stream_pixels = ifelse(col(z) == 7, 1, 0))
  m <- matrix(terra::values(vertdistance2stream(fdi, s, dem), mat = FALSE), 7,
              byrow = TRUE)
  for (r in 1:3) for (c in 4:7) {
    expect_equal(m[r, c], (7 - c) * (1 + tt / 2), tolerance = 1e-4,
                 info = paste(r, c))
  }
  # it is the difference to the mapped stream elevation
  ez <- mapfromnal(fdi, s, ezgetnal(s, dem))
  expect_equal(terra::values(vertdistance2stream(fdi, s, dem), mat = FALSE),
               terra::values(dem, mat = FALSE) - terra::values(ez, mat = FALSE),
               tolerance = 1e-4)
})

test_that("inputs are checked", {
  z <- outer(1:7, 1:7, function(r, c) 100 - c)
  dem <- mat2rast(z, 10)
  fd <- FLOWobj(dem)
  s <- STREAMobj(fd, stream_pixels = ifelse(col(z) == 7, 1, 0))
  expect_error(vertdistance2stream(1, s, dem), "FLOWobj")
  expect_error(vertdistance2stream(fd, 1, dem), "STREAMobj")
  expect_error(vertdistance2stream(fd, s, z), "SpatRaster")
  other <- mat2rast(matrix(1, 6, 6), 10)
  expect_error(vertdistance2stream(fd, s, other), "same grid")
})
