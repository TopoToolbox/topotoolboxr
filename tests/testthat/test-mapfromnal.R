# An independent reference for D8: follow the flow paths with pointer jumping
first_stream_node <- function(fd, s) {
  n <- prod(dim_cr(fd))
  is_stream <- logical(n)
  is_stream[s$IXgrid] <- TRUE
  p <- seq_len(n)
  p[fd$source + 1L] <- fd$target + 1L
  p[is_stream] <- which(is_stream)
  for (i in 1:30) p <- p[p]
  id <- integer(n)
  id[s$IXgrid] <- seq_along(s$IXgrid)
  ifelse(is_stream[p], id[p], 0L)
}

# An independent reference for D-infinity: weighted mean in reverse
# topological order (Kahn's algorithm on the reversed network)
mean_downstream <- function(fd, s, v) {
  n <- prod(dim_cr(fd))
  is_stream <- logical(n)
  is_stream[s$IXgrid] <- TRUE
  val <- rep(NA_real_, n)
  val[s$IXgrid] <- v
  src <- fd$source + 1L
  tgt <- fd$target + 1L
  # cells that drain to the stream
  dep <- is_stream
  repeat {
    new <- dep[tgt] & !dep[src]
    if (!any(new)) break
    dep[src[new]] <- TRUE
  }
  e <- which(!is_stream[src] & dep[src] & dep[tgt])
  out_of <- split(e, src[e])
  done <- is_stream
  todo <- as.integer(names(out_of))
  while (length(todo) > 0) {
    progress <- FALSE
    for (u in todo) {
      ee <- out_of[[as.character(u)]]
      t <- tgt[ee]
      if (all(done[t])) {
        f <- fd$fraction[ee]
        val[u] <- sum(f * val[t]) / sum(f)
        done[u] <- TRUE
        progress <- TRUE
      }
    }
    todo <- todo[!done[todo]]
    if (!progress) stop("no progress")
  }
  val[!dep] <- NA
  val
}

test_that("D8: values come from the nearest stream node downstream", {
  # A plane that dips to the east: every row drains along itself to column 7,
  # which is the stream
  z <- outer(1:7, 1:7, function(r, c) 100 - c)
  dem <- mat2rast(z, 10)
  fd <- FLOWobj(dem)
  s <- STREAMobj(fd, stream_pixels = ifelse(col(z) == 7, 1, 0))
  expect_equal(length(s$IXgrid), 7)
  v <- mapfromnal(fd, s, as.numeric(1:7) * 10)
  expect_s4_class(v, "SpatRaster")
  m <- matrix(terra::values(v, mat = FALSE), 7, byrow = TRUE)
  expect_equal(m, matrix(rep(seq(10, 70, 10), 7), 7))
  expect_equal(terra::nlyr(v), 1)
  expect_true(terra::compareGeom(v, dem, stopOnError = FALSE))
})

test_that("D8: cells that do not reach the stream are NA", {
  z <- outer(1:7, 1:7, function(r, c) 100 - c)
  fd <- FLOWobj(mat2rast(z, 10))
  # the stream is the upper half of column 7
  s <- STREAMobj(fd, stream_pixels = ifelse(col(z) == 7 & row(z) <= 3, 1, 0))
  v <- matrix(terra::values(mapfromnal(fd, s, c(1, 2, 3)), mat = FALSE), 7,
              byrow = TRUE)
  expect_equal(v[1:3, ], matrix(rep(c(1, 2, 3), 7), 3))
  expect_true(all(is.na(v[4:7, ])))
  # a value that is missing in the stream is missing in the cells
  v2 <- matrix(terra::values(mapfromnal(fd, s, c(1, NA, 3)), mat = FALSE), 7,
               byrow = TRUE)
  expect_true(all(is.na(v2[2, ])))
  expect_equal(v2[1, ], rep(1, 7))
})

test_that("D8 agrees with an independent search along the flow paths", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem)
  s <- STREAMobj(fd, threshold = 500)
  nal <- stream_distance(s, "from_outlet") + seq_along(s$IXgrid) / 1000
  v <- terra::values(mapfromnal(fd, s, nal), mat = FALSE)
  id <- first_stream_node(fd, s)
  want <- ifelse(id > 0, nal[pmax(id, 1)], NA)
  expect_equal(v, want)
  # a grid as input works too
  acc <- flowacc(fd)
  va <- terra::values(mapfromnal(fd, s, acc), mat = FALSE)
  expect_equal(va, ifelse(id > 0, terra::values(acc, mat = FALSE)[s$IXgrid][pmax(id, 1)], NA))
  # the stream cells have their own values
  expect_equal(v[s$IXgrid], nal)
})

test_that("D-infinity: values are averaged with the flow fractions", {
  # Every cell passes half of its flow to the east and half to the
  # south-east. The stream is column 7 and its value is the row.
  z <- outer(1:7, 1:7, function(r, c) 100 - (c + tan(pi / 8) * r))
  dem <- mat2rast(z, 10)
  fdi <- FLOWobj(dem, method = "dinf")
  s <- STREAMobj(FLOWobj(dem), stream_pixels = ifelse(col(z) == 7, 1, 0))
  v <- matrix(terra::values(mapfromnal(fdi, s, as.numeric(1:7)), mat = FALSE),
              7, byrow = TRUE)
  # After k steps, the cell has the mean of the rows r, r + 1, .. r + k with
  # the weights of the binomial distribution: r + k / 2
  for (r in 1:3) for (c in 4:7) {
    expect_equal(v[r, c], r + (7 - c) / 2, tolerance = 1e-5,
                 info = paste(r, c))
  }
  # a constant is mapped to a constant
  v1 <- terra::values(mapfromnal(fdi, s, rep(5, 7)), mat = FALSE)
  expect_equal(v1[!is.na(v1)], rep(5, sum(!is.na(v1))), tolerance = 1e-6)
  expect_false(anyNA(v1))
})

test_that("D-infinity rescales the flow that stays in the dependence area", {
  # The stream is the upper part of column 7. Flow towards the south east
  # leaves the area that drains to the stream, so cells next to the lower end
  # of the stream average over the flow that reaches the stream.
  z <- outer(1:7, 1:7, function(r, c) 100 - (c + tan(pi / 8) * r))
  dem <- mat2rast(z, 10)
  fdi <- FLOWobj(dem, method = "dinf")
  s <- STREAMobj(FLOWobj(dem), stream_pixels = ifelse(col(z) == 7 & row(z) <= 4, 1, 0))
  v <- terra::values(mapfromnal(fdi, s, c(1, 2, 3, 4)), mat = FALSE)
  want <- mean_downstream(fdi, s, c(1, 2, 3, 4))
  expect_equal(is.na(v), is.na(want))
  expect_equal(v, want, tolerance = 1e-5)
  # cell (4, 6) sends half of its flow to (4, 7) and half to (5, 7), which is
  # not in the area: its value is the one of (4, 7)
  expect_equal(v[(4 - 1) * 7 + 6], 4, tolerance = 1e-5)
  # values stay within the range of the stream values
  expect_true(all(v[!is.na(v)] >= 1 - 1e-6 & v[!is.na(v)] <= 4 + 1e-6))
})

test_that("D-infinity agrees with an independent weighted average", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  # a small part of the DEM
  small <- dem[200:290, 400:490, drop = FALSE]
  fdi <- FLOWobj(small, method = "dinf")
  s <- STREAMobj(FLOWobj(small), threshold = 100)
  expect_gt(length(s$IXgrid), 50)
  nal <- stream_distance(s, "from_outlet")
  v <- terra::values(mapfromnal(fdi, s, nal), mat = FALSE)
  want <- mean_downstream(fdi, s, nal)
  expect_equal(is.na(v), is.na(want))
  expect_equal(v, want, tolerance = 1e-4)
  expect_gt(sum(!is.na(v)), 1000)
})

test_that("inputs are checked", {
  z <- outer(1:7, 1:7, function(r, c) 100 - c)
  fd <- FLOWobj(mat2rast(z, 10))
  s <- STREAMobj(fd, stream_pixels = ifelse(col(z) == 7, 1, 0))
  expect_error(mapfromnal(1, s, 1:7), "FLOWobj")
  expect_error(mapfromnal(fd, 1, 1:7), "STREAMobj")
  expect_error(mapfromnal(fd, s, 1:3), "one value per node")
  other <- FLOWobj(mat2rast(outer(1:6, 1:6, function(r, c) 100 - c), 10))
  expect_error(mapfromnal(other, s, 1:7), "same grid")
})
