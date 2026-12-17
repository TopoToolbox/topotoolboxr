# Independent reference: walk the flow path of each cell with plain loops.
# The distance of an edge is derived from the cell numbers of its two cells.
ref_down <- function(fd) {
  nc <- terra::ncol(fd$raster)
  cs <- terra::xres(fd$raster)
  n <- prod(dim_cr(fd))
  down <- rep(NA_integer_, n)
  down[fd$source + 1L] <- fd$target + 1L
  step <- function(u) {
    v <- down[u]
    dr <- abs((v - 1L) %/% nc - (u - 1L) %/% nc)
    dc <- abs((v - 1L) %% nc - (u - 1L) %% nc)
    cs * sqrt(dr^2 + dc^2)
  }
  list(down = down, step = step)
}

# Distances from each seed along its flow path: the minimum or maximum over
# the seeds whose path passes a cell
ref_seed_distance <- function(fd, seeds, fun) {
  r <- ref_down(fd)
  n <- prod(dim_cr(fd))
  out <- rep(NA_real_, n)
  for (s in seeds) {
    u <- s
    d <- 0
    repeat {
      out[u] <- if (is.na(out[u])) d else fun(out[u], d)
      v <- r$down[u]
      if (is.na(v)) break
      d <- d + r$step(u)
      u <- v
    }
  }
  out
}

# Distance of each cell to the first seed on its flow path (or the end)
ref_up_distance <- function(fd, seeds = NULL) {
  r <- ref_down(fd)
  n <- prod(dim_cr(fd))
  vapply(seq_len(n), function(u) {
    d <- 0
    repeat {
      if (!is.null(seeds) && u %in% seeds) return(d)
      v <- r$down[u]
      if (is.na(v)) return(if (is.null(seeds)) d else NA_real_)
      d <- d + r$step(u)
      u <- v
    }
  }, numeric(1))
}

rugged_fd <- function() {
  set.seed(42)
  z <- outer(1:30, 1:40, function(i, j) 0.5 * i + 0.3 * j) +
    matrix(runif(1200, 0, 8), 30, 40)
  FLOWobj(mat2rast(z, cellsize = 30))
}

test_that("flowdistance is the distance to the outlet on a plane", {
  fd <- FLOWobj(mat2rast(matrix(rep(7:1, each = 5), 5, 7)))
  d <- flowdistance(fd)
  expect_equal(matrix(terra::values(d, mat = FALSE), 5, 7, byrow = TRUE),
               matrix(rep(7 - 1:7, each = 5), 5, 7))
  # downstream: the flow length from the ridge
  dd <- flowdistance(fd, direction = "downstream")
  expect_equal(matrix(terra::values(dd, mat = FALSE), 5, 7, byrow = TRUE),
               matrix(rep(1:7 - 1, each = 5), 5, 7))
  # seeds in column 4 (cell numbers in the second row)
  seeds <- 7 + 4
  du <- flowdistance(fd, seeds)
  m <- matrix(terra::values(du, mat = FALSE), 5, 7, byrow = TRUE)
  expect_equal(m[2, ], c(3, 2, 1, 0, NA, NA, NA))  # upstream = west
  expect_true(all(is.na(m[-2, ])))
})

test_that("diagonal edges are sqrt(2) cell sizes long", {
  # A plane that dips to the south east
  z <- outer(1:6, 1:6, function(i, j) 20 - i - j)
  fd <- FLOWobj(mat2rast(z, cellsize = 10))
  w <- topotoolboxr:::.fd_edge_distance(fd)
  expect_true(any(abs(w - 10 * sqrt(2)) < 1e-9))
  expect_true(all(abs(w - 10) < 1e-9 | abs(w - 10 * sqrt(2)) < 1e-9))
  d <- terra::values(flowdistance(fd), mat = FALSE)
  expect_equal(d, ref_up_distance(fd), tolerance = 1e-12)
})

test_that("all directions agree with walking the flow paths", {
  fd <- rugged_fd()
  n <- prod(dim_cr(fd))
  expect_equal(terra::values(flowdistance(fd), mat = FALSE),
               ref_up_distance(fd), tolerance = 1e-12)

  set.seed(3)
  seeds <- sort(sample(n, 25))
  expect_equal(terra::values(flowdistance(fd, seeds), mat = FALSE),
               ref_up_distance(fd, seeds), tolerance = 1e-12)

  # Seeds supplied as a mask and as coordinates give the same result
  mask <- rep(FALSE, n)
  mask[seeds] <- TRUE
  mask <- mat2rast(matrix(mask, 30, 40, byrow = TRUE), cellsize = 30)
  expect_equal(terra::values(flowdistance(fd, mask), mat = FALSE),
               ref_up_distance(fd, seeds), tolerance = 1e-12)
  xy <- terra::xyFromCell(fd$raster, seeds)
  expect_equal(terra::values(flowdistance(fd, xy = xy), mat = FALSE),
               ref_up_distance(fd, seeds), tolerance = 1e-12)

  # Downstream distances are in single precision
  expect_equal(terra::values(flowdistance(fd, seeds, direction = "downstream"),
                             mat = FALSE),
               ref_seed_distance(fd, seeds, max), tolerance = 1e-6)
  expect_equal(terra::values(flowdistance(fd, seeds,
                                          direction = "mindownstream"),
                             mat = FALSE),
               ref_seed_distance(fd, seeds, min), tolerance = 1e-6)
  # Flow length from the ridges: the longest path from any cell
  expect_equal(terra::values(flowdistance(fd, direction = "maxdownstream"),
                             mat = FALSE),
               ref_seed_distance(fd, seq_len(n), max), tolerance = 1e-6)
})

test_that("a STREAMobj can be used as seeds", {
  data(srtm_bigtujunga30m_utm11, package = "topotoolboxr")
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem)
  s <- STREAMobj(fd, threshold = 1000)
  d <- terra::values(flowdistance(fd, s), mat = FALSE)
  expect_true(all(d[s$IXgrid] == 0))
  expect_equal(d, terra::values(flowdistance(fd, s$IXgrid), mat = FALSE))
  # Cells that drain into the network have a finite distance
  expect_true(mean(is.finite(d)) > 0.5)
  # Spot check against walking the flow path
  set.seed(1)
  cells <- sample(which(is.finite(d)), 40)
  r <- ref_down(fd)
  for (u in cells) {
    dist <- 0
    v <- u
    while (!(v %in% s$IXgrid)) {
      dist <- dist + r$step(v)
      v <- r$down[v]
    }
    expect_equal(d[u], dist, tolerance = 1e-9)
  }
})

test_that("wrong input gives clear errors", {
  fd <- FLOWobj(mat2rast(matrix(rep(7:1, each = 5), 5, 7)))
  expect_error(flowdistance(1), "FLOWobj")
  expect_error(flowdistance(fd, direction = "sideways"), "direction")
  expect_error(flowdistance(fd, direction = "mindownstream"), "requires seeds")
  expect_error(flowdistance(fd, 1, xy = cbind(1, 1)), "either")
  expect_error(flowdistance(fd, 100), "cell numbers")
  expect_error(flowdistance(fd, xy = cbind(100, 100)), "outside")
  expect_error(flowdistance(fd, xy = 1:3), "two columns")
})
