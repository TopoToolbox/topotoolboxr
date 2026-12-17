# A plane that dips towards the east: water flows along the rows and leaves
# the grid in the right column. Cell numbers count along the rows.
plane <- function() {
  FLOWobj(mat2rast(matrix(rep(7:1, each = 5), 5, 7)))
}

# Independent reference: follow the flow path of every cell downstream by
# repeatedly jumping to the downstream cell
terminal_cells <- function(fd) {
  n <- prod(dim_cr(fd))
  term <- seq_len(n)
  term[fd$source + 1L] <- fd$target + 1L
  repeat {
    nxt <- term[term]
    if (identical(nxt, term)) break
    term <- nxt
  }
  term
}

# Cells whose flow path passes through at least one of the given cells
path_passes <- function(fd, cells) {
  n <- prod(dim_cr(fd))
  down <- rep(NA_integer_, n)
  down[fd$source + 1L] <- fd$target + 1L
  hit <- logical(n)
  hit[cells] <- TRUE
  # Walk the path of every cell
  vapply(seq_len(n), function(start) {
    u <- start
    repeat {
      if (hit[u]) return(TRUE)
      if (is.na(down[u])) return(FALSE)
      u <- down[u]
    }
  }, logical(1))
}

test_that("getoutlets finds the cells where flow leaves the grid", {
  fd <- plane()
  expect_equal(getoutlets(fd), c(7, 14, 21, 28, 35))
  # An independent definition: cells with incoming but without outgoing edges
  expect_equal(getoutlets(fd), sort(setdiff(fd$target + 1L, fd$source + 1L)))
  expect_error(getoutlets(1), "must be a FLOWobj")
})

test_that("drainagebasins labels the cells that drain to each outlet", {
  fd <- plane()
  basins <- drainagebasins(fd)
  expect_s4_class(basins, "SpatRaster")
  expect_equal(dim(basins), dim(fd$raster))
  expect_equal(terra::as.matrix(basins, wide = TRUE),
               matrix(rep(1:5, 7), 5, 7), ignore_attr = TRUE)

  # A subset of the outlets: other cells stay 0, labels follow the order given
  sub <- drainagebasins(fd, outlets = c(28, 14))
  expect_equal(terra::as.matrix(sub, wide = TRUE),
               matrix(rep(c(0, 2, 0, 1, 0), 7), 5, 7), ignore_attr = TRUE)

  # Outlets as a grid are labeled in ascending cell order
  mask <- matrix(0, 5, 7)
  mask[c(2, 4), 7] <- 1
  expect_equal(terra::values(drainagebasins(fd, mask), mat = FALSE),
               terra::values(drainagebasins(fd, c(14, 28)), mat = FALSE))
  mask_r <- fd$raster
  terra::values(mask_r) <- c(t(mask))
  expect_equal(terra::values(drainagebasins(fd, mask_r), mat = FALSE),
               terra::values(drainagebasins(fd, c(14, 28)), mat = FALSE))
  expect_equal(terra::values(drainagebasins(fd, mask_r > 0), mat = FALSE),
               terra::values(drainagebasins(fd, c(14, 28)), mat = FALSE))

  # No outlets: nothing is labeled
  expect_true(all(terra::values(drainagebasins(fd, numeric(0))) == 0))
})

test_that("drainagebasins validates the outlets", {
  fd <- plane()
  expect_error(drainagebasins(1), "must be a FLOWobj")
  expect_error(drainagebasins(fd, c(7, 7)), "must be unique")
  expect_error(drainagebasins(fd, 36), "between 1 and 35")
  expect_error(drainagebasins(fd, 0), "between 1 and 35")
  expect_error(drainagebasins(fd, 2.5), "between 1 and 35")
  expect_error(drainagebasins(fd, NA_real_), "between 1 and 35")
  expect_error(drainagebasins(fd, "a"), "between 1 and 35")
  expect_error(drainagebasins(fd, matrix(1, 7, 5)), "does not match")
  expect_error(drainagebasins(fd, xy = cbind(0.5, 4.5), outlets = 7),
               "either 'outlets' or 'xy'")
})

test_that("outlets can be nested: the outlet that is passed first wins", {
  fd <- plane()
  # Cell 1 is upstream of cell 7, which is in the same row
  m <- terra::as.matrix(drainagebasins(fd, c(7, 1)), wide = TRUE)
  expect_equal(m[1, ], c(2, 1, 1, 1, 1, 1, 1), ignore_attr = TRUE)
  expect_true(all(m[-1, ] == 0))
  # The labels follow the order of the outlets
  m <- terra::as.matrix(drainagebasins(fd, c(1, 7)), wide = TRUE)
  expect_equal(m[1, ], c(1, 2, 2, 2, 2, 2, 2), ignore_attr = TRUE)
})

test_that("drainagebasins takes the outlets of a STREAMobj", {
  fd <- plane()
  # A stream along row 3
  mask <- matrix(FALSE, 5, 7)
  mask[3, ] <- TRUE
  s <- STREAMobj(fd, stream_pixels = mask)
  expect_equal(s$IXgrid, 15:21)
  expected <- matrix(0, 5, 7)
  expected[3, ] <- 1
  expect_equal(terra::as.matrix(drainagebasins(fd, s), wide = TRUE), expected,
               ignore_attr = TRUE)
  # All nodes have the order 1, so the same stream is found for order 1,
  # and no stream of order 2 exists
  expect_equal(terra::values(drainagebasins(fd, s, order = 1), mat = FALSE),
               c(t(expected)))
  expect_true(all(terra::values(drainagebasins(fd, s, order = 2)) == 0))
  # A network that was derived from another grid
  fd2 <- FLOWobj(mat2rast(matrix(rep(7:1, each = 6), 6, 7)))
  expect_error(drainagebasins(fd2, s), "not aligned")
})

test_that("drainagebasins takes coordinates and stream orders", {
  fd <- plane()
  # The center of the cell in row 3 and column 4 is (3.5, 2.5)
  xy <- cbind(3.5, 2.5)
  ref <- drainagebasins(fd, 18)
  expect_equal(terra::values(drainagebasins(fd, xy = xy), mat = FALSE),
               terra::values(ref, mat = FALSE))
  expect_equal(terra::values(drainagebasins(fd, xy = data.frame(x = 3.5,
                                                                y = 2.5)),
                             mat = FALSE),
               terra::values(ref, mat = FALSE))
  m <- terra::as.matrix(ref, wide = TRUE)
  expect_equal(m[3, ], c(1, 1, 1, 1, 0, 0, 0), ignore_attr = TRUE)
  expect_error(drainagebasins(fd, xy = cbind(100, 100)), "outside of the grid")
  expect_error(drainagebasins(fd, xy = 1:3), "two columns")

  # A grid of stream orders: order 1 in row 3, column 1 to 3, and order 2 in
  # the rest of the row
  so <- matrix(NA, 5, 7)
  so[3, ] <- c(1, 1, 1, 2, 2, 2, 2)
  b1 <- terra::as.matrix(drainagebasins(fd, so, order = 1), wide = TRUE)
  # Cell (3, 3) has the order 1 and its downstream neighbor has the order 2
  expect_equal(b1[3, ], c(1, 1, 1, 0, 0, 0, 0), ignore_attr = TRUE)
  expect_equal(sum(b1[-3, ]), 0)
  # The stream of order 2 ends at the edge of the grid: no outlet
  expect_true(all(terra::values(drainagebasins(fd, so, order = 2)) == 0))

  expect_error(drainagebasins(fd, 7, order = 1), "requires")
  expect_error(drainagebasins(fd, order = 1), "requires")
  expect_error(drainagebasins(fd, so, order = 0), "positive integer")
  expect_error(drainagebasins(fd, so, order = 1.5), "positive integer")
  expect_error(drainagebasins(fd, so, order = c(1, 2)), "positive integer")
})

test_that("dependencemap and influencemap follow the flow paths", {
  fd <- plane()
  loc <- matrix(FALSE, 5, 7)
  loc[3, 4] <- TRUE
  dep <- terra::as.matrix(dependencemap(fd, loc), wide = TRUE)
  inf <- terra::as.matrix(influencemap(fd, loc), wide = TRUE)
  expected_dep <- matrix(FALSE, 5, 7)
  expected_dep[3, 1:4] <- TRUE # row 3, from the divide to the location
  expected_inf <- matrix(FALSE, 5, 7)
  expected_inf[3, 4:7] <- TRUE # row 3, from the location to the outlet
  expect_equal(dep, expected_dep, ignore_attr = TRUE)
  expect_equal(inf, expected_inf, ignore_attr = TRUE)
  expect_true(terra::is.bool(dependencemap(fd, loc)))

  # Grids, numeric masks and missing values
  loc_r <- fd$raster
  terra::values(loc_r) <- c(t(loc))
  expect_equal(terra::values(dependencemap(fd, loc_r), mat = FALSE),
               c(t(expected_dep)))
  num <- matrix(0, 5, 7)
  num[3, 4] <- 7
  expect_equal(terra::values(influencemap(fd, num), mat = FALSE),
               c(t(expected_inf)))
  na <- matrix(NA, 5, 7)
  na[3, 4] <- 1
  expect_equal(terra::values(influencemap(fd, na), mat = FALSE),
               c(t(expected_inf)))
  # Nothing in, nothing out
  expect_false(any(terra::values(dependencemap(fd, matrix(0, 5, 7)))))
  expect_error(dependencemap(fd, 1:3), "must be a SpatRaster or a matrix")
  expect_error(influencemap(fd, matrix(1, 7, 5)), "does not match")
  expect_error(influencemap(1, loc), "must be a FLOWobj")
})

test_that("results agree with following the flow paths on a rugged DEM", {
  set.seed(42)
  # A noisy surface that dips to the south east, with pits and ridges
  z <- outer(1:40, 1:60, function(i, j) 0.5 * i + 0.3 * j) +
    matrix(runif(2400, 0, 8), 40, 60)
  fd <- FLOWobj(mat2rast(z))
  n <- prod(dim_cr(fd))
  term <- terminal_cells(fd)

  # Drainage basins: every cell has the label of the outlet that it drains to
  outlets <- getoutlets(fd)
  expect_true(length(outlets) > 5)
  basins <- terra::values(drainagebasins(fd), mat = FALSE)
  has_outlet <- term %in% outlets
  expect_equal(basins[has_outlet], match(term[has_outlet], outlets))
  expect_true(all(basins[!has_outlet] == 0))
  expect_equal(max(basins), length(outlets))

  # A subset of the outlets
  pick <- sample(outlets, 4)
  sub <- terra::values(drainagebasins(fd, pick), mat = FALSE)
  expect_equal(sub, match(term, pick, nomatch = 0))

  # Nested outlets: the label of the first outlet on the flow path
  seeds <- sample(n, 25)
  down <- rep(NA_integer_, n)
  down[fd$source + 1L] <- fd$target + 1L
  first_seed <- vapply(seq_len(n), function(start) {
    u <- start
    repeat {
      k <- match(u, seeds)
      if (!is.na(k)) return(k)
      if (is.na(down[u])) return(0L)
      u <- down[u]
    }
  }, integer(1))
  expect_equal(terra::values(drainagebasins(fd, seeds), mat = FALSE),
               first_seed)

  # Dependence and influence maps for random locations
  cells <- sample(n, 12)
  l <- rep(FALSE, n)
  l[cells] <- TRUE
  loc <- fd$raster
  terra::values(loc) <- l
  expect_equal(terra::values(dependencemap(fd, loc), mat = FALSE),
               path_passes(fd, cells))
  # Influence: cells that lie on the path of a location
  down <- rep(NA_integer_, n)
  down[fd$source + 1L] <- fd$target + 1L
  on_path <- logical(n)
  for (u in cells) {
    while (!is.na(u) && !on_path[u]) {
      on_path[u] <- TRUE
      u <- down[u]
    }
  }
  expect_equal(terra::values(influencemap(fd, loc), mat = FALSE), on_path)
})

# Cross-validated against pytopotoolbox on the Big Tujunga DEM
test_that("flow maps reproduce pytopotoolbox on a real DEM", {
  data(srtm_bigtujunga30m_utm11)
  DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
  FD <- FLOWobj(DEM)
  n <- prod(dim_cr(FD))

  outlets <- getoutlets(FD)
  expect_length(outlets, 228)
  expect_equal(outlets[1:5], c(32, 33, 38, 54, 55))

  basins <- terra::values(drainagebasins(FD), mat = FALSE)
  expect_equal(max(basins), 228)
  expect_equal(sum(basins == 0), 2)
  sizes <- tabulate(basins[basins > 0])
  expect_equal(max(sizes), 359962)
  expect_equal(sum(sizes), 769669)
  # The largest basin belongs to the outlet with the largest upslope area
  A <- terra::values(flowacc(FD), mat = FALSE)
  expect_equal(max(sizes), max(A))

  first10 <- terra::values(drainagebasins(FD, outlets[1:10]), mat = FALSE)
  expect_equal(sum(first10 > 0), 7631)
  expect_equal(sort(unique(first10[first10 > 0])), 1:10)

  # The outlets of a stream network: the basins of its 32 outlets
  S <- STREAMobj(FD, threshold = 1000)
  of_s <- drainagebasins(FD, S)
  lab <- terra::values(of_s, mat = FALSE)
  expect_equal(max(lab), 32)
  expect_equal(sum(lab > 0), sum(A[streampoi(S, "outlets", "ix")]))
  expect_equal(lab, terra::values(drainagebasins(
    FD, streampoi(S, "outlets", "ix")), mat = FALSE))

  # First-order streams, checked with an independent definition of their
  # outlets: nodes of order 1 that receive an edge from a node of order 1, but
  # do not pass one on
  ord <- streamorder(S)
  of_order <- ord == 1
  from <- S$source + 1L
  to <- S$target + 1L
  within <- of_order[from] & of_order[to]
  receives <- tabulate(to[within], length(ord)) > 0
  passes <- tabulate(from[within], length(ord)) > 0
  seeds1 <- S$IXgrid[of_order & receives & !passes]
  b1 <- terra::values(drainagebasins(FD, S, order = 1), mat = FALSE)
  expect_equal(max(b1), length(seeds1))
  expect_equal(b1[seeds1], seq_along(seeds1))
  expect_equal(b1, terra::values(drainagebasins(FD, seeds1), mat = FALSE))

  seeds <- seq(1, n, by = 5003)
  l <- rep(FALSE, n)
  l[seeds] <- TRUE
  loc <- DEM
  terra::values(loc) <- l
  expect_length(seeds, 154)
  expect_equal(sum(terra::values(dependencemap(FD, loc), mat = FALSE)), 32230)
  expect_equal(sum(terra::values(influencemap(FD, loc), mat = FALSE)), 11576)
})
