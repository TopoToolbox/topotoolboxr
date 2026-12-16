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
  # Cell 1 is upstream of cell 7, which is in the same row
  expect_error(drainagebasins(fd, c(7, 1)), "must not be nested")
  expect_error(drainagebasins(fd, c(1, 7)), "must not be nested")
  # Outlets in different rows are not nested
  expect_no_error(drainagebasins(fd, c(1, 14)))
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

  seeds <- seq(1, n, by = 5003)
  l <- rep(FALSE, n)
  l[seeds] <- TRUE
  loc <- DEM
  terra::values(loc) <- l
  expect_length(seeds, 154)
  expect_equal(sum(terra::values(dependencemap(FD, loc), mat = FALSE)), 32230)
  expect_equal(sum(terra::values(influencemap(FD, loc), mat = FALSE)), 11576)
})
