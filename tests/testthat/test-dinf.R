# D-infinity flow routing (Tarboton, 1997)

# A 7 x 7 plane z = 100 - (col + b * row). Rows count downwards, so the plane
# dips towards the east and, with b > 0, towards the south.
dinf_plane <- function(b, n = 7) {
  z <- outer(seq_len(n), seq_len(n), function(r, c) 100 - (c + b * r))
  mat2rast(z, 10)
}

# Edges (target cell offset and fraction) leaving a cell, sorted by offset
out_edges <- function(fd, cell) {
  e <- which(fd$source + 1L == cell)
  o <- order(fd$target[e])
  data.frame(offset = fd$target[e][o] + 1L - cell, fraction = fd$fraction[e][o])
}

# Independent reference: Tarboton's flow direction of an interior cell in
# plain R. Returns a named vector of fractions, names are the cell offsets.
tarboton <- function(z, r, c, ncol) {
  # Neighbours counter-clockwise from east as (dx, dy) with y pointing north
  nb <- rbind(c(1, 0), c(1, 1), c(0, 1), c(-1, 1), c(-1, 0), c(-1, -1),
              c(0, -1), c(1, -1))
  zc <- z[r, c]
  zn <- apply(nb, 1, function(v) z[r - v[2], c + v[1]])
  best <- 0
  res <- c()
  for (k in 0:7) {
    i1 <- k + 1
    i2 <- (k + 1) %% 8 + 1
    v1 <- nb[i1, ]
    v2 <- nb[i2, ]
    # Plane through the centre and the two neighbours: g . v = z_n - z_c
    A <- rbind(v1, v2)
    g <- solve(A, c(zn[i1] - zc, zn[i2] - zc))
    desc <- -g
    ab <- solve(t(A), desc) # desc = a * v1 + b * v2
    if (all(ab >= 0)) {
      slope <- sqrt(sum(g^2))
      ang <- acos(sum(v1 * desc) / (sqrt(sum(v1^2)) * sqrt(sum(desc^2))))
      frac2 <- ang / (pi / 4)
      f <- c(1 - frac2, frac2)
    } else if (ab[2] < 0) {
      slope <- (zc - zn[i1]) / sqrt(sum(v1^2))
      f <- c(1, 0)
    } else {
      slope <- (zc - zn[i2]) / sqrt(sum(v2^2))
      f <- c(0, 1)
    }
    if (slope > best + 1e-9) {
      best <- slope
      off <- function(v) -v[2] * ncol + v[1]
      res <- c(f[1], f[2])
      names(res) <- c(off(v1), off(v2))
    }
  }
  res <- res[res > 1e-6]
  res[order(as.integer(names(res)))]
}

# Accumulation computed from the edge list only: Kahn's algorithm
reference_acc <- function(fd) {
  n <- terra::ncell(fd$raster)
  acc <- rep(1, n)
  indeg <- tabulate(fd$target + 1L, nbins = n)
  queue <- which(indeg == 0L)
  while (length(queue)) {
    u <- queue[1]
    queue <- queue[-1]
    e <- which(fd$source + 1L == u)
    for (k in e) {
      v <- fd$target[k] + 1L
      acc[v] <- acc[v] + acc[u] * fd$fraction[k]
      indeg[v] <- indeg[v] - 1L
      if (indeg[v] == 0L) queue <- c(queue, v)
    }
  }
  acc
}

test_that("D-infinity splits the flow of a plane between two neighbours", {
  # East
  fd <- FLOWobj(dinf_plane(0), method = "dinf")
  expect_equal(fd$type, "dinf")
  e <- out_edges(fd, terra::cellFromRowCol(fd$raster, 4, 4))
  expect_equal(e$offset, 1L)
  expect_equal(e$fraction, 1, tolerance = 1e-6)

  # 22.5 degrees south of east: half to the east, half to the south-east.
  # The south-east neighbour is 7 + 1 cells away in the row-major numbering.
  fd <- FLOWobj(dinf_plane(tan(pi / 8)), method = "dinf")
  e <- out_edges(fd, terra::cellFromRowCol(fd$raster, 4, 4))
  expect_equal(e$offset, c(1L, 8L))
  expect_equal(e$fraction, c(0.5, 0.5), tolerance = 1e-5)

  # 11.31 degrees (b = 0.2): (45 - 11.31) / 45 to the east, the rest to the
  # south-east
  fd <- FLOWobj(dinf_plane(0.2), method = "dinf")
  e <- out_edges(fd, terra::cellFromRowCol(fd$raster, 4, 4))
  expect_equal(e$offset, c(1L, 8L))
  theta <- atan(0.2) * 180 / pi
  expect_equal(e$fraction, c((45 - theta) / 45, theta / 45), tolerance = 1e-4)

  # 45 degrees: all to the south-east
  fd <- FLOWobj(dinf_plane(1), method = "dinf")
  e <- out_edges(fd, terra::cellFromRowCol(fd$raster, 4, 4))
  expect_equal(e$offset, 8L)
  expect_equal(e$fraction, 1, tolerance = 1e-6)
})

test_that("D-infinity directions agree with an independent implementation", {
  n <- 25
  z <- outer(seq_len(n), seq_len(n), function(r, c) {
    200 - 5 * c - 4 * r + 1.5 * sin(c / 3) * cos(r / 4)
  })
  fd <- FLOWobj(mat2rast(z, 30), method = "dinf")
  checked <- 0
  for (r in 2:(n - 1)) {
    for (c in 2:(n - 1)) {
      cell <- (r - 1) * n + c
      ref <- tarboton(z, r, c, n)
      got <- out_edges(fd, cell)
      expect_equal(got$offset, as.integer(names(ref)), info = paste(r, c))
      expect_equal(got$fraction, unname(ref), tolerance = 1e-4,
                   info = paste(r, c))
      checked <- checked + 1
    }
  }
  expect_equal(checked, (n - 2)^2)
})

test_that("edge lists are sorted, fractions sum to one and flow is conserved", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  fd <- FLOWobj(dem, method = "dinf")
  n <- prod(dim_cr(fd))
  ne <- length(fd$source)
  expect_equal(length(fd$fraction), ne)
  expect_true(all(fd$fraction > 0 & fd$fraction <= 1))

  # The fractions of the edges leaving a cell sum to one
  sums <- tapply(fd$fraction, fd$source, sum)
  expect_equal(as.vector(sums), rep(1, length(sums)), tolerance = 1e-5)

  # All edges join neighbouring cells and none leaves the grid
  nc <- terra::ncol(dem)
  du <- abs((fd$source %% nc) - (fd$target %% nc))
  dv <- abs((fd$source %/% nc) - (fd$target %/% nc))
  expect_true(all(du <= 1 & dv <= 1 & (du + dv) > 0))

  # Topological order: no edge starts at a cell that already received its
  # last incoming edge
  last_in <- tapply(seq_len(ne), fd$target, max)
  first_out <- tapply(seq_len(ne), fd$source, min)
  both <- intersect(names(last_in), names(first_out))
  expect_true(all(last_in[both] < first_out[both]))

  # Each cell is in the node list once
  expect_equal(sort(terra::values(fd$stream, mat = FALSE)), 0:(n - 1))

  # Conservation: the flow accumulated in the outlets is the number of cells
  fa <- terra::values(flowacc(fd), mat = FALSE)
  outlets <- getoutlets(fd)
  no_out <- setdiff(seq_len(n), fd$source + 1L)
  expect_equal(sum(fa[no_out]), n, tolerance = 1e-4)
  expect_true(all(outlets %in% no_out))
})

test_that("flowacc of a D-infinity FLOWobj uses the flow fractions", {
  # Plane at 22.5 degrees. Every cell passes half of its flow to the east and
  # half to the south-east, so the accumulation is easy to derive by hand in
  # cells away from the borders.
  fd <- FLOWobj(dinf_plane(tan(pi / 8)), method = "dinf")
  fa <- terra::values(flowacc(fd), mat = FALSE)
  at <- function(r, c) fa[(r - 1) * 7 + c]
  expect_equal(at(1, 1), 1)
  expect_equal(at(1, 2), 1 + 0.5, tolerance = 1e-5)
  expect_equal(at(1, 3), 1 + 0.5 * 1.5, tolerance = 1e-5)
  # (2, 2) gets half of (1, 1) from the north-west and half of (2, 1)
  expect_equal(at(2, 2), 1 + 0.5 * 1 + 0.5 * 1, tolerance = 1e-5)
  # (2, 3) gets half of (1, 2) (accumulation 1.5) and half of (2, 2)
  expect_equal(at(2, 3), 1 + 0.5 * 1.5 + 0.5 * 2, tolerance = 1e-5)

  # Agreement with an independent accumulation over the edge list
  expect_equal(fa, reference_acc(fd), tolerance = 1e-4)

  # Weights
  w <- matrix(runif(49), 7, 7)
  fw <- terra::values(flowacc(fd, w), mat = FALSE)
  expect_equal(sum(fw[setdiff(1:49, fd$source + 1L)]), sum(w), tolerance = 1e-4)
})

test_that("D-infinity routes flow across flats and conserves it", {
  # A plateau at 50 in the middle that is bounded by a sill in the east
  z <- matrix(0, 9, 9)
  for (c in 1:9) z[, c] <- 60 - 2 * c
  z[3:7, 3:7] <- 50
  fd <- FLOWobj(mat2rast(z, 10), method = "dinf")
  n <- 81
  fa <- terra::values(flowacc(fd), mat = FALSE)
  expect_false(anyNA(fa))
  no_out <- setdiff(seq_len(n), fd$source + 1L)
  expect_equal(sum(fa[no_out]), n, tolerance = 1e-4)
  # Every plateau cell passes on its flow
  plateau <- as.vector(t(outer(3:7, 3:7, function(r, c) (r - 1) * 9 + c)))
  expect_true(all(plateau %in% (fd$source + 1L)))
})

test_that("missing values carry no flow", {
  z <- outer(1:8, 1:8, function(r, c) 100 - 3 * c - r)
  z[4, 4] <- NA
  fd <- FLOWobj(mat2rast(z, 10), method = "dinf")
  na_cell <- (4 - 1) * 8 + 4
  expect_false(na_cell %in% (fd$source + 1L))
  expect_false(na_cell %in% (fd$target + 1L))
  fa <- terra::values(flowacc(fd), mat = FALSE)
  no_out <- setdiff(setdiff(1:64, na_cell), fd$source + 1L)
  expect_equal(sum(fa[no_out]), 63, tolerance = 1e-4)
})

test_that("dependencemap and influencemap take a D-infinity FLOWobj", {
  fd <- FLOWobj(dinf_plane(tan(pi / 8)), method = "dinf")
  loc <- fd$raster
  terra::values(loc) <- 0
  terra::values(loc)[(4 - 1) * 7 + 4] <- 1

  # Flow of cell (4, 4) reaches (r, c) with c >= 4 and 4 <= r <= c
  infl <- terra::values(influencemap(fd, loc), mat = FALSE)
  expect_equal(sum(infl), 10)
  want <- logical(49)
  for (c in 4:7) for (r in 4:c) want[(r - 1) * 7 + c] <- TRUE
  expect_equal(infl, want)

  # Cell (6, 6) receives flow from (r, c) with c <= r <= 6
  loc2 <- fd$raster
  terra::values(loc2) <- 0
  terra::values(loc2)[(6 - 1) * 7 + 6] <- 1
  dep <- terra::values(dependencemap(fd, loc2), mat = FALSE)
  want <- logical(49)
  for (c in 1:6) for (r in c:6) want[(r - 1) * 7 + c] <- TRUE
  expect_equal(dep, want)

  # A D8 network of the same plane only has one downstream path
  fd8 <- FLOWobj(dinf_plane(tan(pi / 8)))
  expect_lt(sum(terra::values(influencemap(fd8, loc), mat = FALSE)), 10)
})

test_that("dependence and influence maps match a reachability reference", {
  n <- 20
  z <- outer(seq_len(n), seq_len(n), function(r, c) {
    100 - 2 * c - 3 * r + 2 * sin(c / 2) * cos(r / 3)
  })
  fd <- FLOWobj(mat2rast(z, 10), method = "dinf")
  reach <- function(from, src, dst) {
    seen <- logical(n * n)
    seen[from] <- TRUE
    repeat {
      new <- unique(dst[seen[src] & !seen[dst]])
      if (!length(new)) break
      seen[new] <- TRUE
    }
    seen
  }
  loc <- fd$raster
  terra::values(loc) <- 0
  cell <- (10 - 1) * n + 8
  terra::values(loc)[cell] <- 1
  expect_equal(terra::values(influencemap(fd, loc), mat = FALSE),
               reach(cell, fd$source + 1L, fd$target + 1L))
  expect_equal(terra::values(dependencemap(fd, loc), mat = FALSE),
               reach(cell, fd$target + 1L, fd$source + 1L))
})

test_that("functions that need one receiver per cell refuse D-infinity", {
  dem <- dinf_plane(0.3)
  fd <- FLOWobj(dem, method = "dinf")
  fd8 <- FLOWobj(dem)
  expect_equal(fd8$type, "d8")
  expect_error(STREAMobj(fd, threshold = 2), "D-infinity")
  expect_error(drainagebasins(fd), "D-infinity")
  expect_error(flowdistance(fd, seeds = dem), "D-infinity")
  s <- STREAMobj(fd8, threshold = 2)
  expect_error(snap2stream(s, matrix(c(30, 30), 1), alongflow = fd),
               "D-infinity")
})

test_that("FLOWobj rejects unknown methods", {
  expect_error(FLOWobj(dinf_plane(0), method = "mfd"), "should be one of")
})
