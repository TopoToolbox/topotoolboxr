# A straight stream of 61 nodes along the middle row of a 3 x 61 grid with a
# cell size of 10 m. It is 600 m long and flows from west to east.
straight_stream <- function(n = 61, cs = 10) {
  r <- terra::rast(nrows = 3, ncols = n, xmin = 0, xmax = n * cs, ymin = 0,
                   ymax = 3 * cs, crs = "EPSG:25833")
  s <- list(stream = as.integer(n + seq_len(n) - 1L),
            source = seq_len(n - 1L) - 1L,
            target = seq_len(n - 1L),
            raster = r,
            cellsize = cs)
  class(s) <- "STREAMobj"
  s
}

# Coordinates of the features as a list of two-column matrices
feature_coords <- function(v) {
  g <- terra::geom(v)
  lapply(split(seq_len(nrow(g)), g[, "geom"]),
         function(i) unname(g[i, c("x", "y")]))
}

d_diag <- 10 * sqrt(2)

test_that("the default mode returns one feature per reach of constant order", {
  s <- make_y_network()
  v <- STREAMobj2SpatVector(s)
  expect_s4_class(v, "SpatVector")
  expect_equal(terra::geomtype(v), "lines")
  expect_equal(terra::crs(v), terra::crs(s$raster))
  expect_equal(names(v), c("ID", "length", "streamorder", "tribtoID"))
  # The main stream first, then the two tributaries
  expect_equal(v$ID, 1:3)
  expect_equal(v$streamorder, c(2, 1, 1))
  expect_equal(v$tribtoID, c(0, 1, 1))
  expect_equal(v$length, c(20, d_diag, d_diag))
  xy <- feature_coords(v)
  expect_equal(xy[[1]], cbind(c(25, 25, 25), c(35, 25, 15))) # C, D, E
  expect_equal(xy[[2]], cbind(c(35, 25), c(45, 35))) # B to the confluence
  expect_equal(xy[[3]], cbind(c(15, 25), c(45, 35))) # A to the confluence
  expect_equal(sum(terra::perim(v)), sum(v$length), tolerance = 1e-6)
  expect_error(STREAMobj2SpatVector(1), "must be a STREAMobj")
  expect_error(STREAMobj2SpatVector(s, type = "nonsense"), "Invalid method")
})

test_that("the segments mode splits the network between confluences", {
  s <- make_y_network()
  v <- STREAMobj2SpatVector(s, seglength = 30)
  expect_equal(names(v), c("ID", "length"))
  expect_equal(nrow(v), 3)
  expect_equal(sort(v$length), sort(c(20, d_diag, d_diag)))
  expect_equal(sum(v$length), 20 + 2 * d_diag)
})

test_that("seglength subdivides reaches into features of about that length", {
  s <- straight_stream()
  v <- STREAMobj2SpatVector(s, seglength = 100)
  expect_equal(nrow(v), 6)
  expect_equal(v$length, c(110, 100, 100, 100, 100, 90))
  expect_equal(sum(v$length), 600)
  # The features are connected: each starts where the previous one ends
  xy <- feature_coords(v)
  for (i in 1:5) {
    expect_equal(xy[[i]][nrow(xy[[i]]), ], xy[[i + 1]][1, ])
  }
  # Lines run in flow direction, from west to east
  expect_true(all(vapply(xy, function(m) all(diff(m[, 1]) > 0), TRUE)))
  # The number of features is round(length / seglength)
  expect_equal(nrow(STREAMobj2SpatVector(s, seglength = 250)), 2)
  expect_equal(nrow(STREAMobj2SpatVector(s, seglength = 200)), 3)
  expect_equal(nrow(STREAMobj2SpatVector(s, seglength = 190)), 3)
  expect_equal(nrow(STREAMobj2SpatVector(s, seglength = 1000)), 1)
  expect_equal(nrow(STREAMobj2SpatVector(s, seglength = 30)), 20)
  # The default is max(longest distance / 20, 5 * cellsize)
  expect_equal(nrow(STREAMobj2SpatVector(s, attributes = list(a = 1))), 12)
})

test_that("seglength is validated", {
  s <- straight_stream()
  expect_error(STREAMobj2SpatVector(s, seglength = 20), "three times")
  expect_error(STREAMobj2SpatVector(s, seglength = "a"), "single number")
  expect_error(STREAMobj2SpatVector(s, seglength = c(100, 200)), "single")
  expect_error(STREAMobj2SpatVector(s, seglength = NA_real_), "single")
  expect_error(STREAMobj2SpatVector(s, seglength = Inf), "single")
})

test_that("attributes are aggregated without counting nodes twice", {
  s <- straight_stream()
  z <- 0:60 # the node number, increasing downstream
  v <- STREAMobj2SpatVector(
    s, seglength = 100,
    attributes = list(mean_z = z, max_z = list(z, "max"),
                      min_z = list(z, min), n = list(z, length),
                      first = list(z, function(x) x[1])))
  expect_equal(names(v), c("ID", "length", "mean_z", "max_z", "min_z", "n",
                           "first"))
  # Feature 1 has the nodes 0 to 11, and the last one belongs to feature 2
  expect_equal(v$mean_z[1:2], c(5, 15.5))
  expect_equal(v$max_z[1:2], c(10, 20))
  expect_equal(v$min_z[1:2], c(0, 11))
  expect_equal(v$first, c(0, 11, 21, 31, 41, 51))
  expect_equal(v$n, c(11, 10, 10, 10, 10, 9))
  expect_equal(sum(v$n), 60) # every edge of the network once

  # Grids and matrices that are aligned with the network
  r <- s$raster
  terra::values(r) <- rep(0:60, 3)
  expect_equal(STREAMobj2SpatVector(s, seglength = 100,
                                    attributes = list(a = r))$a, v$mean_z)
  m <- matrix(rep(0:60, each = 3), 3, 61)
  expect_equal(STREAMobj2SpatVector(s, seglength = 100,
                                    attributes = list(a = m))$a, v$mean_z)
  # Names are made valid and unique, also with the existing columns
  v2 <- STREAMobj2SpatVector(s, attributes = list(length = z, ID = z,
                                                  "a b" = z, "a b" = z))
  expect_equal(names(v2), c("ID", "length", "length.1", "ID.1", "a.b",
                            "a.b.1"))
})

test_that("attributes are validated", {
  s <- straight_stream()
  z <- 0:60
  expect_error(STREAMobj2SpatVector(s, attributes = list(z)), "named list")
  expect_error(STREAMobj2SpatVector(s, attributes = z), "named list")
  expect_error(STREAMobj2SpatVector(s, attributes = list(a = list(z, mean, 1))),
               "data, or a list of")
  expect_error(STREAMobj2SpatVector(s, attributes = list(a = list(z, 5))),
               "must be a function")
  expect_error(STREAMobj2SpatVector(s, attributes = list(a = list(z, "nofun"))),
               "nofun")
  expect_error(STREAMobj2SpatVector(s, attributes = list(a = letters[1:61])),
               "must be numeric")
  expect_error(STREAMobj2SpatVector(s, attributes = list(a = 1:5)),
               "one value per node")
  expect_error(STREAMobj2SpatVector(s, attributes = list(a = list(z, range))),
               "must return a single number")
  expect_error(STREAMobj2SpatVector(s, attributes = list(a = list(z, function(x) "a"))),
               "must return a single number")
})

test_that("ixsplit splits the network at the given locations", {
  s <- make_y_network()
  # Node D has the cell number 15
  v <- STREAMobj2SpatVector(s, ixsplit = 15)
  expect_equal(nrow(v), 4)
  expect_equal(sort(v$length), sort(c(10, 10, d_diag, d_diag)))
  # A grid mask works as well
  mask <- matrix(0, 5, 6)
  mask[3, 3] <- 1 # row 3, column 3: node D
  expect_equal(nrow(STREAMobj2SpatVector(s, ixsplit = mask)), 4)
  r <- s$raster
  terra::values(r) <- c(t(mask))
  expect_equal(nrow(STREAMobj2SpatVector(s, ixsplit = r)), 4)
  # Channel heads (cell 2), outlets (cell 21), confluences (cell 9) and cells
  # outside of the network are ignored
  expect_equal(nrow(STREAMobj2SpatVector(s, ixsplit = c(2, 21, 9, 1, 30))), 3)
  # A straight stream split in the middle (node 30 is in cell 61 + 31)
  st <- straight_stream()
  v <- STREAMobj2SpatVector(st, ixsplit = 61 + 31, seglength = 1000)
  expect_equal(v$length, c(300, 300))
  expect_error(STREAMobj2SpatVector(s, ixsplit = "a"), "cell numbers or a grid")
  expect_error(STREAMobj2SpatVector(s, ixsplit = NA_real_), "cell numbers")
  expect_error(STREAMobj2SpatVector(s, ixsplit = matrix(1, 6, 5)),
               "does not match")
})

test_that("the result can be projected and empty networks are handled", {
  s <- make_y_network()
  v <- STREAMobj2SpatVector(s, crs = "EPSG:4326")
  expect_true(terra::is.lonlat(v))
  expect_equal(nrow(v), 3)
  # Geometries are changed
  expect_false(isTRUE(all.equal(terra::geom(v)[, "x"],
                                terra::geom(STREAMobj2SpatVector(s))[, "x"])))
  e <- subgraph(s, rep(FALSE, 5))
  expect_s4_class(STREAMobj2SpatVector(e), "SpatVector")
  expect_equal(nrow(STREAMobj2SpatVector(e)), 0)
  expect_equal(nrow(STREAMobj2SpatVector(e, seglength = 30)), 0)
})

# Port of the algorithm of STREAMobj2mapstruct(S) of the MATLAB version of
# TopoToolbox (the default mode), as an independent reference. It loops over
# the edges from the outlets to the channel heads.
matlab_default <- function(s, ord) {
  m <- length(s$source)
  chn <- integer(length(s$stream))
  chc <- 1L
  nodes <- list()
  sorder <- numeric(0)
  tribto <- integer(0)
  for (r in m:1) {
    ix <- s$source[r] + 1L
    ixc <- s$target[r] + 1L
    if (chn[ixc] == 0L) {
      chn[ixc] <- chc
      nodes[[chc]] <- ixc
      sorder[chc] <- ord[ixc]
      tribto[chc] <- 0L
      chc <- chc + 1L
    }
    if (ord[ixc] == ord[ix]) {
      chn[ix] <- chn[ixc]
      nodes[[chn[ix]]] <- c(nodes[[chn[ix]]], ix)
    } else {
      chn[ix] <- chc
      nodes[[chc]] <- c(ixc, ix)
      sorder[chc] <- ord[ix]
      tribto[chc] <- chn[ixc]
      chc <- chc + 1L
    }
  }
  list(nodes = lapply(nodes, rev), streamorder = sorder, tribto = tribto)
}

test_that("the default mode reproduces the algorithm of the MATLAB version", {
  data(srtm_bigtujunga30m_utm11)
  DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
  S <- STREAMobj(FLOWobj(DEM), threshold = 1000)

  for (type in c("strahler", "shreve")) {
    ord <- streamorder(S, type)
    ref <- matlab_default(S, ord)
    v <- STREAMobj2SpatVector(S, type = type)
    xy <- node_coordinates(S)
    key <- function(nodes) paste(xy[nodes, 1], xy[nodes, 2], collapse = ";")

    # The reference also creates chains of a single node where two streams of
    # equal order join exactly at an outlet. These are not lines.
    is_line <- lengths(ref$nodes) >= 2
    ref_key <- vapply(ref$nodes, key, "")
    expect_equal(nrow(v), sum(is_line))

    my_xy <- feature_coords(v)
    my_key <- vapply(my_xy, function(m) paste(m[, 1], m[, 2], collapse = ";"), "")
    expect_true(setequal(my_key, ref_key[is_line]))

    # Same order, same tributary relation (as the key of the receiving stream)
    ref_to <- ifelse(ref$tribto > 0 & is_line[pmax(ref$tribto, 1)],
                     ref_key[pmax(ref$tribto, 1)], "")
    my_to <- ifelse(v$tribtoID > 0, my_key[pmax(v$tribtoID, 1)], "")
    expect_true(identical(unname(setNames(v$streamorder, my_key)[ref_key[is_line]]),
                          ref$streamorder[is_line]))
    expect_true(identical(unname(setNames(my_to, my_key)[ref_key[is_line]]),
                          unname(ref_to[is_line])))
    # The numbering agrees where it is defined: the reference gives numbers
    # to the chains of a single node, too, which are not features
    if (all(is_line)) {
      expect_true(identical(unname(my_key), unname(ref_key)))
      expect_true(identical(as.integer(v$tribtoID), as.integer(ref$tribto)))
    }
  }
})

test_that("the features partition the network on a real DEM", {
  data(srtm_bigtujunga30m_utm11)
  DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
  FD <- FLOWobj(DEM)
  S <- STREAMobj(FD, threshold = 1000)
  m <- length(S$source)
  total <- sum(node_to_node_distance(S))
  heads <- sum(streampoi(S, "channelheads"))
  deg_in <- table(factor(S$target, levels = seq_along(S$stream) - 1L))
  has_edge <- (seq_along(S$stream) - 1L) %in% S$source
  confluences_with_edge <- sum(deg_in > 1 & has_edge)

  # Default mode
  v <- STREAMobj2SpatVector(S)
  expect_equal(sum(v$length), total, tolerance = 1e-9)
  expect_equal(nrow(terra::geom(v)), m + nrow(v)) # one vertex more than edges
  ord <- streamorder(S)
  expect_true(all(v$streamorder %in% ord))
  receiving <- v$tribtoID > 0
  expect_true(all(v$streamorder[receiving] <
                    v$streamorder[v$tribtoID[receiving]]))
  expect_equal(max(v$streamorder), max(ord))

  # Reaches between channel heads, confluences and outlets
  links <- STREAMobj2SpatVector(S, seglength = 1e9)
  expect_equal(nrow(links), heads + confluences_with_edge)
  expect_equal(sum(links$length), total, tolerance = 1e-9)
  expect_equal(nrow(terra::geom(links)), m + nrow(links))

  # Subdivision: the number of features follows the length of the reaches
  v <- STREAMobj2SpatVector(S, seglength = 1000)
  expect_equal(nrow(v), sum(pmax(round(links$length / 1000), 1)))
  expect_equal(sum(v$length), total, tolerance = 1e-9)
  expect_true(all(lengths(feature_coords(v)) >= 4)) # two vertices at least
  expect_true(mean(v$length) > 600 && mean(v$length) < 1200)

  # Attributes: every node with an outgoing edge is aggregated exactly once
  z <- terra::values(DEM, mat = FALSE)[S$stream + 1L]
  v <- STREAMobj2SpatVector(
    S, seglength = 1000,
    attributes = list(z = list(z, sum), n = list(z, length),
                      zmax = list(DEM, max)))
  expect_equal(sum(v$z), sum(z[unique(S$source + 1L)]))
  expect_equal(sum(v$n), m)
  expect_true(all(v$zmax >= v$z / v$n))

  # Splitting at the outlets of the ... confluences adds no features, at
  # other nodes it does
  at_confluence <- S$stream[deg_in > 1] + 1L
  expect_equal(nrow(STREAMobj2SpatVector(S, seglength = 1e9,
                                         ixsplit = at_confluence)),
               nrow(links))
  mid <- S$stream[unique(S$source + 1L)][c(100, 2000)] + 1L
  expect_gte(nrow(STREAMobj2SpatVector(S, seglength = 1e9, ixsplit = mid)),
             nrow(links) + 1)
})
