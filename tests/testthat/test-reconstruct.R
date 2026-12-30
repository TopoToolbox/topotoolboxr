# Reconstruction by repeated geodesic dilation until nothing changes. This is
# the definition of the operation and independent of the C implementation.
dilate8 <- function(m) {
  nr <- nrow(m)
  nc <- ncol(m)
  p <- matrix(-Inf, nr + 2, nc + 2)
  p[2:(nr + 1), 2:(nc + 1)] <- m
  out <- m
  for (di in -1:1) for (dj in -1:1) {
    out <- pmax(out, p[(2:(nr + 1)) + di, (2:(nc + 1)) + dj])
  }
  out
}

reconstruct_ref <- function(marker, mask) {
  r <- pmin(marker, mask)
  repeat {
    r2 <- pmin(dilate8(r), mask)
    if (isTRUE(all(r2 == r))) break
    r <- r2
  }
  r
}

# With missing values: cells that are missing in the mask are barriers (and
# missing in the result), cells that are missing in the marker start nothing
reconstruct_ref_na <- function(marker, mask) {
  gap <- is.na(mask)
  mk <- marker
  mk[is.na(mk)] <- -Inf
  ms <- mask
  ms[gap] <- -Inf
  r <- reconstruct_ref(mk, ms)
  r[gap] <- NA
  r
}

as_mat <- function(r) {
  matrix(terra::values(r, mat = FALSE), nrow = terra::nrow(r), byrow = TRUE)
}

test_that("a one-dimensional example", {
  mask <- mat2rast(matrix(c(0, 5, 2, 6, 1, 0), 1), 10)
  marker <- mat2rast(matrix(c(0, 0, 0, 6, 0, 0), 1), 10)
  for (h in c(TRUE, FALSE)) {
    r <- reconstruct(marker, mask, hybrid = h)
    expect_s4_class(r, "SpatRaster")
    expect_equal(as.vector(as_mat(r)), c(0, 2, 2, 6, 1, 0))
    expect_true(terra::compareGeom(r, mask, stopOnError = FALSE))
  }
  # erosion is the dual operation (all values negated)
  r <- reconstruct(mat2rast(matrix(c(0, 0, 0, -6, 0, 0), 1), 10),
                   mat2rast(matrix(c(0, -5, -2, -6, -1, 0), 1), 10),
                   type = "erosion")
  expect_equal(as.vector(as_mat(r)), c(0, -2, -2, -6, -1, 0))
})

test_that("results agree with geodesic dilation on random fields", {
  set.seed(11)
  for (k in 1:6) {
    nr <- sample(15:30, 1)
    nc <- sample(15:30, 1)
    mask <- matrix(sample(0:9, nr * nc, TRUE), nr)
    # a sparse marker, partly above the mask
    marker <- matrix(-5, nr, nc)
    idx <- sample(nr * nc, 6)
    marker[idx] <- sample(0:12, 6, TRUE)
    want <- reconstruct_ref(marker, mask)
    for (h in c(TRUE, FALSE)) {
      got <- as_mat(reconstruct(mat2rast(marker, 10), mat2rast(mask, 10),
                                hybrid = h))
      expect_equal(got, want, info = paste(k, h))
    }
  }
})

test_that("reconstruction by erosion is the dual of dilation", {
  set.seed(12)
  nr <- 25
  nc <- 30
  mask <- matrix(sample(0:9, nr * nc, TRUE), nr)
  marker <- matrix(20, nr, nc)
  idx <- sample(nr * nc, 5)
  marker[idx] <- sample(0:5, 5, TRUE)
  want <- -reconstruct_ref(-marker, -mask)
  got <- as_mat(reconstruct(mat2rast(marker, 10), mat2rast(mask, 10),
                            type = "erosion"))
  expect_equal(got, want)
  expect_true(all(got >= mask))
})

test_that("basic properties hold", {
  set.seed(13)
  nr <- 20
  nc <- 22
  mask <- mat2rast(matrix(runif(nr * nc, 0, 100), nr), 10)
  marker <- mat2rast(matrix(runif(nr * nc, 0, 100), nr), 10)
  r <- reconstruct(marker, mask)
  v <- terra::values(r, mat = FALSE)
  m <- terra::values(mask, mat = FALSE)
  k <- terra::values(marker, mat = FALSE)
  # below the mask, and not below the marker where the marker is below the mask
  expect_true(all(v <= m + 1e-4))
  expect_true(all(v >= pmin(k, m) - 1e-4))
  # idempotent
  expect_equal(terra::values(reconstruct(r, mask), mat = FALSE), v,
               tolerance = 1e-5)
  # a marker above the mask is the mask
  up <- reconstruct(mask + 5, mask)
  expect_equal(terra::values(up, mat = FALSE), m, tolerance = 1e-5)
  # names are kept
  names(marker) <- "marker_values"
  expect_equal(names(reconstruct(marker, mask)), "marker_values")
})

test_that("missing values block the propagation", {
  mask <- matrix(5, 3, 7)
  mask[, 4] <- NA
  marker <- matrix(0, 3, 7)
  marker[2, 1] <- 5
  r <- as_mat(reconstruct(mat2rast(marker, 10), mat2rast(mask, 10)))
  expect_true(all(is.na(r[, 4])))
  expect_equal(r[, 1:3], matrix(5, 3, 3))
  expect_equal(r[, 5:7], matrix(0, 3, 3))
  # a missing marker value does not start anything
  marker2 <- marker
  marker2[2, 1] <- NA
  r2 <- as_mat(reconstruct(mat2rast(marker2, 10), mat2rast(mask, 10)))
  expect_equal(r2[, c(1:3, 5:7)], matrix(0, 3, 6))
  # the same with the plain algorithm
  r3 <- as_mat(reconstruct(mat2rast(marker, 10), mat2rast(mask, 10),
                           hybrid = FALSE))
  expect_equal(r3, r)
})

test_that("missing values agree with a reference on random fields", {
  set.seed(21)
  for (k in 1:5) {
    nr <- sample(15:30, 1)
    nc <- sample(15:30, 1)
    mask <- matrix(sample(0:9, nr * nc, TRUE), nr)
    mask[sample(nr * nc, 25)] <- NA
    marker <- matrix(-5, nr, nc)
    idx <- sample(nr * nc, 8)
    marker[idx] <- sample(0:12, 8, TRUE)
    marker[sample(nr * nc, 10)] <- NA
    want <- reconstruct_ref_na(marker, mask)
    for (h in c(TRUE, FALSE)) {
      got <- as_mat(reconstruct(mat2rast(marker, 10), mat2rast(mask, 10),
                                hybrid = h))
      expect_equal(got, want, info = paste("dilation", k, h))
    }
    # erosion is the dual
    marker_e <- -marker
    marker_e[is.na(marker)] <- NA
    want_e <- -reconstruct_ref_na(-marker_e, -mask)
    for (h in c(TRUE, FALSE)) {
      got <- as_mat(reconstruct(mat2rast(marker_e, 10), mat2rast(mask, 10),
                                type = "erosion", hybrid = h))
      expect_equal(got, want_e, info = paste("erosion", k, h))
    }
  }
})

test_that("a DEM with voids agrees with a reference", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  m <- as_mat(dem)[1:70, 1:80]
  set.seed(22)
  m[25:35, 20:50] <- NA
  m[sample(length(m), 40)] <- NA
  mask <- mat2rast(m, 30)
  marker <- mat2rast(m - 40, 30)
  want <- reconstruct_ref_na(m - 40, m)
  for (h in c(TRUE, FALSE)) {
    got <- as_mat(reconstruct(marker, mask, hybrid = h))
    expect_equal(is.na(got), is.na(m))
    expect_equal(got, want, tolerance = 1e-4)
  }
  # erosion: lift the surface to +40 from the mask and lower it again
  got_e <- as_mat(reconstruct(mat2rast(m + 40, 30), mask, type = "erosion"))
  want_e <- -reconstruct_ref_na(-(m + 40), -m)
  expect_equal(got_e, want_e, tolerance = 1e-4)
  expect_true(any(got_e > m + 1, na.rm = TRUE))
})

test_that("regional maxima and minima of integer grids", {
  set.seed(5)
  nr <- 14
  nc <- 17
  m <- matrix(sample(1:6, nr * nc, TRUE), nr)
  r <- mat2rast(m, 10)
  rmax <- as_mat((r - reconstruct(r - 1, r)) > 0) > 0
  rmin <- as_mat((reconstruct(r + 1, r, type = "erosion") - r) > 0) > 0
  # definition: 8-connected plateau without a higher / lower neighbour
  brute <- function(m, sgn) {
    out <- matrix(FALSE, nr, nc)
    lab <- matrix(0, nr, nc)
    k <- 0
    for (i in 1:nr) for (j in 1:nc) if (lab[i, j] == 0) {
      k <- k + 1
      lab[i, j] <- k
      st <- list(c(i, j))
      cells <- list()
      ok <- TRUE
      while (length(st)) {
        p <- st[[length(st)]]
        st[[length(st)]] <- NULL
        cells[[length(cells) + 1]] <- p
        for (di in -1:1) for (dj in -1:1) {
          a <- p[1] + di
          b <- p[2] + dj
          if (a < 1 || b < 1 || a > nr || b > nc || (di == 0 && dj == 0)) next
          d <- sgn * (m[a, b] - m[i, j])
          if (d > 0) {
            ok <- FALSE
          } else if (d == 0 && lab[a, b] == 0) {
            lab[a, b] <- k
            st[[length(st) + 1]] <- c(a, b)
          }
        }
      }
      if (ok) for (p in cells) out[p[1], p[2]] <- TRUE
    }
    out
  }
  expect_equal(rmax, brute(m, 1))
  expect_equal(rmin, brute(m, -1))
  expect_gt(sum(rmax), 0)
})

test_that("fillsinks is a reconstruction by erosion", {
  skip_on_cran()
  data(srtm_bigtujunga30m_utm11)
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  d <- terra::values(dem, mat = FALSE)
  expect_false(anyNA(d))
  nr <- terra::nrow(dem)
  nc <- terra::ncol(dem)
  m <- as_mat(dem)
  mk <- matrix(max(m) + 1, nr, nc)
  mk[c(1, nr), ] <- m[c(1, nr), ]
  mk[, c(1, nc)] <- m[, c(1, nc)]
  filled <- fillsinks(dem)
  for (h in c(TRUE, FALSE)) {
    r <- reconstruct(mat2rast(mk, terra::xres(dem)), dem, type = "erosion",
                     hybrid = h)
    expect_equal(terra::values(r, mat = FALSE),
                 terra::values(filled, mat = FALSE), tolerance = 1e-4)
  }
  # h-domes: peaks that rise more than 100 m above the surroundings
  R <- reconstruct(dem - 100, dem)
  domes <- terra::values(dem - R, mat = FALSE)
  expect_true(all(domes >= -1e-3 & domes <= 100 + 1e-3))
  expect_true(sum(domes > 99.9) > 0)
})

test_that("inputs are checked", {
  a <- mat2rast(matrix(1, 5, 6), 10)
  b <- mat2rast(matrix(1, 6, 6), 10)
  expect_error(reconstruct(1, a), "SpatRaster")
  expect_error(reconstruct(a, matrix(1, 5, 6)), "SpatRaster")
  expect_error(reconstruct(a, b), "same number of rows and columns")
  expect_error(reconstruct(c(a, a), a), "single layer")
  expect_error(reconstruct(a, a, hybrid = NA), "TRUE or FALSE")
  expect_error(reconstruct(a, a, type = "opening"), "should be one of")
  na <- a
  terra::values(na) <- NA
  expect_error(reconstruct(a, na), "no values")
})
