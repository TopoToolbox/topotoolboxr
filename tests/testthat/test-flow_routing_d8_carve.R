test_that("Tests flow_routing_d8_carve on a synthetic DEM.", {
  # Funnel shape test
  demm <- t(matrix(1, nrow = 5, ncol = 5) * c(3, 2, 1, 2, 3)) * c(3, 2, 1, 2, 3)
  demr <- terra::rast(demm, crs = "EPSG:25833")
  # SpatRaster handling
  expect_silent(sou_dir <- flow_routing_d8_carve(demr))
  expect_true(inherits(sou_dir$source, "SpatRaster"))
  expect_true(inherits(sou_dir$direction, "SpatRaster"))
  # Return check
  expect_equal(as.vector(table(terra::values(sou_dir$direction))),
               c(4, 6, 1, 4, 1, 4, 1, 3, 1))
  # Missing value handling
  demm[2, 4] <- NA
  dem <- terra::rast(demm, crs = "EPSG:25833")
  expect_silent(flow_routing_d8_carve(dem))
})

# FLOWobj() runs the same steps with its own code. Both must give the same
# flow directions for the same boundary conditions.
carve_vs_flowobj <- function(dem, bc = NULL) {
  fd <- FLOWobj(dem, bc = bc)
  r <- flow_routing_d8_carve(dem, bc = bc)
  list(carve = as.integer(terra::values(r$direction, mat = FALSE)),
       flowobj = as.integer(terra::values(fd$direction, mat = FALSE)),
       source_carve = as.integer(terra::values(r$source, mat = FALSE)),
       source_flowobj = as.integer(terra::values(fd$stream, mat = FALSE)))
}

test_that("flow_routing_d8_carve uses the boundary conditions", {
  set.seed(8)
  z <- outer(1:40, 1:50, function(i, j) 0.4 * i + 0.2 * j) +
    matrix(runif(2000, 0, 6), 40, 50)
  dem <- mat2rast(z, cellsize = 30)

  # Default boundary conditions
  res <- carve_vs_flowobj(dem)
  expect_equal(res$carve, res$flowobj)
  expect_equal(res$source_carve, res$source_flowobj)

  # Only the southern border is an outlet: most of the DEM has to be filled
  # and the flats are large
  bc <- matrix(0, 40, 50)
  bc[40, ] <- 1
  res <- carve_vs_flowobj(dem, bc)
  expect_equal(res$carve, res$flowobj)
  expect_equal(res$source_carve, res$source_flowobj)

  # A single fixed cell
  bc <- matrix(0, 40, 50)
  bc[which.min(z)] <- 1
  res <- carve_vs_flowobj(dem, bc)
  expect_equal(res$carve, res$flowobj)
  expect_equal(res$source_carve, res$source_flowobj)
})

test_that("flow_routing_d8_carve and FLOWobj agree on a DEM with gaps", {
  set.seed(9)
  z <- outer(1:40, 1:50, function(i, j) 0.4 * i + 0.2 * j) +
    matrix(runif(2000, 0, 6), 40, 50)
  z[sample(length(z), 60)] <- NA
  res <- carve_vs_flowobj(mat2rast(z, cellsize = 30))
  expect_equal(res$carve, res$flowobj)
})

test_that("gwdt gives the same distances as before", {
  # gwdt() and the helper used by flow_routing_d8_carve() are the same
  # computation if the sink-filled DEM is the default one
  set.seed(8)
  z <- outer(1:30, 1:30, function(i, j) 0.4 * i + 0.2 * j) +
    matrix(runif(900, 0, 6), 30, 30)
  dem <- mat2rast(z)
  demf <- fillsinks(dem)
  expect_equal(terra::values(gwdt(dem)),
               terra::values(topotoolboxr:::.gwdt_distance(
                 dem, demf, identifyflats(demf))))
})
