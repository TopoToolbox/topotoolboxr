test_that("the example DEM is available and describes Big Tujunga", {
  data(srtm_bigtujunga30m_utm11, package = "topotoolboxr", envir = environment())
  dem <- terra::unwrap(srtm_bigtujunga30m_utm11)
  expect_s4_class(dem, "SpatRaster")
  expect_equal(dim(dem), c(643, 1197, 1))
  expect_equal(terra::res(dem), c(30, 30))
  expect_equal(terra::xmin(dem), 376313.655454263)
  expect_equal(terra::ymax(dem), 3807917.82762838)
  expect_equal(terra::crs(dem, describe = TRUE)$code, "32611")
  expect_equal(names(dem), "srtm_bigtujunga30m_utm11")
  expect_equal(unname(unlist(terra::global(dem, c("min", "max")))), c(315, 2295))
  expect_false(anyNA(terra::values(dem)))
  # it meets the requirements of the package
  expect_s4_class(check_grid(dem), "SpatRaster")
})

test_that("the GeoTIFF is not installed with the package", {
  expect_equal(system.file("extdata", "srtm_bigtujunga30m_utm11.tif",
                           package = "topotoolboxr"), "")
})
