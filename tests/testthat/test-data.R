test_that("Checks if data path loads correctly", {
  path <- system.file("extdata", "srtm_bigtujunga30m_utm11.tif",
                      package = "topotoolboxr")
  dem <- terra::rast(path)
  expect_s4_class(check_grid(dem), "SpatRaster")
  # The packed example data can be used directly
  data(srtm_bigtujunga30m_utm11)
  expect_s4_class(terra::unwrap(srtm_bigtujunga30m_utm11), "SpatRaster")
})