# Create a SpatRaster from a matrix in a projected CRS with square cells.
# Row 1 of the matrix is the northern-most row of the raster.
mat2rast <- function(z, cellsize = 1, crs = "EPSG:25833") {
  r <- terra::rast(nrows = nrow(z), ncols = ncol(z),
                   xmin = 0, xmax = ncol(z) * cellsize,
                   ymin = 0, ymax = nrow(z) * cellsize, crs = crs)
  terra::values(r) <- c(t(z)) # row-major order
  r
}
