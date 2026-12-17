# Create a SpatRaster from a matrix in a projected CRS with square cells.
# Row 1 of the matrix is the northern-most row of the raster.
mat2rast <- function(z, cellsize = 1, crs = "EPSG:25833") {
  r <- terra::rast(nrows = nrow(z), ncols = ncol(z),
                   xmin = 0, xmax = ncol(z) * cellsize,
                   ymin = 0, ymax = nrow(z) * cellsize, crs = crs)
  terra::values(r) <- c(t(z)) # row-major order
  r
}

# A hand-made Y-shaped network on a 5 x 6 grid (cell size 10):
#
#   col:  0 1 2 3 4 5
#   row 0   A . B . .     A = (0,1)  B = (0,3)
#   row 1   . . C . .     C = (1,2)  confluence
#   row 2   . . D . .     D = (2,2)
#   row 3   . . E . .     E = (3,2)  outlet
#
# Nodes are numbered A, B, C, D, E. Their cell numbers (IXgrid) are 2, 4, 9, 15
# and 21.
make_y_network <- function() {
  r <- terra::rast(nrows = 5, ncols = 6, xmin = 0, xmax = 60, ymin = 0,
                   ymax = 50, crs = "EPSG:25833")
  s <- list(IXgrid = c(2L, 4L, 9L, 15L, 21L),
            source = c(0L, 1L, 2L, 3L),
            target = c(2L, 2L, 3L, 4L),
            raster = r,
            cellsize = 10)
  class(s) <- "STREAMobj"
  s
}
