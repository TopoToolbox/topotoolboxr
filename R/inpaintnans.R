#' Fill missing values in a grid by Laplace interpolation
#'
#' @description
#' \code{inpaintnans} fills voids (regions of missing values) in a grid by
#' interpolating smoothly inward from the cells that surround them. Voids that
#' are connected to the edges of the grid are not filled.
#'
#' @param dem SpatRaster
#'
#' Digital elevation model, or any other grid, with missing values, see
#' \code{\link{check_grid}}.
#'
#' @param k numeric, optional
#'
#' Only voids with \code{k} or less cells are filled. Defaults to \code{Inf}:
#' voids of any size are filled.
#'
#' @param conn numeric, optional
#'
#' Connectivity that is used to delineate voids if \code{k} is given. With 8
#' (default), diagonal neighbors belong to the same void. With 4, they do not.
#'
#' @return SpatRaster
#'
#' The grid with filled voids. All cells that had a value remain unchanged.
#'
#' @details
#' The function solves the Laplace equation in each void, with the values of
#' the surrounding cells as boundary conditions: each filled cell is the mean of
#' its four direct neighbors. Hence, the interpolated surface has no local
#' minima or maxima inside a void, and its values are within the range of the
#' values along the rim. It does not continue the slopes of the terrain
#' around the void, and terrain features in large voids are not reconstructed.
#'
#' Voids that touch the edge of the grid, also via diagonal neighbors, are not
#' enclosed by valid cells and remain \code{NA}. For example, this applies to a
#' river without data that leaves the grid.
#'
#' The function corresponds to \code{inpaintnans(DEM,'laplace',k,conn)} in
#' the MATLAB version of TopoToolbox. Its other methods are not available.
#'
#' @seealso \code{\link{fillsinks}}, \code{\link{get_gem15}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#'
#' # Create a void and fill it
#' DEM[300:400, 300:400] <- NA
#' DEMf <- inpaintnans(DEM)
#'
#' oldpar <- par(mfrow = c(1, 2))
#' plot(DEM)
#' plot(DEMf)
#' par(oldpar)
#'
#' @export
inpaintnans <- function(dem, k = Inf, conn = 8) {
  dem <- check_grid(dem, "dem")
  if (!is.numeric(k) || length(k) != 1 || is.na(k) || k < 0) {
    stop("'k' must be a single non-negative number.", call. = FALSE)
  }
  if (!is.numeric(conn) || length(conn) != 1 || !conn %in% c(4, 8)) {
    stop("'conn' must be 4 or 8.", call. = FALSE)
  }

  z <- terra::values(dem, mat = FALSE)
  void <- is.na(z)
  if (!any(void)) {
    return(dem)
  }

  # Exclude voids that are connected to the edges of the grid
  nc <- terra::ncol(dem)
  n <- length(z)
  edge <- unique(c(seq_len(nc), n - nc + seq_len(nc),
                   seq(1, n, by = nc), seq(nc, n, by = nc)))
  label <- label_voids(void, dem, 8)
  void <- void & !(label %in% label[edge][void[edge]])

  # Exclude voids that are too large
  if (is.finite(k) && any(void)) {
    label <- label_voids(void, dem, conn)
    size <- tabulate(label[void])
    void[void] <- size[label[void]] <= k
  }
  if (!any(void)) {
    return(dem)
  }

  # Laplace equation: four times the value of a cell minus the values of its
  # four neighbors is zero. Neighbors outside the voids go to the right-hand
  # side. Void cells are never at the edge, so that all neighbors exist.
  ix <- which(void)
  m <- length(ix)
  id <- integer(n)
  id[ix] <- seq_len(m)
  b <- numeric(m)
  for (offset in c(-nc, -1, 1, nc)) {
    known <- !void[ix + offset]
    b[known] <- b[known] + z[ix[known] + offset]
  }
  # Upper triangle of the symmetric matrix: neighbors to the right and below
  right <- which(void[ix + 1])
  below <- which(void[ix + nc])
  A <- Matrix::sparseMatrix(
    i = c(seq_len(m), right, below),
    j = c(seq_len(m), id[ix[right] + 1], id[ix[below] + nc]),
    x = rep(c(4, -1), c(m, length(right) + length(below))),
    dims = c(m, m), symmetric = TRUE
  )
  z[ix] <- as.numeric(Matrix::solve(A, b))

  terra::values(dem) <- z
  dem
}

# Label connected regions of void cells. Returns a vector with a number for each
# region, and NA in cells that are not void.
label_voids <- function(void, dem, conn) {
  r <- terra::rast(dem)
  terra::values(r) <- ifelse(void, 1, NA)
  terra::values(terra::patches(r, directions = conn), mat = FALSE)
}
