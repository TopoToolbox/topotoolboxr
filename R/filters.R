#' Minimum and maximum value filters
#'
#' @description
#' \code{min_filter} and \code{max_filter} replace each cell by the smallest
#' or largest value in its neighborhood. They are the grayscale morphological
#' erosion and dilation of a grid. Combining them gives opening
#' (\code{max_filter(min_filter(dem))}) and closing
#' (\code{min_filter(max_filter(dem))}).
#'
#' @param dem SpatRaster
#'
#' Grid to be filtered, see \code{\link{check_grid}}.
#'
#' @param kernel integer or matrix, optional
#'
#' The neighborhood. A single positive integer \code{w} (at most 255) selects
#' a square neighborhood of \code{w} by \code{w} cells, which is computed
#' with a fast algorithm. A matrix of zeros and ones (or \code{FALSE} and
#' \code{TRUE}) is a structuring element of any shape: the cells with a
#' non-zero value belong to the neighborhood. The default is 3, a window of
#' 3 by 3 cells.
#'
#' @details
#' The center of a structuring element with an even number of rows or
#' columns lies in the upper left of the two central cells. At the borders of
#' the grid, the parts of the neighborhood that fall outside of the grid are
#' ignored. Cells with missing values stay missing, and missing values in
#' the neighborhood of a cell are ignored.
#'
#' @return SpatRaster with the filtered values
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#'
#' # Local relief in a window of 5 by 5 cells
#' relief <- max_filter(DEM, 5) - min_filter(DEM, 5)
#'
#' # A cross-shaped neighborhood
#' cross <- matrix(c(0, 1, 0,
#'                   1, 1, 1,
#'                   0, 1, 0), 3, 3, byrow = TRUE)
#' eroded <- min_filter(DEM, cross)
#'
#' # Morphological opening removes narrow peaks
#' opened <- max_filter(min_filter(DEM, 5), 5)
#'
#' @name value_filter
#' @aliases min_filter max_filter
NULL

#' @rdname value_filter
#' @export
min_filter <- function(dem, kernel = 3) {
  .value_filter(dem, kernel, "min")
}

#' @rdname value_filter
#' @export
max_filter <- function(dem, kernel = 3) {
  .value_filter(dem, kernel, "max")
}

.value_filter <- function(dem, kernel, type) {
  dem <- check_grid(dem, "dem")
  d <- get_grid_data(dem)
  n <- length(d$z)

  if (is.matrix(kernel)) {
    if (!(is.numeric(kernel) || is.logical(kernel)) || anyNA(kernel)) {
      stop("A matrix 'kernel' must contain zeros and ones (or logicals) ",
           "and no missing values.", call. = FALSE)
    }
    if (!any(kernel != 0)) {
      stop("'kernel' must contain at least one non-zero element.",
           call. = FALSE)
    }
    # libtopotoolbox expects the structuring element in row-major order
    se <- as.integer(t(kernel) != 0)
    se_dims <- as.integer(c(ncol(kernel), nrow(kernel)))
    res <- if (type == "min") {
      .C("wrap_min_filter", outputR = single(n), demR = as.single(d$z),
         seR = se, io_dimsR = as.integer(d$dims), se_dimsR = se_dims,
         NAOK = TRUE)$outputR
    } else {
      .C("wrap_max_filter", outputR = single(n), demR = as.single(d$z),
         seR = se, io_dimsR = as.integer(d$dims), se_dimsR = se_dims,
         NAOK = TRUE)$outputR
    }
  } else if (is.numeric(kernel) && length(kernel) == 1 && !is.na(kernel) &&
               kernel == round(kernel) && kernel >= 1 && kernel <= 255) {
    width <- as.integer(kernel)
    res <- if (type == "min") {
      .C("wrap_min_filter_square", outputR = single(n),
         demR = as.single(d$z), widthR = width,
         io_dimsR = as.integer(d$dims), NAOK = TRUE)$outputR
    } else {
      .C("wrap_max_filter_square", outputR = single(n),
         demR = as.single(d$z), widthR = width,
         io_dimsR = as.integer(d$dims), NAOK = TRUE)$outputR
    }
  } else {
    stop("'kernel' must be an integer between 1 and 255 (the width of a ",
         "square window) or a matrix.", call. = FALSE)
  }

  out <- dem
  terra::values(out) <- as.numeric(res)
  out
}
