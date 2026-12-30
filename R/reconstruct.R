#' Morphological reconstruction
#'
#' @description
#' \code{reconstruct} performs a grayscale morphological reconstruction of a
#' mask image from a marker image (Vincent, 1993). Reconstruction by dilation
#' spreads the values of the marker over the mask, but never above it. This is
#' the same as \code{imreconstruct} in MATLAB.
#'
#' @param marker SpatRaster
#'
#' The marker: the values that are propagated. A missing value in the marker
#' is a cell that does not start a propagation.
#'
#' @param mask SpatRaster
#'
#' The mask: an upper limit (for \code{type = "dilation"}) or a lower limit
#' (for \code{"erosion"}). It must have the same number of rows and columns as
#' \code{marker}. Cells that are missing in the mask are missing in the result
#' and do not let values pass.
#'
#' @param type character, optional
#'
#' \code{"dilation"} (default) or \code{"erosion"}. Reconstruction by erosion
#' is the dual operation: values are lowered from the marker towards the mask
#' but never below it. Reconstruction by dilation turns the marker into the
#' highest surface that is below the mask and connected to the marker peaks,
#' and \code{\link{fillsinks}} is a reconstruction by erosion.
#'
#' @param hybrid logical, optional
#'
#' Use the hybrid algorithm of Vincent (1993)? It is faster, but needs memory
#' for a queue. Both algorithms give the same result. Default is \code{TRUE}.
#'
#' @return SpatRaster
#'
#' A grid with the geometry of \code{marker} and the reconstructed values. The
#' marker is first limited by the mask (values above the mask for
#' \code{"dilation"}, or below it for \code{"erosion"} are set to the mask).
#' Cells are connected to their eight neighbors.
#'
#' @details
#' Typical uses are filling holes (with the marker equal to the mask on the
#' border and high inside, using \code{type = "erosion"}), finding regional
#' maxima and h-domes (reconstruction of \code{mask - h} by dilation, then
#' \code{mask - result}), and removing small features without distorting the
#' others (opening by reconstruction: erode, then reconstruct). The values are
#' processed in single precision.
#'
#' Missing values in the mask are barriers: the propagation does not go through
#' them. This differs from \code{\link{fillsinks}}, where missing cells act as
#' outlets through which water can leave the DEM.
#'
#' @references
#' Vincent, L. (1993). Morphological grayscale reconstruction in image
#' analysis: applications and efficient algorithms. IEEE Transactions on Image
#' Processing, 2(2), 176-201.
#'
#' @seealso \code{\link{fillsinks}}, \code{\link{lowerenv}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' # h-domes: peaks that rise at least 50 m above their surroundings
#' h <- 50
#' R <- reconstruct(DEM - h, DEM)
#' domes <- DEM - R
#' imageschs(DEM, domes, col = "viridis")
#'
#' # fill sinks, as fillsinks does: erosion from a marker that is high
#' # everywhere except at the border
#' M <- DEM
#' M[2:(terra::nrow(M) - 1), 2:(terra::ncol(M) - 1)] <-
#'   max(terra::values(DEM), na.rm = TRUE)
#' filled <- reconstruct(M, DEM, type = "erosion")
#'
#' # regional maxima and minima of an integer-valued grid: plateaus without
#' # higher (maxima) or lower (minima) neighbours. Lowering (raising) the
#' # marker by one and reconstructing recovers everything but these plateaus.
#' Z <- terra::round(DEM / 100)
#' rmax <- (Z - reconstruct(Z - 1, Z)) > 0
#' rmin <- (reconstruct(Z + 1, Z, type = "erosion") - Z) > 0
#' terra::global(c(rmax, rmin), "sum", na.rm = TRUE)
#'
#' # for continuous data, use a height h instead of 1: h-maxima and h-minima
#' # are the peaks and pits that stand out by more than h. Single precision
#' # limits how small h can be.
#' h <- 10
#' hmax <- (DEM - reconstruct(DEM - h, DEM)) >= h
#' hmin <- (reconstruct(DEM + h, DEM, type = "erosion") - DEM) >= h
#'
#' @export
reconstruct <- function(marker, mask, type = c("dilation", "erosion"),
                        hybrid = TRUE) {
  type <- match.arg(type)
  for (nm in c("marker", "mask")) {
    g <- get(nm)
    if (inherits(g, "PackedSpatRaster")) assign(nm, terra::unwrap(g))
  }
  if (!inherits(marker, "SpatRaster") || !inherits(mask, "SpatRaster")) {
    stop("'marker' and 'mask' must be SpatRasters.", call. = FALSE)
  }
  if (terra::nlyr(marker) != 1 || terra::nlyr(mask) != 1) {
    stop("'marker' and 'mask' must have a single layer.", call. = FALSE)
  }
  if (!isTRUE(hybrid) && !isFALSE(hybrid)) {
    stop("'hybrid' must be TRUE or FALSE.", call. = FALSE)
  }
  if (terra::nrow(marker) != terra::nrow(mask) ||
        terra::ncol(marker) != terra::ncol(mask)) {
    stop("'marker' and 'mask' must have the same number of rows and columns.",
         call. = FALSE)
  }
  dims <- dim_cr(marker)
  mk <- as.numeric(terra::values(marker, mat = FALSE))
  ms <- as.numeric(terra::values(mask, mat = FALSE))
  if (type == "erosion") {
    # the library reconstructs by dilation. Erosion is the dual operation.
    mk <- -mk
    ms <- -ms
  }
  nan_mask <- is.na(ms)
  if (all(nan_mask)) {
    stop("'mask' has no values.", call. = FALSE)
  }
  # A missing marker value must not start a propagation, so it is set below
  # all mask values. Missing mask values stay missing (the library sets them
  # to NaN and does not propagate through them), but must not enter the
  # comparisons as NaN in the marker.
  low <- min(ms, mk, na.rm = TRUE) - 1
  mk[is.na(mk)] <- low
  ms2 <- ms
  ms2[nan_mask] <- NaN
  if (hybrid) {
    res <- .C(
      "wrap_reconstruct_hybrid",
      markerR = as.single(mk),
      maskR = as.single(ms2),
      dimsR = as.integer(dims),
      flagR = integer(1),
      NAOK = TRUE
    )
    if (res$flagR != 0) {
      warning("The hybrid algorithm did not converge. Try 'hybrid = FALSE'.",
              call. = FALSE)
    }
  } else {
    res <- .C(
      "wrap_reconstruct",
      markerR = as.single(mk),
      maskR = as.single(ms2),
      dimsR = as.integer(dims),
      NAOK = TRUE
    )
  }
  out <- as.numeric(res$markerR)
  out[nan_mask] <- NA
  if (type == "erosion") out <- -out
  r <- terra::rast(marker)
  terra::values(r) <- out
  names(r) <- names(marker)
  r
}
