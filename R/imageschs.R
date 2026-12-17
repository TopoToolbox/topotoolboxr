#' Plot a grid on top of a hillshade
#'
#' @description
#' \code{imageschs} calculates the hillshade of a digital elevation model and
#' colors it according to a second grid (or the DEM itself). It is the
#' counterpart of \code{imageschs} in the MATLAB version of TopoToolbox and
#' uses base graphics only. The colors of \code{A} are multiplied with the
#' hillshade, so that the relief shows through the colors. Use \code{add =
#' TRUE} to draw further objects, for example a stream network with
#' \code{\link{plotc}}, on top of the map.
#'
#' @param dem SpatRaster
#'
#' Digital elevation model, see \code{\link{check_grid}}.
#'
#' @param A SpatRaster, matrix or vector, optional
#'
#' The grid that determines the colors. It must be aligned with \code{dem}. A
#' matrix must have the dimensions of \code{dem} (row 1 is the northern-most
#' row); a vector must have one value per cell, in the order of
#' \code{terra::values}. Logical grids are drawn with \code{truecolor} and
#' \code{falsecolor}. Defaults to \code{dem}.
#'
#' @param col character vector or function, optional
#'
#' The colors for numeric \code{A}: the name of a palette known to
#' \code{\link[grDevices]{hcl.colors}} (default \code{"viridis"}), a vector of
#' colors that is interpolated, a function that takes the number of colors and
#' returns them, or a single color (for example \code{"grey90"} to show the
#' hillshade only).
#'
#' @param clim numeric vector of length two, optional
#'
#' The values that are mapped to the first and last color. Values outside of
#' this range get the first or last color. Defaults to the range of \code{A}.
#' \code{clim} has precedence over \code{percentclip}.
#'
#' @param percentclip numeric, optional
#'
#' A percentage \code{p} (between 0 and 50) that truncates the color range to
#' the \code{p}-th and \code{100 - p}-th percentile of \code{A}.
#'
#' @param truecolor,falsecolor,nancolor character, optional
#'
#' Colors of \code{TRUE}, \code{FALSE} and of missing or infinite values.
#' Defaults are \code{"green"}, \code{"white"} and \code{"white"}.
#'
#' @param azimuth,altitude,exaggerate numeric, optional
#'
#' Illumination direction and vertical exaggeration, passed to
#' \code{\link{hillshade}}. Defaults are 315, 60 and 1.
#'
#' @param colorbar logical, optional
#'
#' Draw a colorbar in the lower right corner? Defaults to \code{TRUE}. Ignored
#' for logical \code{A} and for a single color.
#'
#' @param colorbar_label character, optional
#'
#' A label that is drawn above the colorbar.
#'
#' @param tickstokm logical, optional
#'
#' Label the axes in kilometers instead of map units? Defaults to
#' \code{FALSE}.
#'
#' @param add logical, optional
#'
#' If \code{TRUE}, the image is added to the current plot. Defaults to
#' \code{FALSE}.
#'
#' @param plot logical, optional
#'
#' If \code{FALSE}, nothing is drawn and only the RGB image is returned.
#' Defaults to \code{TRUE}.
#'
#' @return A SpatRaster with three layers (red, green and blue, with values
#' between 0 and 255) on the grid of \code{dem}, returned invisibly. It can be
#' written to a file with \code{terra::writeRaster}, or plotted with
#' \code{terra::plotRGB}.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#'
#' # Elevations on top of the hillshade
#' imageschs(DEM, colorbar_label = "z (m)")
#'
#' # Hillshade only
#' imageschs(DEM, col = "grey90")
#'
#' # Slope with a clipped color range, axes in km
#' imageschs(DEM, gradient8(DEM), col = "YlOrRd", percentclip = 2,
#'           tickstokm = TRUE)
#'
#' # A logical grid with custom colors, and a stream network on top
#' imageschs(DEM, DEM > 1500, truecolor = "red", falsecolor = "lightblue")
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#' imageschs(DEM, col = "grey90", colorbar = FALSE)
#' plotc(S, DEM, add = TRUE, col = "Spectral")
#'
#' @export
imageschs <- function(dem, A = NULL, col = "viridis", clim = NULL,
                      percentclip = NULL, truecolor = "green",
                      falsecolor = "white", nancolor = "white",
                      azimuth = 315, altitude = 60, exaggerate = 1,
                      colorbar = TRUE, colorbar_label = NULL,
                      tickstokm = FALSE, add = FALSE, plot = TRUE) {
  dem <- check_grid(dem, "dem")
  nr <- terra::nrow(dem)
  nc <- terra::ncol(dem)

  # The values of A, in the order of terra::values (row by row)
  if (is.null(A)) {
    a <- terra::values(dem, mat = FALSE)
  } else if (inherits(A, "SpatRaster") || inherits(A, "PackedSpatRaster")) {
    A <- check_grid(A, "A")
    if (!validatealignment(dem, A)) {
      stop("'A' must be aligned with 'dem'.", call. = FALSE)
    }
    a <- terra::values(A, mat = FALSE)
  } else if (is.matrix(A)) {
    if (!all(dim(A) == c(nr, nc))) {
      stop("A matrix 'A' must have the dimensions of 'dem' (", nr, " x ", nc,
           ").", call. = FALSE)
    }
    a <- c(t(A))
  } else if (is.numeric(A) || is.logical(A)) {
    if (length(A) != nr * nc) {
      stop("A vector 'A' must have one value per cell of 'dem'.",
           call. = FALSE)
    }
    a <- A
  } else {
    stop("'A' must be a SpatRaster, a matrix or a vector.", call. = FALSE)
  }
  if (!(is.numeric(a) || is.logical(a))) {
    stop("'A' must be numeric or logical.", call. = FALSE)
  }
  if (!is.null(clim) && !(is.numeric(clim) && length(clim) == 2 &&
                            all(is.finite(clim)) && clim[1] <= clim[2])) {
    stop("'clim' must be a vector of two finite numbers (min, max).",
         call. = FALSE)
  }
  if (!is.null(percentclip) && !(is.numeric(percentclip) &&
        length(percentclip) == 1 && percentclip >= 0 && percentclip <= 50)) {
    stop("'percentclip' must be a number between 0 and 50.", call. = FALSE)
  }

  # Hillshade, with missing values set to white. Slopes that face away from
  # the sun can give slightly negative values, which are set to black.
  h <- terra::values(hillshade(dem, azimuth = azimuth, altitude = altitude,
                               exaggerate = exaggerate), mat = FALSE)
  h[!is.finite(h)] <- 1
  h <- pmin(pmax(h, 0), 1)

  # Colors of A
  nan_rgb <- grDevices::col2rgb(nancolor)[, 1] / 255
  zlim <- NULL
  palette <- NULL
  if (is.logical(a)) {
    rgb_a <- matrix(NA_real_, 3, length(a))
    rgb_a[, !is.na(a) & a] <- grDevices::col2rgb(truecolor)[, 1] / 255
    rgb_a[, !is.na(a) & !a] <- grDevices::col2rgb(falsecolor)[, 1] / 255
  } else {
    a <- as.numeric(a)
    ok <- is.finite(a)
    if (!is.null(clim)) {
      zlim <- clim
    } else if (any(ok)) {
      zlim <- range(a[ok])
      if (!is.null(percentclip)) {
        zlim <- unname(stats::quantile(a[ok], c(percentclip, 100 -
                                                  percentclip) / 100))
      }
    } else {
      zlim <- c(0, 1)
    }
    single <- is.character(col) && length(col) == 1 &&
      !(tolower(col) %in% tolower(grDevices::hcl.pals()))
    if (single) {
      palette <- rep(col, 2)
    } else {
      palette <- .stream_palette(col, 256)
    }
    n <- length(palette)
    span <- zlim[2] - zlim[1]
    frac <- if (span > 0) (a - zlim[1]) / span else rep(0.5, length(a))
    idx <- round(pmin(pmax(frac, 0), 1) * (n - 1)) + 1
    idx[!ok] <- 1
    rgb_a <- grDevices::col2rgb(palette)[, idx, drop = FALSE] / 255
    rgb_a[, !ok] <- nan_rgb
  }
  rgb_a[, is.na(rgb_a[1, ])] <- nan_rgb

  # Colors are multiplied with the hillshade
  rgb_a <- sweep(rgb_a, 2, h, "*")
  rgb255 <- round(rgb_a * 255)

  out <- terra::rast(dem, nlyrs = 3)
  terra::values(out) <- t(rgb255)
  names(out) <- c("red", "green", "blue")
  terra::RGB(out) <- 1:3

  if (plot) {
    e <- as.vector(terra::ext(dem))
    if (!add) {
      graphics::plot(NA, xlim = e[1:2], ylim = e[3:4], asp = 1,
                     xaxt = "n", yaxt = "n", xaxs = "i", yaxs = "i",
                     xlab = if (tickstokm) "x (km)" else "x",
                     ylab = if (tickstokm) "y (km)" else "y")
      scale <- if (tickstokm) 1e3 else 1
      graphics::axis(1, at = (tx <- pretty(e[1:2])), labels = tx / scale)
      graphics::axis(2, at = (ty <- pretty(e[3:4])), labels = ty / scale)
    }
    img <- array(rgb_a, dim = c(3, nc, nr))
    img <- aperm(img, c(3, 2, 1))
    graphics::rasterImage(grDevices::as.raster(img), e[1], e[3], e[2], e[4],
                          interpolate = FALSE)
    if (colorbar && !is.logical(a) && length(unique(palette)) > 1) {
      .stream_colorbar(palette, zlim, colorbar_label, e)
    }
  }
  invisible(out)
}
