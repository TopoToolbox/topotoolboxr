#' Plot a STREAMobj colored by a node attribute list
#'
#' @description
#' \code{plotc} plots a stream network like \code{\link{plot.STREAMobj}}, but
#' colors the lines according to a node attribute list, for example elevation,
#' stream order, the normalized steepness index or the chi coordinate. Each
#' edge of the network is colored by the mean of the values at its two nodes.
#'
#' @param s STREAMobj
#'
#' @param nal SpatRaster, matrix or vector
#'
#' The node attribute list that determines the colors, see
#' \code{\link{ezgetnal.STREAMobj}}.
#'
#' @param add logical, optional
#'
#' If \code{TRUE}, the network is added to the current plot, for example to a
#' plotted SpatRaster. Defaults to \code{FALSE}, which starts a new plot that
#' covers the extent of the underlying grid.
#'
#' @param col character vector or function, optional
#'
#' The colors. Either the name of a palette that is known to
#' \code{\link[grDevices]{hcl.colors}} (default \code{"viridis"}), a vector of
#' colors that is interpolated, or a function that takes the number of colors
#' and returns them.
#'
#' @param zlim numeric vector of length two, optional
#'
#' The values that are mapped to the first and last color. Values outside of
#' this range get the first or last color. Defaults to the range of
#' \code{nal}.
#'
#' @param lwd numeric, optional
#'
#' Line width. Defaults to 1.
#'
#' @param legend logical, optional
#'
#' Draw a colorbar in the lower right corner of the plot? Defaults to
#' \code{TRUE}.
#'
#' @param legend_label character, optional
#'
#' A label that is drawn above the colorbar.
#'
#' @param na_col character, optional
#'
#' Color of edges for which the value is missing or not finite. Defaults to
#' \code{"grey80"}.
#'
#' @param ... Further arguments. Arguments of the plot, such as \code{main},
#' \code{sub}, \code{xlab}, \code{ylab}, \code{xlim}, \code{ylim} or
#' \code{asp}, are used when a new plot is started and are ignored if
#' \code{add = TRUE}. All others are passed to
#' \code{\link[graphics]{segments}}, such as \code{lend}.
#'
#' @return \code{s}, invisibly
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- STREAMobj(FD, threshold = 1000)
#'
#' # Streams colored by elevation on top of the hillshade
#' plot(hillshade(DEM), legend = FALSE, col = grey.colors(64))
#' plotc(S, DEM, add = TRUE, col = "Spectral", legend_label = "z (m)")
#'
#' # Normalized steepness index, with a fixed color range
#' k <- ksn(S, DEM, flowacc(FD), impose = TRUE)
#' plotc(S, k, zlim = c(0, 200), lwd = 2, legend_label = "ksn")
#'
#' @export
plotc <- function(s, nal, add = FALSE, col = "viridis", zlim = NULL, lwd = 1,
                  legend = TRUE, legend_label = NULL, na_col = "grey80", ...) {
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  z <- ezgetnal(s, nal)
  if (!(is.numeric(z) || is.logical(z))) {
    stop("'nal' must be numeric or logical.", call. = FALSE)
  }
  z <- as.numeric(z)
  if (is.null(zlim)) {
    zlim <- if (any(is.finite(z))) range(z[is.finite(z)]) else c(0, 1)
  } else if (!(is.numeric(zlim) && length(zlim) == 2 && all(is.finite(zlim)) &&
                 zlim[1] <= zlim[2])) {
    stop("'zlim' must be a vector of two finite numbers (min, max).",
         call. = FALSE)
  }

  n <- 256
  palette <- .stream_palette(col, n)
  edge_col <- .stream_edge_colors(s, z, palette, zlim, na_col)

  dots <- .split_plot_args(list(...))
  if (!add) {
    e <- as.vector(terra::ext(s$raster))
    .new_plot(list(xlim = e[1:2], ylim = e[3:4], asp = 1,
                   xlab = "x", ylab = "y"), dots$plot)
  }
  if (length(s$source) > 0) {
    xy <- node_coordinates(s)
    src <- s$source + 1L
    tgt <- s$target + 1L
    do.call(graphics::segments,
            c(list(xy[src, 1], xy[src, 2], xy[tgt, 1], xy[tgt, 2],
                   col = edge_col, lwd = lwd), dots$other))
  }
  if (legend) {
    .stream_colorbar(palette, zlim, legend_label,
                     as.vector(terra::ext(s$raster)))
  }
  invisible(s)
}

# Palette of n colors from a palette name, a vector of colors or a function
.stream_palette <- function(col, n) {
  if (is.function(col)) {
    cols <- col(n)
  } else if (is.character(col) && length(col) == 1 &&
               tolower(col) %in% tolower(grDevices::hcl.pals())) {
    cols <- grDevices::hcl.colors(n, col)
  } else if (is.character(col) && length(col) >= 2) {
    cols <- grDevices::colorRampPalette(col)(n)
  } else {
    stop("'col' must be the name of a palette from grDevices::hcl.pals(), ",
         "a vector of at least two colors, or a function.", call. = FALSE)
  }
  cols
}

# Color of each edge: the palette color of the mean of its two node values
.stream_edge_colors <- function(s, z, palette, zlim, na_col = "grey80") {
  n <- length(palette)
  ze <- (z[s$source + 1L] + z[s$target + 1L]) / 2
  span <- zlim[2] - zlim[1]
  frac <- if (span > 0) (ze - zlim[1]) / span else rep(0.5, length(ze))
  idx <- round(pmin(pmax(frac, 0), 1) * (n - 1)) + 1
  out <- palette[idx]
  out[!is.finite(ze)] <- na_col
  out
}

# Colorbar in the lower right corner of the map. `extent` (xmin, xmax, ymin,
# ymax) is the extent of the grid. The bar is placed in the part of the
# plotting region that is covered by it, because plots of other objects can
# have a larger plotting region than the grid.
.stream_colorbar <- function(palette, zlim, label = NULL, extent = NULL) {
  usr <- graphics::par("usr")
  if (!is.null(extent)) {
    usr <- c(max(usr[1], extent[1]), min(usr[2], extent[2]),
             max(usr[3], extent[3]), min(usr[4], extent[4]))
  }
  w <- usr[2] - usr[1]
  h <- usr[4] - usr[3]
  x0 <- usr[2] - 0.12 * w
  x1 <- usr[2] - 0.09 * w
  y0 <- usr[3] + 0.06 * h
  y1 <- y0 + 0.30 * h

  k <- 64
  cols <- palette[round(seq(1, length(palette), length.out = k))]
  ys <- seq(y0, y1, length.out = k + 1)
  graphics::rect(usr[2] - 0.135 * w, y0 - 0.04 * h, usr[2] - 0.005 * w,
                 y1 + ifelse(is.null(label), 0.03, 0.07) * h,
                 col = grDevices::adjustcolor("white", 0.7), border = NA,
                 xpd = NA)
  graphics::rect(x0, ys[-(k + 1)], x1, ys[-1], col = cols, border = NA,
                 xpd = NA)
  graphics::rect(x0, y0, x1, y1, border = "grey30", xpd = NA)

  if (zlim[2] > zlim[1]) {
    ticks <- pretty(zlim, 4)
    ticks <- ticks[ticks >= zlim[1] & ticks <= zlim[2]]
    ty <- y0 + (ticks - zlim[1]) / (zlim[2] - zlim[1]) * (y1 - y0)
    graphics::segments(x1, ty, x1 + 0.006 * w, ty, col = "grey30", xpd = NA)
    graphics::text(x1 + 0.008 * w, ty, format(ticks), pos = 4, cex = 0.7,
                   xpd = NA)
  } else {
    graphics::text(x1 + 0.008 * w, (y0 + y1) / 2, format(zlim[1]), pos = 4,
                   cex = 0.7, xpd = NA)
  }
  if (!is.null(label)) {
    graphics::text((x0 + x1) / 2, y1 + 0.02 * h, label, pos = 3, cex = 0.7,
                   xpd = NA)
  }
  invisible(NULL)
}
