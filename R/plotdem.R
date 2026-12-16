#' Plot a DEM or another grid
#'
#' @description
#' \code{plotdem} plots a grid as a map, with a colour palette from the
#' colorspace package that defaults to \code{"terrain"}. It wraps
#' \code{terra::plot()}, which can be used directly for full control, and
#' optionally creates an interactive 3D view with plotly.
#'
#' Available palettes can be seen on the
#' \href{https://colorspace.r-forge.r-project.org/articles/hcl_palettes.html}{HCL
#' palettes website}, such as \code{"Blues 3"}, \code{"BuGn"},
#' \code{"Viridis"}, \code{"Plasma"} or \code{"Batlow"}.
#'
#' @param x SpatRaster
#'
#' The grid to plot.
#'
#' @param interactive logical, optional
#'
#' Create an interactive 3D plot with \code{plotly} instead of a static map?
#' Defaults to \code{FALSE}. This is only useful if the values are
#' elevations.
#'
#' @param col character, optional
#'
#' Name of a palette from \code{colorspace::sequential_hcl()}. Defaults to
#' \code{"terrain"}.
#'
#' @param n integer, optional
#'
#' Number of colors. Defaults to 256.
#'
#' @param zlim numeric vector of length two, optional
#'
#' Range of values that is shown. Values outside of the range get the first
#' or last color. Defaults to the range of the values.
#'
#' @param legend logical, optional
#'
#' Plot a legend? Defaults to \code{TRUE}.
#'
#' @param axes logical, optional
#'
#' Plot axes? Defaults to \code{TRUE}.
#'
#' @param add logical, optional
#'
#' Add to the current plot? Defaults to \code{FALSE}.
#'
#' @param exa numeric, optional
#'
#' Vertical exaggeration of the interactive plot. Defaults to 1.
#'
#' @param agg integer, optional
#'
#' Aggregation factor that reduces the resolution of the interactive plot,
#' for example \code{agg = 10} to reduce the number of cells by a factor of
#' 100. Defaults to \code{NULL} (no aggregation).
#'
#' @param ... Further arguments passed to \code{terra::plot()} for static
#' maps.
#'
#' @return A static plot returns \code{NULL}, invisibly. An interactive plot
#' returns the plotly object.
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' plotdem(DEM)
#' plotdem(DEM, col = "Viridis", legend = FALSE)
#' \dontrun{
#' # Interactive 3D view (requires the plotly package)
#' plotdem(DEM, interactive = TRUE, agg = 10, exa = 2)
#' }
#'
#' @author Michael Dietze, Wolfgang Schwanghart
#'
#' @export
plotdem <- function(x, interactive = FALSE, col = "terrain", n = 256,
                    zlim = NULL, legend = TRUE, axes = TRUE, add = FALSE,
                    exa = 1, agg = NULL, ...) {
  r <- check_grid(x, "x")
  if (is.null(zlim)) {
    zlim <- range(terra::values(r), na.rm = TRUE)
  }
  col_plt <- colorspace::sequential_hcl(n = n, palette = col)
  # Values out of range get the first or last color
  r <- terra::clamp(r, lower = zlim[1], upper = zlim[2], values = TRUE)

  if (!interactive) {
    terra::plot(r, zlim = zlim, col = col_plt, legend = legend, axes = axes,
                add = add, ...)
    return(invisible(NULL))
  }

  if (!requireNamespace("plotly", quietly = TRUE)) {
    stop("Package plotly is not installed!", call. = FALSE)
  }
  xlim <- as.vector(terra::ext(r))[1:2]
  ylim <- as.vector(terra::ext(r))[3:4]
  if (!is.null(agg)) {
    r <- terra::aggregate(r, agg)
  }
  # Vertical exaggeration
  r <- r * exa
  rng_x <- diff(xlim)
  rng_y <- diff(ylim)
  rng_z <- diff(range(terra::values(r), na.rm = TRUE))
  rng_max <- max(rng_x, rng_y, rng_z)
  fig <- plotly::plot_ly(x = terra::xFromCol(r, seq_len(terra::ncol(r))),
                         y = terra::yFromRow(r, seq_len(terra::nrow(r))),
                         z = matrix(terra::values(r, mat = FALSE),
                                    nrow = terra::nrow(r), byrow = TRUE),
                         colors = col_plt)
  fig <- plotly::add_surface(fig)
  plotly::layout(fig,
                 scene = list(aspectmode = "manual",
                              xaxis = list(range = xlim),
                              yaxis = list(range = ylim),
                              zaxis = list(range = zlim * exa),
                              aspectratio = list(x = rng_x / rng_max,
                                                 y = rng_y / rng_max,
                                                 z = rng_z / rng_max),
                              camera = list(eye = list(x = 0, y = 0,
                                                       z = 1.5),
                                            center = list(x = 0, y = 0,
                                                          z = 0))))
}
