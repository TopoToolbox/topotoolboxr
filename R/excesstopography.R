#' Excess topography
#'
#' Reconstruct surface with threshold-slope surface
#'
#' The excess topography (Blöthe et al. 2015) is computed by solving
#' an eikonal equation (Anand et al. 2023) constrained to lie below
#' the original DEM. Where the slope of the DEM is greater than the
#' threshold slope, the eikonal solver limits the output topography to
#' that slope, but where the slope of the DEM is lower that the
#' threshold slope, the output follows the DEM.
#'
#' The eikonal equation is solved with one of three methods. The fast
#' sweeping method (\code{"fsm2d"}, Zhao 2004) iterates over the DEM in
#' alternating directions and updates the topography according to an
#' upwind discretization of the gradient. It is simple, needs little
#' memory and is fast if the threshold slopes are constant or change
#' infrequently. The fast marching method (\code{"fmm2d"}, Sethian 1996)
#' uses a priority queue to propagate slopes from the lowest to the
#' highest cells, which is faster if the threshold slopes change often.
#' The fast marching method with lithological layers (\code{"fmm3d"})
#' lets the threshold slope depend on the elevation of a cell within a
#' stack of layers. To constrain the solution by the original DEM, the
#' output topography is initiated with the DEM and only updates lower
#' than the DEM are accepted.
#'
#' @param dem SpatRaster; Digital elevation model
#' @param threshold_slope float | SpatRaster | numeric vector; The
#'     threshold slope, as a gradient (the tangent of the slope angle).
#'     Spatially variable slopes can be provided as a SpatRaster that is
#'     aligned with \code{dem}. For \code{method = "fmm3d"} it is a numeric
#'     vector with the threshold slope of each layer of \code{lithstack},
#'     from the bottom layer to the top layer.
#' @param method character; \code{"fsm2d"} (default), \code{"fmm2d"} or
#'     \code{"fmm3d"}.
#' @param lithstack SpatRaster; Only for \code{method = "fmm3d"}. A raster
#'     with one layer per lithological layer, from the bottom layer to the
#'     top layer. Each layer holds the elevation of the top surface of that
#'     layer, in the units of \code{dem}, and is aligned with \code{dem}.
#'
#' @return SpatRaster; The reconstructed topography. The excess
#'     topography is the difference between the original DEM and the
#'     reconstructed one.
#'
#' @references
#' Anand, S. K., Bertagni, M. B., Singh, A., and Porporato, A. (2023).
#' Eikonal equation reproduces natural landscapes with threshold
#' hillslopes. Geophysical Research Letters, 50, 21.
#'
#' Blöthe, J. H., Korup, O., and Schwanghart, W. (2015). Large landslides
#' lie low: Excess topography in the Himalaya-Karakoram ranges. Geology,
#' 43, 6, 523-526.
#'
#' Sethian, J. (1996). A fast marching level set method for monotonically
#' advancing fronts. Proceedings of the National Academy of Sciences, 93,
#' 4, 1591-1595.
#'
#' Zhao, H. (2004). A fast sweeping method for eikonal equations.
#' Mathematics of Computation, 74, 250, 603-627.
#'
#' @examples
#'
#' \dontrun{
#'
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' DEMext <- excesstopography(DEM, tan(20*pi/180))
#'
#' # The fast marching method gives the same result
#' DEMext2 <- excesstopography(DEM, tan(20*pi/180), method = "fmm2d")
#'
#' R <- randomize(DEM,0,.5)
#' E <- excesstopography(DEM,R)
#' plot(hillshade(E), col = grey.colors(256))
#'
#' # Two layers: a weak layer on top of a strong layer. The top of the strong
#' # layer lies 100 m below the surface, the weak layer reaches the surface
#' L <- c(DEM - 100, DEM)
#' E3 <- excesstopography(DEM, c(tan(40*pi/180), tan(25*pi/180)),
#'                        method = "fmm3d", lithstack = L)
#'
#' }
#'
#' @export

excesstopography <- function(dem, threshold_slope, method = "fsm2d",
                             lithstack = NULL) {
  # Input validation
  dem <- check_grid(dem, "dem")
  methods <- c("fsm2d", "fmm2d", "fmm3d")
  if (!(is.character(method) && length(method) == 1 &&
          !is.na(pmatch(method, methods)))) {
    stop("'method' must be one of ", paste0("'", methods, "'", collapse = ", "),
         ".", call. = FALSE)
  }
  method <- methods[pmatch(method, methods)]

  # Preallocate output
  ext <- dem

  # Get DEM input
  dem <- get_grid_data(dem)
  n <- length(dem$z)

  if (method == "fmm3d") {
    if (is.null(lithstack)) {
      stop("'lithstack' is required for method 'fmm3d'.", call. = FALSE)
    }
    if (inherits(lithstack, "PackedSpatRaster")) {
      lithstack <- terra::unwrap(lithstack)
    }
    if (!inherits(lithstack, "SpatRaster")) {
      stop("'lithstack' must be a SpatRaster.", call. = FALSE)
    }
    if (!(is.numeric(threshold_slope) && !anyNA(threshold_slope) &&
            length(threshold_slope) == terra::nlyr(lithstack))) {
      stop("For method 'fmm3d', 'threshold_slope' must be a numeric vector ",
           "with one value per layer of 'lithstack' (", terra::nlyr(lithstack),
           ").", call. = FALSE)
    }
    if (!isTRUE(terra::compareGeom(ext, lithstack, stopOnError = FALSE))) {
      stop("'lithstack' must be aligned with 'dem'.", call. = FALSE)
    }
    # One row per cell and one column per layer. The layers of a cell must be
    # stored next to each other
    lith <- as.vector(t(terra::values(lithstack, mat = TRUE)))
    result <- .C(
      "wrap_excesstopography_fmm3d",
      outputR = single(n),
      demR = as.single(dem$z),
      lithR = as.single(lith),
      thresholdR = as.single(threshold_slope),
      cellsizeR = as.single(dem$cellsize),
      dimsR = as.integer(dem$dims),
      nlayersR = as.integer(length(threshold_slope)),
      NAOK = TRUE
    )$outputR
    terra::values(ext) <- as.numeric(result)
    return(ext)
  }

  if (!is.null(lithstack)) {
    stop("'lithstack' can only be used with method 'fmm3d'.", call. = FALSE)
  }

  # Pass grids to libtopotoolbox
  if (is.numeric(threshold_slope) && length(threshold_slope) == 1) {
    threshold_grid <- rep(threshold_slope, n)
  } else if (inherits(threshold_slope, "SpatRaster") ||
               inherits(threshold_slope, "PackedSpatRaster")) {
    threshold_slope <- check_grid(threshold_slope, "threshold_slope")
    if (!isTRUE(terra::compareGeom(ext, threshold_slope,
                                   stopOnError = FALSE))) {
      stop("'threshold_slope' must be aligned with 'dem'.", call. = FALSE)
    }
    threshold_grid <- get_grid_data(threshold_slope)$z
  } else {
    stop("'threshold_slope' must be a single number or a SpatRaster.",
         call. = FALSE)
  }

  output <- single(n)
  result <- .C(
    .excesstopography_routine(method),
    outputR = as.single(output),
    demR = as.single(dem$z),
    thresholdR = as.single(threshold_grid),
    cellsizeR = as.single(dem$cellsize),
    dimsR = as.integer(dem$dims),
    NAOK = TRUE
  )$outputR

  terra::values(ext) <- as.numeric(result)
  return(ext)
}

# Name of the C routine of a two-dimensional method
.excesstopography_routine <- function(method) {
  switch(method,
         fsm2d = "wrap_excesstopography",
         fmm2d = "wrap_excesstopography_fmm2d",
         stop("No routine for method '", method, "'.", call. = FALSE))
}
