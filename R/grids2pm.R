#' Convert several grids to a predictor matrix
#'
#' The function organises all input grid values columnwise into a matrix. It
#' then identifies rows (i.e. shared pixels) that contain \code{NA} values and
#' removes them. Note that all input grids must match in terms of spatial
#' extent and resolution.
#'
#' @param \dots \code{SpatRaster} grids to be processed. The argument names
#' are used as the names of the columns.
#' @return A \code{list} with \code{X}, the predictor matrix (i.e.
#' column-wise organised grid values pruned from NA-values), \code{ix}, an
#' index vector indicating the positions of the NA-free values in the original
#' grids (1-based, in row-major order), and \code{txt}, the names of the
#' input grids.
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' ## gradient and logarithm of flow accumulation
#' G <- gradient8(DEM)
#' A <- log(flow_accumulation(FLOWobj(DEM)))
#' ## build predictor matrix
#' P <- grids2pm(gradient = G, logflow = A)
#' ## normalise values
#' P$X <- scale(P$X)
#' ## do simple cluster analysis
#' km <- kmeans(x = P$X, centers = 5)
#' ## assign cluster values to a new grid and plot it
#' landforms <- DEM
#' terra::values(landforms) <- NA
#' terra::values(landforms)[P$ix] <- km$cluster
#' plot(landforms)
#' @author Michael Dietze, Wolfgang Schwanghart
#' @export grids2pm
grids2pm <- function(...) {

  ## CHECKS OF INPUT DATA -----------------------------------------------------

  ## extract contained objects
  L <- list(...)

  ## check input data sets for object type
  if (length(L) == 0) {
    stop("No grids provided!", call. = FALSE)
  }
  for (i in seq_along(L)) {
    if (!inherits(L[[i]], "SpatRaster")) {
      stop(paste0("Input ", i, " (", names(L)[i], ") is not a SpatRaster!"),
           call. = FALSE)
    }
  }

  ## check input data for matching extent and grid size
  L_ext <- lapply(X = L, FUN = terra::ext)
  L_res <- lapply(X = L, FUN = terra::res)

  ## test all data sets
  for (i in seq_along(L)[-1]) {
    ## test matching extent
    if(L_ext[[1]] != L_ext[[i]]) {
      stop(paste("Extents of", names(L)[1], "and",
                 names(L)[i], "do not match!"))
    }

    ## test matching resolution
    if(any(L_res[[1]] != L_res[[i]]) == TRUE) {
      stop(paste("Resolutions of", names(L)[1], "and",
                 names(L)[i], "do not match!"))
    }
  }

  ## DO THE ANALYSIS ----------------------------------------------------------

  ## organise input data values as columnwise bind matrix
  X <- do.call(cbind, lapply(X = L, FUN = function(L) {terra::values(L)[, 1]}))

  ## create row index
  ix <- 1:nrow(X)

  ## identify non-NA values
  I <- apply(X = X, MARGIN = 1, FUN = function(x) {!any(is.na(x))})

  ## remove NA-cases
  X <- X[I, , drop = FALSE]

  ## collect indices
  ix <- ix[I]

  ## RETURN OUTPUT ------------------------------------------------------------

  ## return output
  return(list(X = X,
              ix = ix,
              txt = names(L)))
}
