#' Check whether multiple objects are aligned
#'
#' @description
#' `validate_alignment` checks that the objects have the same
#' `shape` attribute and, if coordinate information is available, the
#' same coordinate system.
#'
#' @param ... matrix | array | SpatRaster | FLOWobj | STREAMobj
#'
#' Objects to test for alignment
#'
#' @return logical
#'
#' \code{TRUE} if the two objects are aligned, \code{FALSE} otherwise
#'
#' @examples
#' \dontrun{
#' M <- matrix(1:25, 5, 5)
#' DEM <- terra::rast(M, crs="EPSG:25833")
#' FD <- FLOWobj(DEM)
#' print(validatealignment(M, DEM, FD))
#' }
#'
#' @export
validatealignment <- function(...) {
  args <- list(...)
  # Objects that store their grid in a raster are compared by that raster
  args <- lapply(args, function(a) {
    if (inherits(a, "FLOWobj") || inherits(a, "STREAMobj")) a$raster else a
  })
  is_ras <- vapply(args, inherits, logical(1), "SpatRaster")
  idx_ini <- if (any(is_ras)) which(is_ras)[1] else 1
  ini <- args[[idx_ini]]
  args <- args[-idx_ini]
  check <- logical(length(args))

  for (idx in seq_along(args)) {
    if (inherits(args[[idx]], "SpatRaster") && inherits(ini, "SpatRaster")) {
      check[idx] <- terra::compareGeom(ini, args[[idx]], stopOnError = FALSE)
    } else {
      check[idx] <- all(dim_cr(ini) == dim_cr(args[[idx]]))
    }
  }
  all(check)
}
