#' Optimize the m/n ratio by cross-validation
#'
#' @description
#' \code{mnoptim} finds the m/n ratio (concavity) for which the elevations of
#' a stream network are best described by a linear function of the
#' \eqn{\chi}-transformed coordinate (Perron and Royden, 2013). The ratio is
#' chosen by minimizing a cross-validation loss. The folds are the drainage
#' basins, i.e. the connected components of the stream network, so that the
#' ratio has to explain basins that were not used to fit the slope.
#'
#' @details
#' All elevations are set relative to the outlet of their basin
#' (\code{\link{zerobaselevel}}), so that \eqn{\chi} and elevation are both
#' zero at the outlets and the relation is a line through the origin,
#' \eqn{z = b \chi}. For a given ratio \code{mn} and for each basin in turn,
#' the slope \eqn{b} is fitted by least squares to all other basins. It is
#' then used to predict the elevations of the held-out basin. The loss is the
#' root mean square error of these predictions over all nodes. This is
#' leave-one-basin-out cross-validation, which is deterministic, so no random
#' seed is needed.
#'
#' The ratio is searched in two steps. The loss is first evaluated on a
#' regular grid of \code{ngrid} values in \code{mnrange}. The interval around
#' the best grid value is then refined with \code{\link[stats]{optimize}}.
#' All evaluated ratios are returned, so that the loss curve can be plotted.
#' If the loss has several minima, the grid decides which of them is refined.
#'
#' Only the ratio m/n enters the \eqn{\chi}-transformation, so m and n cannot
#' be determined separately. The reference area \code{a0} rescales
#' \eqn{\chi} and does not change the optimal ratio.
#'
#' The ratio can only be identified if the basins differ, e.g. in their
#' tributary structure. Cross-validation needs at least two basins. With a
#' single basin, use \code{crossval = FALSE}. The loss is then the root mean
#' square error of the fit to the whole network. It is not validated, so it
#' favours ratios that fit the noise.
#'
#' @param s STREAMobj
#'
#' @param dem SpatRaster, matrix or vector
#'
#' Elevations, as a grid aligned with the STREAMobj or as a node attribute
#' list.
#'
#' @param a SpatRaster, matrix or vector
#'
#' Upslope area in pixels, for example from \code{\link{flowacc}}, as a grid
#' or as a node attribute list.
#'
#' @param mnrange numeric vector of length 2, optional
#'
#' Range of the ratio to search. Defaults to \code{c(0.1, 1)}.
#'
#' @param crossval logical, optional
#'
#' Use leave-one-basin-out cross-validation? Defaults to \code{TRUE}.
#'
#' @param ngrid integer, optional
#'
#' Number of values of the first, regular search. Defaults to 11.
#'
#' @param tol numeric, optional
#'
#' Absolute tolerance of the ratio in the refinement. Defaults to 1e-4.
#'
#' @param a0 numeric, optional
#'
#' Reference area, see \code{\link{chitransform}}. It does not change the
#' result.
#'
#' @return list with the elements
#' \describe{
#'   \item{mn}{the optimal ratio.}
#'   \item{loss}{the root mean square error at \code{mn}, in the units of
#'   \code{dem}.}
#'   \item{curve}{data frame with the evaluated ratios (\code{mn}, in
#'   ascending order) and the loss (\code{loss}).}
#'   \item{crossval}{whether cross-validation was used.}
#'   \item{nbasins}{the number of basins.}
#' }
#'
#' @references
#' Perron, J. T., and Royden, L. (2013). An integral approach to bedrock river
#' profile analysis. Earth Surface Processes and Landforms, 38, 570-576.
#'
#' @seealso \code{\link{chitransform}}, \code{\link{zerobaselevel}},
#' \code{\link{conncomps}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' A <- flowacc(FD)
#' S <- STREAMobj(FD, threshold = 1000)
#' res <- mnoptim(S, DEM, A)
#' res$mn
#' plot(res$curve, type = "b", xlab = "m/n", ylab = "RMSE (m)")
#'
#' @export
mnoptim <- function(s, dem, a, mnrange = c(0.1, 1), crossval = TRUE,
                    ngrid = 11, tol = 1e-4, a0 = 1e6) {
  if (!inherits(s, "STREAMobj")) {
    stop("'s' must be a STREAMobj.", call. = FALSE)
  }
  if (!is.numeric(mnrange) || length(mnrange) != 2 || anyNA(mnrange) ||
        any(mnrange <= 0) || mnrange[1] >= mnrange[2]) {
    stop("'mnrange' must be two positive numbers in increasing order.",
         call. = FALSE)
  }
  if (!isTRUE(crossval) && !isFALSE(crossval)) {
    stop("'crossval' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(ngrid) || length(ngrid) != 1 || ngrid < 3) {
    stop("'ngrid' must be a single number of at least 3.", call. = FALSE)
  }

  z <- as.numeric(zerobaselevel(s, dem))
  area <- as.numeric(ezgetnal(s, a))
  if (anyNA(z) || anyNA(area)) {
    stop("'dem' and 'a' must not contain missing values on the stream ",
         "network.", call. = FALSE)
  }
  if (!any(z != 0)) {
    stop("The stream network has no relief.", call. = FALSE)
  }

  # nodes that are not connected to an outlet (e.g. isolated nodes) have the
  # label 0 and are ignored
  cc <- conncomps(s)
  keep <- cc > 0
  nb <- length(unique(cc[keep]))
  if (crossval && nb < 2) {
    stop("Cross-validation is not possible: the stream network has only one ",
         "basin. Use 'crossval = FALSE'.", call. = FALSE)
  }
  cc <- match(cc, sort(unique(cc[keep])))

  loss_fun <- function(mn) {
    chi <- chitransform(s, area, a0 = a0, mn = mn, correctcellsize = TRUE)
    sxy <- as.vector(rowsum((z * chi)[keep], cc[keep]))
    sxx <- as.vector(rowsum((chi * chi)[keep], cc[keep]))
    szz <- as.vector(rowsum((z * z)[keep], cc[keep]))
    if (crossval) {
      # slope fitted without basin k, applied to basin k
      b <- (sum(sxy) - sxy) / (sum(sxx) - sxx)
    } else {
      b <- rep(sum(sxy) / sum(sxx), nb)
    }
    sse <- szz - 2 * b * sxy + b^2 * sxx
    sqrt(max(sum(sse), 0) / sum(keep))
  }

  grid <- seq(mnrange[1], mnrange[2], length.out = ngrid)
  lg <- vapply(grid, loss_fun, numeric(1))
  if (anyNA(lg) || any(!is.finite(lg))) {
    stop("The loss could not be calculated for all values of 'mnrange'. ",
         "A basin may have no nodes with chi larger than 0.", call. = FALSE)
  }
  ibest <- which.min(lg)
  lo <- grid[max(ibest - 1L, 1L)]
  hi <- grid[min(ibest + 1L, ngrid)]
  ev <- list(mn = grid, loss = lg)
  opt <- stats::optimize(function(x) {
    l <- loss_fun(x)
    ev$mn <<- c(ev$mn, x)
    ev$loss <<- c(ev$loss, l)
    l
  }, interval = c(lo, hi), tol = tol)
  curve <- data.frame(mn = ev$mn, loss = ev$loss)
  curve <- curve[order(curve$mn), , drop = FALSE]
  rownames(curve) <- NULL

  # optimize does not evaluate the end points, so keep the best value found
  ib <- which.min(curve$loss)
  list(mn = curve$mn[ib], loss = curve$loss[ib], curve = curve,
       crossval = crossval, nbasins = nb)
}
