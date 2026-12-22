#' Smooth a node-attribute list of a stream network
#'
#' @description
#' Elevations along stream networks are often scattered, because of data
#' artifacts or errors. \code{smooth} smooths a node-attribute list, usually
#' the elevations, along a \code{STREAMobj}. It is the simple first step
#' towards constrained regularized smoothing (\code{crs} in TopoToolbox for
#' MATLAB), which would keep the profile from rising in the downstream
#' direction.
#'
#' \code{smooth} is a generic function. For anything that is not a
#' \code{STREAMobj}, it calls \code{\link[stats]{smooth}} (Tukey's running
#' median smoothers) of the \code{stats} package.
#'
#' @aliases smooth.STREAMobj smooth.default
#' @usage
#' smooth(x, ...)
#'
#' \method{smooth}{STREAMobj}(
#'   x,
#'   z,
#'   ...,
#'   K = 10,
#'   method = c("regularization", "movmean"),
#'   nstribs = TRUE,
#'   weights = NULL,
#'   breaks = NULL,
#'   distance = NULL,
#'   transform = c("none", "log"),
#'   offset = 0
#' )
#'
#' \method{smooth}{default}(x, ...)
#'
#' @param x STREAMobj
#'
#' @param z numeric or SpatRaster
#'
#' A node-attribute list (a vector with one value per node) or a grid that
#' is aligned with the stream network, for example the DEM. Missing values are
#' allowed if \code{method = "regularization"}: they are ignored and replaced
#' by values from their neighbors.
#'
#' @param ... Not used. They make the following arguments named.
#'
#' @param K numeric, optional
#'
#' The stiffness penalty of the regularization, a positive number. The larger
#' it is, the smoother the result. Default is 10.
#'
#' @param method character, optional
#'
#' \code{"regularization"} (default) or \code{"movmean"}. The latter is a
#' three-point moving average and has no further options.
#'
#' @param nstribs logical, optional
#'
#' Only for \code{"regularization"}. If \code{TRUE} (default), the stiffness
#' is relaxed at the confluences of short tributaries, so that the junction
#' does not bend the main stream.
#'
#' @param weights numeric or SpatRaster, optional
#'
#' Only for \code{"regularization"}. A node-attribute list or grid with
#' weights of the values, which must not be negative. Nodes with a large weight
#' stay closer to their original value. The default is a weight of one for
#' all nodes. The weights are scaled so that their mean is one and they
#' multiply the residuals, so the squared weights enter the least squares.
#'
#' @param breaks numeric, optional
#'
#' Only for \code{"regularization"}. Cell numbers of the grid from which the
#' stream network was derived, at which the stiffness is relaxed, for example
#' the locations of knickpoints.
#'
#' @param distance numeric, optional
#'
#' Only for \code{"regularization"}. A node-attribute list with the distance
#' along the stream network, if it is not the flow distance
#' \code{stream_distance(x)} to the outlet.
#'
#' @param transform character, optional
#'
#' \code{"none"} (default) or \code{"log"}. With \code{"log"}, the logarithm
#' of \code{z + offset} is smoothed and the result is transformed back, so
#' that the smoothed values are always greater than \code{-offset}. This is
#' meant for quantities that cannot be negative and change multiplicatively,
#' like the channel steepness \code{\link{ksn}}. Stiffness and fidelity then
#' refer to relative changes, so \code{K} needs to be tuned again. The result
#' is a geometric (median-like) smooth, not an arithmetic one. Values with
#' \code{z + offset <= 0} are treated as missing, with a warning.
#'
#' @param offset numeric, optional
#'
#' A constant added to \code{z} before the logarithm is taken and subtracted
#' after the back transformation. Default is \code{0}. Only used if
#' \code{transform = "log"}.
#'
#' @return numeric
#'
#' A node-attribute list with the smoothed values.
#'
#' @details
#' The regularization method follows Schwanghart and Scherler (2017), Eq.
#' A6-A10. It finds the values that are the least squares fit to \code{z}
#' under a penalty on the second derivative along the network, which is
#' weighted by \code{K}. The least squares problem is sparse and is solved with
#' the \code{Matrix} package. Unlike the MATLAB function, it has no option
#' \code{positive}, which constrains the result to positive values, and no
#' option for processing the drainage basins in parallel.
#'
#' @references
#' Schwanghart, W., Scherler, D. (2017): Bumps in river profiles: uncertainty
#' assessment and smoothing using quantile regression techniques. Earth Surface
#' Dynamics, 5, 821-839. \doi{10.5194/esurf-5-821-2017}
#'
#' @seealso \code{\link{stream_gradient}}, \code{\link{imposemin}},
#' \code{\link{knickpointfinder}}, \code{\link{STREAMobj2list}}
#'
#' @examples
#' data(srtm_bigtujunga30m_utm11)
#' DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
#' FD <- FLOWobj(DEM)
#' S <- trunk(klargestconncomps(STREAMobj(FD, threshold = 1000)))
#' z <- terra::values(DEM, mat = FALSE)[S$IXgrid]
#' zs <- smooth(S, z, K = 100)
#' plotdz(S, z, col = "grey")
#' plotdz(S, zs, add = TRUE)
#'
#' @export
smooth <- function(x, ...) {
  UseMethod("smooth")
}

#' @export
smooth.default <- function(x, ...) {
  stats::smooth(x, ...)
}

#' @export
smooth.STREAMobj <- function(x, z, ..., K = 10,
                             method = c("regularization", "movmean"),
                             nstribs = TRUE, weights = NULL, breaks = NULL,
                             distance = NULL, transform = c("none", "log"),
                             offset = 0) {
  if (...length() > 0) {
    stop("Unused argument(s). The arguments after 'z' must be named.",
         call. = FALSE)
  }
  if (missing(z)) {
    stop("'z' is missing.", call. = FALSE)
  }
  method <- match.arg(method)
  if (!(is.numeric(K) && length(K) == 1 && !is.na(K) && K > 0)) {
    stop("'K' must be a positive number.", call. = FALSE)
  }
  if (!(is.logical(nstribs) && length(nstribs) == 1 && !is.na(nstribs))) {
    stop("'nstribs' must be TRUE or FALSE.", call. = FALSE)
  }
  transform <- match.arg(transform)
  z <- as.numeric(ezgetnal(x, z))
  if (transform == "log") {
    if (!(is.numeric(offset) && length(offset) == 1 && is.finite(offset))) {
      stop("'offset' must be a single number.", call. = FALSE)
    }
    zz <- z + offset
    bad <- !is.na(zz) & zz <= 0
    if (any(bad)) {
      warning(sum(bad), " values are not greater than -offset. They are ",
              "treated as missing.", call. = FALSE)
      zz[bad] <- NA
    }
    return(exp(.smooth_nal(x, log(zz), K, method, nstribs, weights, breaks,
                           distance)) - offset)
  }
  .smooth_nal(x, z, K, method, nstribs, weights, breaks, distance)
}

.smooth_nal <- function(x, z, K, method, nstribs, weights, breaks, distance) {
  nr <- length(z)
  src <- x$source + 1L
  tgt <- x$target + 1L
  cs <- x$cellsize

  if (method == "movmean") {
    return(.smooth_movmean(x, z, src, tgt, cs))
  }

  w <- NULL
  if (!is.null(weights)) {
    w <- as.numeric(ezgetnal(x, weights))
    if (anyNA(w) || any(w < 0)) {
      stop("'weights' must not be negative or missing.", call. = FALSE)
    }
  }
  # Missing values get no weight. Their values do not matter.
  inan <- is.na(z)
  if (any(inan)) {
    w <- if (is.null(w)) as.numeric(!inan) else w * !inan
    z[inan] <- 0
  }
  if (!is.null(w) && sum(w) == 0) {
    stop("There are no values to smooth: all weights are zero or the values ",
         "are missing.", call. = FALSE)
  }
  d <- if (is.null(distance)) {
    stream_distance(x, "from_outlet")
  } else {
    as.numeric(ezgetnal(x, distance))
  }

  if (nr <= 2) {
    return(z)
  }

  # Second derivative at each node that has an upstream and a downstream
  # neighbor. The three nodes of each stencil are (down, mid, up).
  nxt <- integer(nr)
  nxt[src] <- tgt
  has <- nxt[tgt] > 0L
  up <- src[has]
  mid <- tgt[has]
  down <- nxt[mid]

  # Do not stiffen the confluences of short tributaries
  drop <- logical(length(mid))
  if (nstribs) {
    dd <- stream_distance(x, "max_from_ch")
    drop <- (dd[mid] - dd[up]) >= (sqrt(2 * cs^2) + cs / 2)
  }
  if (!is.null(breaks)) {
    if (!is.numeric(breaks)) {
      stop("'breaks' must be cell numbers.", call. = FALSE)
    }
    drop <- drop | (x$IXgrid %in% breaks)[mid]
  }
  up <- up[!drop]
  mid <- mid[!drop]
  down <- down[!drop]

  m <- length(mid)
  if (m == 0) {
    return(z)
  }
  d1 <- d[down]
  d2 <- d[mid]
  d3 <- d[up]
  if (any(!(d3 > d2 & d2 > d1), na.rm = TRUE) || anyNA(c(d1, d2, d3))) {
    stop("The distances along the network must increase upstream.",
         call. = FALSE)
  }
  vals <- c(2 / ((d2 - d1) * (d3 - d1)),
            -2 / ((d3 - d2) * (d2 - d1)),
            2 / ((d3 - d2) * (d3 - d1)))
  if (!all(is.finite(vals))) {
    stop("The distances along the network must increase upstream.",
         call. = FALSE)
  }
  Asd <- Matrix::sparseMatrix(i = rep(seq_len(m), 3), j = c(down, mid, up),
                              x = vals, dims = c(m, nr))

  # Balance the fidelity and the stiffness
  F <- K * sqrt(nr / m) * cs^2
  C <- rbind(Matrix::Diagonal(nr), F * Asd)
  b <- c(z, numeric(m))
  if (!is.null(w)) {
    wd <- c(w / sum(w) * nr, rep(1, m))
    C <- Matrix::Diagonal(x = wd) %*% C
    b <- wd * b
  }
  zs <- tryCatch(
    as.numeric(Matrix::solve(Matrix::crossprod(C), Matrix::crossprod(C, b))),
    error = function(e) {
      stop("The smoothing problem is singular: parts of the network have no ",
           "values to fit. With transform = \"log\", values that are not ",
           "greater than -offset count as missing, so try a larger 'offset'.",
           call. = FALSE)
    }
  )
  zs
}

# Three-point moving average along the network. The gradient of the node and
# the mean gradient of its upstream neighbors give the neighbor values.
.smooth_movmean <- function(x, z, src, tgt, cs) {
  g <- stream_gradient(x, z)
  nr <- length(z)
  mean_up <- numeric(nr)
  if (length(src) > 0) {
    sums <- rowsum(g[src], tgt)
    cnt <- tabulate(tgt, nbins = nr)
    idx <- as.integer(rownames(sums))
    mean_up[idx] <- sums[, 1] / cnt[idx]
  }
  (3 * z - g * cs + mean_up * cs) / 3
}
