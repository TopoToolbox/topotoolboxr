#' topotoolboxr: R Interface to TopoToolbox
#'
#' Tools for the analysis of digital elevation models (DEMs) and the river
#' networks that they contain. The package wraps the \code{libtopotoolbox} C
#' library and follows the function names and concepts of the MATLAB toolbox
#' TopoToolbox 3 and the Python package pytopotoolbox.
#'
#' @section Getting started:
#' The vignette walks through a typical analysis, from a DEM to flow
#' directions, stream networks, drainage basins, river profiles and
#' knickpoints: \code{vignette("topotoolboxr")}. Grids are \code{terra}
#' \code{SpatRaster} objects with a single layer, square cells and a projected
#' coordinate reference system, see \code{\link{check_grid}}.
#'
#' @section Grids:
#' \code{\link{hillshade}}, \code{\link{imageschs}}, \code{\link{plotdem}},
#' \code{\link{gradient8}}, \code{\link{gradient_secondorder}},
#' \code{\link{slope}}, \code{\link{aspect}},
#' \code{\link{min_filter}}, \code{\link{max_filter}},
#' \code{\link{inpaintnans}},
#' \code{\link{fillsinks}}, \code{\link{reconstruct}},
#' \code{\link{excesstopography}},
#' \code{\link{aggregate_grid}}, \code{\link{get_gem15}}
#'
#' @section Flow networks:
#' \code{\link{FLOWobj}}, \code{\link{flowacc}}, \code{\link{flowdistance}},
#' \code{\link{drainagebasins}}, \code{\link{getoutlets}},
#' \code{\link{dependencemap}}, \code{\link{influencemap}},
#' \code{\link{mapfromnal}}, \code{\link{vertdistance2stream}}
#'
#' @section Stream networks:
#' \code{\link{STREAMobj}}, \code{\link{streampoi}},
#' \code{\link{streamorder}}, \code{\link{snap2stream}},
#' \code{\link{subgraph}}, \code{\link{trunk}},
#' \code{\link{klargestconncomps}}, \code{\link{plotc}},
#' \code{\link{plotdz}}, \code{\link{STREAMobj2SpatVector}},
#' \code{\link{STREAMobj2SpatRaster}}, \code{\link{STREAMobj2list}},
#' \code{\link{modify}}, \code{\link{nal_selectors}}, \code{\link{tribdir}}
#'
#' @section River profiles:
#' \code{\link{imposemin}}, \code{\link{lowerenv}},
#' \code{\link{knickpointfinder}}, \code{\link{chitransform}},
#' \code{\link{ksn}}, \code{\link{stream_gradient}}, \code{\link{smooth}},
#' \code{\link{zerobaselevel}}, \code{\link{mnoptim}}
#'
#' @section Citation:
#' If you use this package, please cite Kearney et al. (2026), see
#' \code{citation("topotoolboxr")}.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib topotoolboxr, .registration = TRUE, .fixes = "C_"
## usethis namespace: end
NULL
