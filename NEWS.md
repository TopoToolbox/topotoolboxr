# topotoolboxr 0.0.1

## Grids

* Grids are terra `SpatRaster`s. There is no separate grid class. The new
  `check_grid()` tests that a raster has a single layer, square cells, a
  projected coordinate reference system and values in memory. All functions
  call it.
* New functions for grids: `min_filter()`, `max_filter()`,
  `gradient_secondorder()`, `imageschs()` (a hillshade colored by a second
  grid, in base graphics), `excesstopography()` with the fast marching method
  (`"fmm2d"`) and with lithological layers (`"fmm3d"`).
* `slope()` (in tangent, degrees, radians, percent or sine) and `aspect()`
  (compass bearing of the downslope direction, optionally classified) are
  computed from `gradient_secondorder()`.

## Flow networks

* `FLOWobj(dem, method = "dinf")` computes D-infinity flow directions
  (Tarboton, 1997): the flow of a cell is split between the two neighbors that
  enclose the steepest descent direction. Flats are routed along the shortest
  path to their sills. The object stores the proportion of the flow along each
  edge in `fraction`. `flowacc()`, `dependencemap()`, `influencemap()`,
  `getoutlets()` and `removeedgeeffects()` accept it. `STREAMobj()`,
  `drainagebasins()`, `flowdistance()` and `snap2stream(alongflow = )` need
  one downstream neighbor per cell and stop with an error. `libtopotoolbox`
  does not build the D-infinity routines by default, so they are compiled
  through `src/tt_dinf.c`.

* `FLOWobj()` stores flow directions as an edge list. New functions:
  `flowacc()`, `drainagebasins()` (outlets as cells, coordinates, a
  `STREAMobj` or a stream order), `getoutlets()`, `dependencemap()`,
  `influencemap()` and `flowdistance()`.

## Stream networks

* `STREAMobj2list()` divides a network into a list of `STREAMobj`s: by
  outlets, channelheads, tributaries, reaches of a maximum length, labels or
  split locations (as `STREAMobj2cell` in MATLAB TopoToolbox). The attributes
  `nodes` (and `order` for tributaries) give the indices into the node
  attribute lists. Tributaries here partition the edges of the network.
* `smooth()` smooths a node attribute list along a `STREAMobj`, by
  constrained regularization (`K`, `nstribs`, `weights`, `breaks`,
  `distance`) or a three-point moving average. It is an S3 generic. Other
  objects go to `stats::smooth()`. The `positive` and `split` options of
  MATLAB are not implemented. `Matrix` is now imported.
* `mapfromnal()` maps a node attribute list to the grid: each cell takes the
  value of the first stream node downstream (D8) or the flow-weighted mean of
  the stream nodes it drains to (D-infinity).

* New class `STREAMobj` with the nodes of the network in `IXgrid`, the
  cell numbers of the grid that it was derived from. It comes with
  `streampoi()`, `streamorder()`, `subgraph()`, `trunk()`, `chitransform()`,
  `ksn()`, `imposemin()`, `lowerenv()`, `plotdz()`, `plotc()`,
  `snap2stream()`, `STREAMobj2SpatVector()` (as flexible as
  `STREAMobj2mapstruct` and `STREAMobj2geotable` in MATLAB),
  `STREAMobj2SpatRaster()` and more.
* `knickpointfinder()` finds knickpoints in river profiles by fitting
  `lowerenv()` and relaxing the convexity at the largest offsets, as the
  MATLAB function of the same name. It returns the fitted profile and the
  knickpoints as a data frame or a `SpatVector`.

## Documentation

* New vignette `vignette("topotoolboxr")`: a walk through a typical analysis
  on the Big Tujunga DEM. `?topotoolboxr` lists the functions by topic. The
  package has a pkgdown configuration (`_pkgdown.yml`) for a website.
* Several help pages that carried only a function name as the title have a
  descriptive title now.

* The example DEM is available as the data set `srtm_bigtujunga30m_utm11` only.
  The GeoTIFF of the same DEM is no longer installed (it was a duplicate of
  the data set and made up a third of the installed size). Its source is
  `data-raw/srtm_bigtujunga30m_utm11.tif` in the repository.

## Bug fixes

* `fillsinks()` and `FLOWobj()` accept boundary conditions given as a matrix
  that has the dimensions of the DEM.
* `flow_routing_d8_carve()` used the default boundary conditions for the
  distance transform of the flats and ignored `bc` there. With user-defined
  boundary conditions, it now gives the same flow directions as `FLOWobj()`.
* Attaching topotoolboxr no longer attaches colorspace, which masked
  `terra::RGB`. The unused dependency on OpenImageR was removed.

## Build

* libtopotoolbox was updated to the tag `2026-W43` (commit `9cf8c75`).
