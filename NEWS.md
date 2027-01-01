# topotoolboxr 0.0.1

## Grids

* `get_gem15()` downloads elevation data from GEM-15, Google's near-global
  terrain and surface models with a cell size of 15 m. The extent is given in
  longitude and latitude, or derived from a `SpatRaster`, `SpatVector` or
  `SpatExtent`, and can be enlarged with `buffer`.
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
* `inpaintnans()` fills voids in a grid by Laplace interpolation from the
  surrounding cells. Voids connected to the edges of the grid are not filled.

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

* A second vignette, `vignette("stream-networks")`, shows how to select, divide
  and smooth stream networks.

* `reconstruct()` is the grayscale morphological reconstruction of
  `libtopotoolbox` (Vincent, 1993), by dilation or erosion, with the plain or
  the hybrid algorithm. It is the building block of `fillsinks()` and can find
  h-domes and regional extrema.

## Stream networks

* `STREAMobj2list()` divides a network into a list of `STREAMobj`s: by
  outlets, channelheads, tributaries, reaches of a maximum length, labels or
  split locations (as `STREAMobj2cell` in MATLAB TopoToolbox). The attributes
  `nodes` (and `order` for tributaries) give the indices into the node
  attribute lists. Tributaries here partition the edges of the network.
* `modify()` cuts a network at the nodes of a logical node attribute list and
  returns the node indices in the attribute `nodes`. The criteria of
  MATLAB `modify` are separate functions that return such lists and can be
  combined with `&`, `|` and `!`: `nal_streamorder()`, `nal_distance()`
  (outlet or channelheads), `nal_upstream_of()`, `nal_downstream_of()`,
  `nal_tributary_to()` (any, left or right tributaries; with or without the
  receiving nodes), `nal_clip()` (polygon matrix, `SpatVector` or mask),
  `nal_in_stream()` and `nal_conncomps()`. `tribdir()` gives the side from
  which streams enter confluences. Interactive selection is not available.
* `zerobaselevel()` returns elevations relative to the outlet of each network;
  the base levels are in the attribute `base`.
* `mnoptim()` estimates the m/n ratio by leave-one-basin-out
  cross-validation of the linear relation between elevation and chi. It
  returns the optimal ratio and the loss curve (root mean square error). In
  contrast to MATLAB, it needs no Bayesian optimization and no random folds.
* `smooth()` smooths a node attribute list along a `STREAMobj`, by
  constrained regularization (`K`, `nstribs`, `weights`, `breaks`,
  `distance`) or a three-point moving average. It is an S3 generic. Other
  objects go to `stats::smooth()`. `transform = "log"` smooths the logarithm, for quantities such as `ksn`
  that cannot be negative. The `positive` and `split` options of
  MATLAB are not implemented. `Matrix` is now imported.
* `vertdistance2stream()` (height above nearest drainage, HAND) gives the height of each cell above
  the nearest stream cell along its flow path (height above nearest drainage).
  With a D-infinity FLOWobj it is the fuzzy version (`fHAND` in MATLAB): the
  stream elevation is averaged with the flow fractions. Cells that do not
  drain to the network are `NA`, where MATLAB returns `Inf`.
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
