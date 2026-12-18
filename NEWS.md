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

## Flow networks

* `FLOWobj()` stores flow directions as an edge list. New functions:
  `flowacc()`, `drainagebasins()` (outlets as cells, coordinates, a
  `STREAMobj` or a stream order), `getoutlets()`, `dependencemap()`,
  `influencemap()` and `flowdistance()`.

## Stream networks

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
