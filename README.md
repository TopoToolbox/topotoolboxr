# topotoolboxr

<p align="center">
  <img src="man/figures/topotoolboxr_badge_small.png"
       width="250"
       alt="topotoolboxr logo">
</p>

`topotoolboxr` is an R-package for the analysis of
digital elevation models (DEMs). It is intended to
provide similar functionalities as the MATLAB version
[TopoToolbox 3](http://github.com/TopoToolbox/topotoolbox3) and the Python version [pytopotoolbox](http://github.com/TopoToolbox/pytopotoolbox).

# Reference

`topotoolboxr` relies on the [libtopotoolbox](https://topotoolbox.github.io/libtopotoolbox/) C-library. If you use this software in your work, please cite the accompanying paper:

Kearney, W.S., Aarnau, G., Bringezu, T., Dietze, M., Gailleton, B., Lamprecht, A.-L., Lenz, K., Ott, R., Scherler, D., Steer, P., Schwanghart, W. (2026): TopoToolbox 3, a laboratory for quantitative geomorphology, **Earth Surface Dynamics**, 14, 865–885. DOI: [10.5194/esurf-14-865-2026](http://dx.doi.org/10.5194/esurf-14-865-2026)

# Quick start

```r
library(topotoolboxr)
data(srtm_bigtujunga30m_utm11)

DEM <- terra::unwrap(srtm_bigtujunga30m_utm11) # a terra SpatRaster
FD  <- FLOWobj(DEM)                    # flow directions
A   <- flowacc(FD)           # upslope area (pixels)
S   <- STREAMobj(FD, threshold = 1000) # stream network

plot(DEM)
plot(S, add = TRUE, col = "blue")

order <- streamorder(S)                # node attribute list
plotc(S, order)

chi   <- chitransform(S, A)
plotdz(S, DEM, distance = chi)           # long profile in chi space
```

# Documentation

* **Getting started:** a vignette takes you from a DEM to flow directions,
  stream networks, drainage basins, river profiles and knickpoints. Read it
  [online](https://topotoolbox.github.io/topotoolboxr/articles/topotoolboxr.html)
  or, after installing the package, run `vignette("topotoolboxr")`.
* **Function reference:** every function has a help page with examples. They
  are listed by topic on the
  [website](https://topotoolbox.github.io/topotoolboxr/reference/index.html)
  and in R with `?topotoolboxr` or `help(package = "topotoolboxr")`.
* **Citation:** `citation("topotoolboxr")`.

# Working with grids

`topotoolboxr` works directly with the `SpatRaster` class of the
[terra](https://rspatial.org/) package. There is no additional grid class: all
functions take a `SpatRaster` and return one, so you can combine them freely
with the functions of terra, for example `terra::crop()`, `terra::project()`
or `terra::writeRaster()`.

The functions require a grid that has a single layer, square cells (identical
resolution in x and y direction) and a projected coordinate reference system.
`check_grid()` tests whether a raster fulfills these requirements and tells
you what to change if it does not. All functions call it internally.

```r
dem <- terra::rast("dem.tif")   # read your own DEM
dem <- check_grid(dem)          # stops with an informative error if needed
```

# Install as user

Currently, the package is only available via its github repository.
To install, use `devtools`.

```
#install.packages("devtools")
library(devtools)
install_github("TopoToolbox/topotoolboxr", build_vignettes = TRUE)
library(topotoolboxr)
```

You can also install it with [`pak`](https://pak.r-lib.org/). The package
includes the C library `libtopotoolbox` as a git submodule, and `pak` fetches
submodules only from `git::` sources, so use the git URL and switch the
submodule option on. The second option builds the vignette.

```
options(pkg.git_submodules = TRUE, pkg.build_vignettes = TRUE)
pak::pak("git::https://github.com/TopoToolbox/topotoolboxr.git")
library(topotoolboxr)
```
The plain reference `pak::pak("TopoToolbox/topotoolboxr")` does not work,
because it downloads GitHub's source archive, which does not contain
submodules.

The following code should now work.
```
DEM <- terra::unwrap(srtm_bigtujunga30m_utm11)
H <- hillshade(DEM)
plot(H, col = grey.colors(256))
```
If you see a hillshade of the Big Tujunga DEM, great!

# Install as a developer

Do you want to contribute to the development of `topotoolboxr`? 
Yes, please. Here's a short introduction on how to get started.

First, fork the main repository and clone it to your local machine.

In R-Studio, install following packages

```
install.packages("devtools")
install.packages("terra")
install.packages("sf")
install.packages(c("roxygen2","usethis", "testthat"))
install.packages('colorspace')
```
Now set the working directory to the cloned topotoolboxr-folder.
```
setwd("~/enter_your_path/topotoolboxr")
```
Run `load_all()` so that R loads the topotoolboxr source code.
This does NOT install the package globally. 
```
library(devtools)
devtools::load_all()
```
You can now edit the code. For example, to open the
hillshade function, enter
```
View(hillshade)
```
Now run `load_all()` again to reflect changes. 
```
devtools::load_all()
```
Any changes to the help text of functions will be written to the
documentation (see folder '\man') using the function `document()`. 
```
devtools::document() 
```
You can now commit and push your edits to your online repository, and
contribute to the main repository.


## Used Tools
- roxigen2
- devtools
