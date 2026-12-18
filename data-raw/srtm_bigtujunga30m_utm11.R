# Creates data/srtm_bigtujunga30m_utm11.rda from the GeoTIFF in this folder.
# Run it from the root of the package. The GeoTIFF is the 30 m SRTM elevation
# model of the Big Tujunga catchment, California (USGS SRTM), in UTM zone 11N
# (EPSG:32611). It is not installed with the package (see .Rbuildignore).

dem <- terra::rast("data-raw/srtm_bigtujunga30m_utm11.tif")
srtm_bigtujunga30m_utm11 <- terra::wrap(dem)
save(srtm_bigtujunga30m_utm11,
     file = "data/srtm_bigtujunga30m_utm11.rda",
     compress = "bzip2")
