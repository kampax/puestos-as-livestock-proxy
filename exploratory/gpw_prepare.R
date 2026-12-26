# gpw_prepare.R - Clip the Global Pasture Watch GLD-1km rasters to the study area.
# Only needed to rebuild GPW/*_puna.tif. Download the 2018 sheep and goat density layers from
# Zenodo (10.5281/zenodo.17490692, 10.5281/zenodo.17490112) and run:
#   Rscript exploratory/gpw_prepare.R path/to/sheep_2018.tif path/to/goats_2018.tif
library(terra)
a <- commandArgs(FALSE); root <- file.path(dirname(sub("^--file=", "", grep("^--file=", a, value = TRUE))), "..")
f <- commandArgs(TRUE); stopifnot(length(f) == 2, file.exists(f))
sa <- makeValid(vect(file.path(root, "Study area", "StudyArea_edited.shp")))
for (i in 1:2) {
  r <- rast(f[i]); v <- project(sa, crs(r))
  writeRaster(crop(r, v), file.path(root, "GPW", c("gpw_sheep_2018_puna.tif", "gpw_goats_2018_puna.tif")[i]),
              overwrite = TRUE, gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2"))
}
