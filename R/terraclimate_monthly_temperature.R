# Monthly mean air temperature for one year of TerraClimate v1.1, over Africa
# and the native range of An. stephensi (#27)

# The coarse test ground (#27) needs each pixel's monthly mean air temperature,
# T = (tmax + tmin) / 2, the input to the effective growth lookup (#18). As a
# cheap stand-in for full climate data, it uses the 12 months of one year: the
# most recent complete year. TerraClimate's ready-made 1991-2020 and 1981-2010
# climatologies were not usable: on 21 Dec 2026 their files on the server held
# January only (#27).

# The script reads the yearly v1.1 files (1/30 degree) from TerraClimate's
# THREDDS server, through OPeNDAP, for the bounding box of Africa and the native
# range only, so no global file is downloaded.

# The raster keeps every land pixel in the box, unmasked: which pixels belong
# to the domain is decided when the grid is built. Temperatures are not clamped
# to 16-36 C either, since that is the effective growth's choice (README).

# Storage: tmax and tmin come in 0.01 C steps in the yearly files, so their
# mean comes in 0.005 C steps. It is saved exactly as 16-bit integers of 200 T
# (which holds any T within +-163 C), with the scale 0.005 written into the
# file, so terra reads it back in degrees C. The values are rounded to whole
# steps before they are written, because letting the integer conversion do it
# can cut a value off by one step. In terra 1.7.78, values(), extract() and
# global() return degrees C, but minmax() reports the stored integers (200 T).

# Run from the project root (about 2 minutes, reading about 0.4 GB):
#   Rscript R/terraclimate_monthly_temperature.R
# Writes output/rasters/climate/terraclimate_v1.1_tmean_<year>.tif, 12 layers.

library(terra)
library(RNetCDF)
library(readxl)

# africa_countries()
source("R/functions/micro_functions.R")

# the most recent complete year on the server (2026 not yet released on 21 Dec 2026)
year <- 2025

thredds <- "http://thredds.northwestknowledge.net:8080/thredds/dodsC/TERRACLIMATE_ALL/data"
out_dir <- "output/rasters/climate"
out_file <- file.path(out_dir, sprintf("terraclimate_v1.1_tmean_%d.tif", year))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# the box: Africa, and the countries with native records in the WHO MTM data

mtm <- read_xlsx("data/MTM_INVASIVE_VECTOR_SPECIES_20230913.xlsx", sheet = "Data")
codes <- geodata::country_codes()
native_iso2 <- unique(mtm$ISO2[mtm$INVASIVE_STATUS == "native"])
native_iso3 <- codes$ISO3[match(native_iso2, codes$ISO2)]
stopifnot(!anyNA(native_iso3))

world <- geodata::world(level = 0, path = "~/build")
domain_countries <- world[world$GID_0 %in% c(africa_countries(), native_iso3), ]
cat("Native-range countries:", sort(native_iso3), "\n")

# snap the box outwards to the 1/30 degree grid, whose cell edges sit on
# multiples of 1/30 degree
box <- as.vector(ext(domain_countries))
box <- c(floor(box[1] * 30), ceiling(box[2] * 30), floor(box[3] * 30), ceiling(box[4] * 30)) / 30


# read one variable for the box: 12 monthly layers, lon x lat x month

read_box <- function(variable) {
  nc <- open.nc(sprintf("%s/TerraClimate_%s_%d.nc", thredds, variable, year))
  on.exit(close.nc(nc))
  stopifnot(att.get.nc(nc, "NC_GLOBAL", "version") == "v1.1",
            dim.inq.nc(nc, "time")$length == 12)
  lon <- var.get.nc(nc, "lon")
  lat <- var.get.nc(nc, "lat")
  i <- which(lon > box[1] & lon < box[2])
  j <- which(lat > box[3] & lat < box[4])
  values <- var.get.nc(nc, variable,
                       start = c(min(i), min(j), 1),
                       count = c(length(i), length(j), 12),
                       unpack = TRUE, collapse = FALSE)
  # every month must hold data for the same land cells
  land <- apply(!is.na(values), 3, sum)
  if (any(land != land[1]) || land[1] == 0) {
    stop(variable, " ", year, ": land cells per month differ or are missing: ",
         paste(land, collapse = ", "))
  }
  list(values = values, lon = lon[i], lat = lat[j])
}

tmax <- read_box("tmax")
tmin <- read_box("tmin")
stopifnot(identical(tmax$lon, tmin$lon), identical(tmax$lat, tmin$lat))
tmean <- (tmax$values + tmin$values) / 2

# check that the cell centres sit on the 1/30 degree grid that the box assumes
stopifnot(max(abs(tmax$lon * 30 - 0.5 - round(tmax$lon * 30 - 0.5))) < 0.01,
          max(abs(tmax$lat * 30 - 0.5 - round(tmax$lat * 30 - 0.5))) < 0.01)


# arrange as a raster: rows from north to south, columns from west to east

if (tmax$lat[1] < tmax$lat[length(tmax$lat)]) {
  tmean <- tmean[, rev(seq_along(tmax$lat)), , drop = FALSE]
}
tmean_rast <- rast(aperm(tmean, c(2, 1, 3)),
                   extent = ext(box),
                   crs = "EPSG:4326")
stopifnot(nrow(tmean_rast) == length(tmax$lat), ncol(tmean_rast) == length(tmax$lon))
names(tmean_rast) <- sprintf("%d_%02d", year, 1:12)


# write 200 T as 16-bit integers, then stamp the scale 0.005 into the file

steps <- round(tmean_rast * 200)
stopifnot(max(abs(values(steps) - values(tmean_rast) * 200), na.rm = TRUE) < 1e-6,
          max(abs(values(steps)), na.rm = TRUE) < 32767)
tmp_file <- tempfile(fileext = ".tif")
writeRaster(steps, tmp_file, datatype = "INT2S", NAflag = -32768, overwrite = TRUE)
sf::gdal_utils("translate", tmp_file, out_file,
               options = c("-a_scale", "0.005", "-a_offset", "0",
                           "-co", "COMPRESS=DEFLATE", "-co", "PREDICTOR=2",
                           "-co", "ZLEVEL=9",
                           # record the source in the file
                           "-mo", sprintf("source=TerraClimate v1.1, TerraClimate_tmax_%d.nc and TerraClimate_tmin_%d.nc, THREDDS TERRACLIMATE_ALL/data, read through OPeNDAP", year, year),
                           "-mo", "variable=monthly mean air temperature, (tmax + tmin) / 2, deg C, not clamped",
                           "-mo", paste0("read_on=", Sys.Date()),
                           "-mo", "script=R/terraclimate_monthly_temperature.R"))
unlink(tmp_file)


# check the saved file reads back exactly, in degrees C

saved <- rast(out_file)
stopifnot(nlyr(saved) == 12,
          max(abs(values(saved) - values(tmean_rast)), na.rm = TRUE) < 1e-6,
          identical(is.na(values(saved)), is.na(values(tmean_rast))))
cat("Saved", out_file, ":", round(file.size(out_file) / 1e6, 1), "MB,",
    nlyr(saved), "layers,", ncol(saved), "x", nrow(saved), "cells,",
    global(!is.na(saved[[1]]), "sum")[1, 1], "land cells per month\n")
