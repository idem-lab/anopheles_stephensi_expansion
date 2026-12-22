# Checks of the WHO MTM records and the corrected sites (#36).
#
#   1. Every corrected position leads back to the recorded one when the mix-up is repeated
#   2. Every corrected position is near the named town in OpenStreetMap, where it was found
#   3. Every African site lies in its stated country, or within 5 km of it
#   4. read_searches() and R/data_preparation.R agree
#   5. Counts of searches, for the README
#
# Checks 1 to 4 stop on failure; 5 only reports.
#
# Inputs: the WHO MTM file; output/tabular/first_detection.RDS (R/data_preparation.R); country
#   boundaries from geodata::world(path = "~/build") (cached)
# Run from the project root: Rscript R/checks/check_detection_records.R   (a few seconds)

library(terra)
for (file in c("pixel_functions.R", "detection_records.R", "landscape_functions.R")) source(file.path("R/functions", file))

km <- function(x1, y1, x2, y2) {                      # great-circle distance, km
  r <- pi / 180
  a <- sin((y2 - y1) * r / 2)^2 + cos(y1 * r) * cos(y2 * r) * sin((x2 - x1) * r / 2)^2
  2 * 6371.0088 * asin(sqrt(a))
}
fixes <- site_corrections()

# ------------------------------------------------------------------ 1. the mix-ups

dms <- fixes$mistake == "dms"
dm <- fixes$mistake == "dm"
stopifnot(abs(misread_as_dms(fixes$x[dms]) - fixes$recorded_x[dms]) < 1e-5,
          abs(misread_as_dms(fixes$y[dms]) - fixes$recorded_y[dms]) < 1e-5,
          abs(misread_as_dm(fixes$x[dm]) - fixes$recorded_x[dm]) < 1e-5,
          abs(misread_as_dm(fixes$y[dm]) - fixes$recorded_y[dm]) < 1e-5)
# two special cases: a lost zero in the latitude, and a site WHO moved after the mix-up
other <- fixes[!dms & !dm, ]
stopifnot(setequal(other$site, c("Malliet", "Jiga")),
          abs(misread_as_dm(other$x[other$site == "Malliet"]) - 25.33040) < 1e-5,
          abs(misread_as_dm(other$x[other$site == "Jiga"]) - 37.22198) < 1e-5,
          abs(misread_as_dm(other$y[other$site == "Jiga"]) - 10.40114) < 1e-5)
cat(sprintf("1. %d sites corrected; repeating the mix-up gives the recorded position\n", nrow(fixes)))

# ------------------------------------------------------------------ 2. the towns

moved <- km(fixes$recorded_x, fixes$recorded_y, fixes$x, fixes$y)
from_town <- km(fixes$x, fixes$y, fixes$town_x, fixes$town_y)
was_from_town <- km(fixes$recorded_x, fixes$recorded_y, fixes$town_x, fixes$town_y)
known <- !is.na(from_town)
cat(sprintf("2. Moved by %.0f to %.0f km. %d found by name: %.0f to %.0f km from the town before, %.1f to %.1f after\n",
            min(moved), max(moved), sum(known), min(was_from_town[known]), max(was_from_town[known]),
            min(from_town[known]), max(from_town[known])))
cat("   not found by name:", paste(fixes$site[!known], collapse = ", "), "\n")
stopifnot(from_town[known] < 8)

# ------------------------------------------------------------------ 3. countries

records <- read_mtm_records()
sites <- records[records$country %in% africa_iso3 & !duplicated(records[c("x", "y")]), ]
# measured on the model's projection, in km: for longitude and latitude, some versions of terra
# return degrees here
world <- project(geodata::world(level = 0, path = "~/build"), grid_crs)
km_outside <- function(x, y, country) {
  xy <- project(cbind(x, y), from = "EPSG:4326", to = grid_crs)
  as.numeric(distance(vect(xy, crs = grid_crs), world[world$GID_0 == country, ])) / 1e3
}
stopifnot(abs(km_outside(32.5, 15.6, "ETH") - 450) < 100)     # Khartoum is far from Ethiopia
outside <- mapply(km_outside, sites$x, sites$y, sites$country)
cat(sprintf("3. %d sites; outside their country's outline: %s\n", nrow(sites),
            paste(sprintf("%s (%s, %.1f km)", sites$site, sites$country, outside)[outside > 0], collapse = "; ")))
stopifnot(outside < 5)

# ------------------------------------------------------------------ 4. the two readers

searches <- read_searches()
prepared <- readRDS("output/tabular/first_detection.RDS")
key <- paste(searches$x, searches$y)
first_found <- tapply(ifelse(searches$found == 1, searches$year, Inf), key, min)
row <- match(names(first_found), paste(prepared$x, prepared$y))
ever <- is.finite(first_found)
stopifnot(!anyNA(row), ever == (prepared$ever_detected[row] == 1),
          (first_found == prepared$year_first_detected[row])[ever])
cat("4. read_searches() and R/data_preparation.R agree\n")

# ------------------------------------------------------------------ 5. counts

first_year <- tapply(searches$year, key, min)
cat(sprintf("5. %d searches at %d sites in %d countries, %d to %d: %d found it, %d did not\n", nrow(searches),
            length(ever), length(unique(searches$country)), min(searches$year), max(searches$year),
            sum(searches$found), sum(1 - searches$found)))
cat(sprintf("   sites searched in one year only: %d; sites where it was found: %d, of which %d in their first year\n",
            sum(table(key) == 1), sum(ever), sum((first_found == first_year)[ever])))
print(table(searches$country, ifelse(searches$found == 1, "found", "not found")))
cat("Checks 1 to 4 passed\n")
