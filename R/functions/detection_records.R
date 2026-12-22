# The records of An. stephensi in the WHO Malaria Threats Map (WHO MTM) file, with misplaced
# sites corrected (#36). Every script that uses the file reads it through read_mtm_records().
#
# Nothing is read when this file is sourced.
#
# The file itself stays as downloaded: WHO's terms do not allow changed copies. Please credit
# "WHO, Malaria Threats Map, 2026, accessed 22 December 2026", and the countries that provided
# the data. https://apps.who.int/malaria/maps/threats/#/download

mtm_path <- "data/MTM_INVASIVE_VECTOR_SPECIES_20261222.xlsx"

# ------------------------------------------------------------------ corrections

# Two sources mixed up units, and their sites are 17-101 km out of place.
#
# "dms": decimal degrees were read as degrees, minutes and seconds. 11.794 became 11 deg 7 min
#        94 sec, which is 11.1428.
# "dm":  degrees and decimal minutes were stored as decimal degrees. 18 deg 50.221 min became
#        18.50221.
#
# These two functions repeat the mistakes, so that R/checks/check_detection_records.R can
# confirm that each corrected position leads back to the recorded one.
#   degrees: a true position, in decimal degrees (three decimals for misread_as_dms)
misread_as_dms <- function(degrees) {
  thousandths <- round((degrees - floor(degrees)) * 1000)
  floor(degrees) + (thousandths %/% 100) / 60 + (thousandths %% 100) / 3600
}
misread_as_dm <- function(degrees) floor(degrees) + (degrees - floor(degrees)) * 60 / 100
from_dm <- function(degrees, minutes) degrees + minutes / 60

# The corrected sites, one row per site.
#   id:                   the file's record numbers at that site, separated by spaces
#   recorded_x, recorded_y: the position in the file. If WHO changes it, the reader stops, so
#                         that a correction is never applied to a position already fixed
#   x, y:                 the corrected position
#   mistake:              which mix-up explains it
#   town_x, town_y:       the named town in OpenStreetMap (looked up on 22 December 2026), or
#                         NA if it could not be found by name
site_corrections <- function() {
  site <- function(id, site, recorded_x, recorded_y, x, y, mistake, town_x = NA, town_y = NA) {
    data.frame(id = as.character(id), site, recorded_x, recorded_y, x, y, mistake, town_x, town_y)
  }
  rbind(
    # Ethiopia, 2018, from Balkew et al. 2020 (doi:10.1186/s13071-020-3904-y), and two later
    # records that reuse its positions
    site(923, "Jigjiga",          42.14250,  9.06417, 42.793,  9.351, "dms", 42.795,  9.358),
    site(924, "Erer Gota",        41.07333,  9.09889, 41.384,  9.556, "dms", 41.3854, 9.5572),
    site(925, "Kebridehar",       44.05472,  6.12722, 44.277,  6.738, "dms", 44.277,  6.735),
    site(926, "Godey",            43.09806,  5.16361, 43.553,  5.949, "dms", 43.552,  5.953),
    site(927, "Degehabur",        43.09944,  8.03972, 43.558,  8.223, "dms", 43.558,  8.220),
    site("928 1068", "Semera",    41.00222, 11.14278, 41.008, 11.794, "dms", 41.009, 11.792),
    site(929, "Gewane",           40.11278, 10.03500, 40.646, 10.166, "dms", 40.662, 10.159),
    site("930 931", "Awash Sebat Kilo", 40.03444, 8.17472, 40.164, 8.989, "dms", 40.1677, 8.9925),
    site(932, "Dire Dawa",        41.14833,  9.11000, 41.854,  9.596, "dms", 41.859,  9.594),
    site(933, "Bati",             40.00472, 11.04222, 40.017, 11.192, "dms", 40.020, 11.192),
    # Sudan, 2021 ("Publication under review"): the sites outside Khartoum and Gezira
    site(952, "Gedarif",     35.23424, 14.02404, from_dm(35, 23.424), from_dm(14,  2.404), "dm", 35.399, 14.041),
    site(953, "Al Kurmuta",  36.21330, 15.29048, from_dm(36, 21.330), from_dm(15, 29.048), "dm"),
    site(954, "El Zaidab",   33.51100, 17.25160, from_dm(33, 51.100), from_dm(17, 25.160), "dm", 33.8697, 17.4253),
    site(955, "Sola",        33.57400, 17.39200, from_dm(33, 57.400), from_dm(17, 39.200), "dm"),
    site(956, "Elfasher",    25.21143, 13.33399, from_dm(25, 21.143), from_dm(13, 33.399), "dm", 25.3556, 13.6238),
    # its latitude also lost a zero: 14 deg 7.589 min became 14.7589, not 14.07589
    site(957, "Malliet",     25.33040, 14.75890, from_dm(25, 33.040), from_dm(14,  7.589), "dm, lost zero", 25.5504, 14.1394),
    site(958, "Elawsat",     37.12257, 19.37004, from_dm(37, 12.257), from_dm(19, 37.004), "dm"),
    site(959, "Sinkat",      36.49510, 18.50221, from_dm(36, 49.510), from_dm(18, 50.221), "dm", 36.836, 18.838),
    site(960, "Sinnar city", 33.37051, 13.32231, from_dm(33, 37.051), from_dm(13, 32.231), "dm", 33.610, 13.542),
    # Ethiopia, 2022. The 2023 file had 37.22198, 10.40114, a "dm" mix-up. The 2026 file moved
    # the site over 400 km, into another region (its state is Amhara)
    site(1059, "Jiga",       40.28020,  8.01000, from_dm(37, 22.198), from_dm(10, 40.114), "dm, then moved", 37.3773, 10.6767)
  )
}

# Records whose position is wrong and cannot be worked out from the numbers. They are left out.
# Both are failed searches, so keeping them would say that the mosquito is absent from places
# where nobody looked.
unplaceable_records <- function() {
  data.frame(
    id = c("1094", "1089"),
    site = c("Asendabo", "Shewarobit"),
    reason = c("has exactly the position of Mago (record 1095), 270 km from Asendabo and in another region",
               "226 km from the town; record 1083 has the same town and year in the right place")
  )
}

# ------------------------------------------------------------------ reader

# All records in the file, with corrected positions.
# Returns a data frame, one row per record:
#   id, country (ISO3), site, state
#   x, y:      longitude and latitude, corrected
#   year:      the year the search started, NA if unknown
#   status:    "found", "not found" or "native"
#   stage, method, habitat: as in the file
#   corrected: whether the position was corrected
read_mtm_records <- function(path = mtm_path) {
  file <- as.data.frame(readxl::read_xlsx(path, sheet = "Data", col_types = "text"))
  # WHO has changed the capitals between versions, so labels are compared in lower case
  labels <- c("invasive" = "found", "not found" = "not found", "native" = "native")
  status <- unname(labels[tolower(file$INVASIVE_STATUS)])
  if (anyNA(status)) {
    stop("unknown INVASIVE_STATUS: ", paste(unique(file$INVASIVE_STATUS[is.na(status)]), collapse = ", "))
  }
  codes <- geodata::country_codes()
  records <- data.frame(
    id = file$ID, country = codes$ISO3[match(file$ISO2, codes$ISO2)], site = file$SITE_NAME,
    state = file$ADMIN1, x = as.numeric(file$LONGITUDE), y = as.numeric(file$LATITUDE),
    year = as.numeric(file$YEAR_START), status = status, stage = file$STAGE,
    method = file$SAMPLING_METHOD, habitat = file$BREEDING_HABITAT, corrected = FALSE
  )
  stopifnot(!anyDuplicated(records$id), !anyNA(records[c("country", "x", "y")]))

  fixes <- site_corrections()
  ids <- strsplit(fixes$id, " ")
  fixes <- fixes[rep(seq_along(ids), lengths(ids)), ]
  row <- match(unlist(ids), records$id)
  moved <- is.na(row) | abs(records$x[row] - fixes$recorded_x) > 1e-4 |
    abs(records$y[row] - fixes$recorded_y) > 1e-4
  if (any(moved)) {
    stop("the file no longer has the recorded position of: ", paste(fixes$site[moved], collapse = ", "),
         ". Check site_corrections() against the new file")
  }
  records$x[row] <- fixes$x
  records$y[row] <- fixes$y
  records$corrected[row] <- TRUE

  out <- unplaceable_records()$id
  stopifnot(out %in% records$id)
  records[!records$id %in% out, ]
}
