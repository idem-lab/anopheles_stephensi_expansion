library(dplyr)
library(lubridate)
library(readr)
source("R/functions/detection_records.R")

# data from https://apps.who.int/malaria/maps/threats, with misplaced sites corrected (#36)
pa_data <- read_mtm_records() %>%
  mutate(
    presence = if_else(status == "not found", 0, 1), # "found" or "native" if present
    native = status == "native"
  ) %>%
  select(
    #date,
    year,
    presence,
    x,
    y,
    stage,
    method,
    breeding_habitat = habitat,
    native
  )


saveRDS(
  pa_data,
  "output/tabular/stephensi_pa_data.RDS"
)


# convert to time series of 

# col for ever detected
# col for earlierst detection or for last year if not detected

min_year <- min(pa_data$year, na.rm = TRUE) # 1984
max_year <- max(pa_data$year, na.rm = TRUE) # 2025

first_detection <- pa_data %>%
  select(x, y, year, presence, native) %>%
  mutate(
    year = if_else(is.na(year), min_year, year) # number of presen ces in India, Pakistan, Iran have no dates, assign as first year
  ) %>%
  group_by(x, y)  %>%
  summarise(
    # the first year with a detection, not the first year with any record: a site can be
    # searched without success before it is found positive
    year = if (any(presence == 1)) min(year[presence == 1]) else max_year,
    presence = sum(presence),
    native = native[1],
    .groups = "drop"
  ) %>%
  mutate(
    year_first_detected = ifelse(presence == 0, max_year, year),
    ever_detected = ifelse(presence > 0, 1, 0)
  ) %>%
  select(
    x,
    y,
    native,
    year_first_detected,
    ever_detected 
  ) %>% 
  arrange(year_first_detected, ever_detected)

saveRDS(
  first_detection,
  "output/tabular/first_detection.RDS"
)

write_csv(
  first_detection,
  "output/tabular/first_detection.csv"
)

