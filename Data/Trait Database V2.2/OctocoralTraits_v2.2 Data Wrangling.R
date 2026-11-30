library(readr)
library(dplyr)
library(stringr)
library(ggplot2)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(htmlwidgets)

OctocoralTraits_v2_2 <- read_csv("Data/Trait Database V2.2/OctocoralTraits_v2_2.csv")
traits <- OctocoralTraits_v2_2

cleaned_traits <- traits %>%
  # Remove rows that don't have an actual trait value
  filter(!is.na(trait_name)) %>% 
  # Standardize text columns
  mutate(
    trait_name = tolower(trait_name),
    specie_name = trimws(specie_name) # Removes accidental leading/trailing spaces
  )

# ↓　Check missing coordinates (only 27943 records out of 148493 records lacking either or both of the coordinates.)
# Global Estimates: Global estimate is special location reserved for species-level traits. Such traits include individual-level traits that do not vary among individuals of a species over ecological time-scales (e.g., sexual system), as well as emergent characteristics of individuals within a species (such as geographical range size and greatest depth observed). Species-level traits do not have contextual traits because, by definition, they apply to all individuals, globally.
cleaned_traits %>%
  summarise(
    total_rows = n(),
    missing_lat = sum(is.na(latitude)),
    missing_lon = sum(is.na(longitude)),
    missing_either = sum(
      is.na(latitude) | is.na(longitude)
    )
  )

# Check whether coordinates are valid ありえない入力ミスなどを確認、latitude longitude ceiling check
cleaned_traits %>%
  filter(
    !is.na(latitude),
    !is.na(longitude)
  ) %>%
  summarise(
    invalid_lat = sum(latitude < -90 | latitude > 90),
    invalid_lon = sum(longitude < -180 | longitude > 180)
  )


# filtering Atlantic ocean
# Keep records with actual location information separately (remove data with "global estimate" location entry)
atlantic_traits <- cleaned_traits %>%
  filter(
    is.na(location_name) |
      tolower(trimws(location_name)) != "global estimate"
  )

View(atlantic_traits)





# Check duplicate coordinates in atlantic_coords
atlantic_coords <- atlantic_traits %>% 
  count(latitude, longitude) %>%
  filter(n > 1) %>%
  arrange(desc(n))

# Verify the cleaned data
View(atlantic_coords)








