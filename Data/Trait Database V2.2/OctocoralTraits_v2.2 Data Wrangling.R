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
coords <- atlantic_traits %>% 
  count(latitude, longitude) %>%
  arrange(desc(n))

# Filter coordinates inside the Atlantic Ocean
atlantic_polygon <- st_transform(atlantic_polygon, 4326)

atlantic_coords <- coords %>%
  filter(!is.na(longitude), !is.na(latitude), 
         longitude != 0, latitude != 0) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE) %>%
  st_filter(atlantic_polygon) %>%
  st_drop_geometry()

# Verify the cleaned data
View(atlantic_coords)


# なぜatlantic coords（マスターtrait csvからfilter）とresults=df (location csvから直接)のplot数に違いがあるのか？（29）
diff_locs <- anti_join(result_df, atlantic_traits, by = "location_name")
View(diff_locs)　# results dfのほうには、global estimateなども含まれていた、座標0-0の箇所




