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
# 0. Structure of whole dataset
names(traits) # Column names
glimpse(traits) # Data structure

# 0.1. Trait Counts 
traits %>% 
  count(trait_name, sort = TRUE) 

# 0.2. Species Counts
traits %>%
  summarise(
    n_species = n_distinct(specie_name),
    n_locations = n_distinct(location_id),
    n_traits = n_distinct(trait_name)
  )

# 0.3. Cleaning Dataset

cleaned_traits <- traits %>%
  # Remove rows that don't have an actual trait value
  filter(!is.na(trait_name)) %>% 
  # Standardize text columns
  mutate(
    trait_name = tolower(trait_name),
    specie_name = trimws(specie_name) # Removes accidental leading/trailing spaces
  )

# Check missing coordinates (only 27943 records out of 148493 records lacking either or both of the coordinates.)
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

# Check duplicate coordinates in atlantic_coords
atlantic_coords %>%
  count(latitude, longitude) %>%
  filter(n > 1) %>%
  arrange(desc(n))

# Check whether coordinates are valid
cleaned_traits %>%
  filter(
    !is.na(latitude),
    !is.na(longitude)
  ) %>%
  summarise(
    invalid_lat = sum(latitude < -90 | latitude > 90),
    invalid_lon = sum(longitude < -180 | longitude > 180)
  )

# Verify the cleaned data
summary(cleaned_traits)

# ----------------------------------------------
# 1. filtering Isolate Atlantic ocean
# Identify species-level records
global_traits <- cleaned_traits %>%
  filter(
    tolower(trimws(location_name)) == "global estimate"
  )

# Keep records with actual location information separately
location_traits <- cleaned_traits %>%
  filter(
    is.na(location_name) |
      tolower(trimws(location_name)) != "global estimate"
  )

# Compare the two groups
tibble(
  dataset = c("Global estimate", "Other locations"),
  n_records = c(nrow(global_traits), nrow(location_traits)),
  n_species = c(
    n_distinct(global_traits$specie_name, na.rm = TRUE),
    n_distinct(location_traits$specie_name, na.rm = TRUE)
  )
)

atlantic_traits <- cleaned_traits %>%
  inner_join(atlantic_coords, by = c("latitude", "longitude"))

# ----------------------------------------------
# 2. Plotting map of Atlantic Ocean trait database

# Clean the dataset by explicitly dropping the spatial geometry metadata
# This converts it into a pure, clean data frame table
plot_ready_data <- result_df %>% st_drop_geometry()

# 2. Build the map using the correct spelling: "longitude"
Atlantic_Coordinates_map <- leaflet(data = plot_ready_data) %>%
  addCircleMarkers(
    lng = ~longitude,  
    lat = ~latitude,   
    radius = 5,
    color = "blue",
    stroke = FALSE, 
    fillOpacity = 0.7,
    popup = ~paste("Lat:", latitude, "<br>Lon:", longitude)
  )


saveWidget(Atlantic_Coordinates_map, file = "atlantic_ocean_map.html", selfcontained = TRUE) # background map not showing because it is an interactive map

#
world_land <- ne_countries(scale = "medium", returnclass = "sf")  # World polygon data

atlantic_static_map <- ggplot() +
  geom_sf(data = world_land, fill = "grey85", color = "grey50", linewidth = 0.2) +
  geom_point(
    data = plot_ready_data,
    aes(x = longitude, y = latitude),
    color = "#0072B2", 
    alpha = 0.6,
    size = 1.5
  ) +
  coord_sf(xlim = c(-100, 30), ylim = c(-60, 75), expand = FALSE) +
  theme_bw() +
  theme(
    panel.background = element_rect(fill = "#F4F8FB"), # 海の背景色を薄い水色に
    panel.grid.major = element_line(color = "grey85", linetype = "dashed", linewidth = 0.3),
    axis.title = element_text(size = 11, face = "bold"),
    plot.title = element_text(size = 13, face = "bold")
  ) +
  labs(
    title = "Distribution of Octocoral Trait Records in the Atlantic Ocean",
    x = "Longitude",
    y = "Latitude"
  )

print(atlantic_static_map)


ggsave(
  filename = "atlantic_octocoral_map.png",
  plot = atlantic_static_map,
  width = 8,
  height = 7,
  dpi = 300
)


#



