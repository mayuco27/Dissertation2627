
library(leaflet)
library(sf)

# 1. Clean the dataset by explicitly dropping the spatial geometry metadata
# converts it into a pure, clean data frame table
plot_ready_data <- result_df %>% st_drop_geometry()


# Delete the section below ----------------------
# 2. Build the map using the correct spelling: "longitude"
Atlantic_Coordinates_map <- leaflet(data = plot_ready_data) %>%
  addTiles() %>% 
  addCircleMarkers(
    lng = plot_ready_data$longitude,  # Spelled exactly as shown in your summary
    lat = plot_ready_data$latitude,   
    radius = 5,
    color = "blue",
    stroke = FALSE, 
    fillOpacity = 0.7,
    popup = paste("Lat:", plot_ready_data$latitude, "<br>Lon:", plot_ready_data$longitude)
  )
# 3. Save the widget
library(htmlwidgets)
saveWidget(Atlantic_Coordinates_map, file = "atlantic_ocean_map.html", selfcontained = TRUE)
#----------------------------------------------


# Non-interactive map 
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



# atlantic_coords location list (1100 entry, unique location of atlantic_traits dataset)
atlantic_static_map2 <- ggplot() +
  geom_sf(data = world_land, fill = "grey85", color = "grey50", linewidth = 0.2) +
  geom_point(
    data = atlantic_coords,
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
print(atlantic_static_map2)
