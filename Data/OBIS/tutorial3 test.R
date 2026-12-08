library(dplyr)
library(ggplot2)
library(mgcv)
library(patchwork)

#-------------------------------------------
#obis-26 -----------------------------------
obis_tutorial <- obis_tutorial%>% 
  mutate(bathymetry = as.numeric(bathymetry)) %>%
  # Depth > 0 (remove on-land)
  filter(bathymetry > 0)

# 1. Plot: Species Richness vs. Sea Surface Temperature (SST)
obis_tutorial %>%
  filter(!is.na(sst), !is.na(species)) %>%
  # Group temperatures into 1°C bins
  mutate(sst_bin = round(sst)) %>% 
  group_by(sst_bin) %>%
  summarise(species_richness = n_distinct(species)) %>%
  ggplot(aes(x = sst_bin, y = species_richness)) +
  geom_col(fill = "#2b8cbe", alpha = 0.85) +
  geom_smooth(method = "gam", formula = y ~ s(x),method.args = list(family = "poisson"), se = FALSE, color = "#e34a33", linewidth = 1) +
  labs(
    title = "Marine Species Richness vs. Sea Surface Temperature",
    x = "Sea Surface Temperature (°C)",
    y = "Number of Unique Species"
  ) +
  theme_minimal()

sst_summary <- obis_tutorial %>%
  filter(!is.na(sst), !is.na(species)) %>%
  mutate(sst_bin = round(sst)) %>%
  group_by(sst_bin) %>%
  summarise(
    species_richness = n_distinct(species),
    n_records = n(),
    .groups = "drop"
  )

ggplot(sst_summary, aes(sst_bin, n_records)) +
  geom_col(fill = "steelblue") +
  labs(
    x = "Sea surface temperature (°C)",
    y = "Number of occurrence records"
  ) +
  theme_minimal()


p1 <- ggplot(sst_summary,
             aes(x = sst_bin, y = species_richness)) +
  geom_col(fill = "#2b8cbe", alpha = 0.85) +
  geom_smooth(
    method = "gam",
    formula = y ~ s(x, k = 5),
    method.args = list(
      family = poisson(),
      method = "REML"
    ),
    se = TRUE,
    color = "#e34a33"
  ) +
  labs(
    title = "A. Observed species richness",
    x = NULL,
    y = "Number of unique species"
  ) +
  theme_minimal()


p2 <- ggplot(sst_summary,
             aes(x = sst_bin, y = n_records)) +
  geom_col(fill = "#2b8cbe", alpha = 0.85) +
  labs(
    title = "B. Occurrence records",
    x = "Sea surface temperature (°C)",
    y = "Number of records"
  ) +
  theme_minimal()

p1 / p2


# Dataset size
dim(obis_tutorial)

# Available variables
names(obis_tutorial)

# Aggregated data
print(sst_summary, n = Inf)

# Number of temperature bins
nrow(sst_summary)

# Correlation between records and richness
cor(
  sst_summary$n_records,
  sst_summary$species_richness,
  method = "spearman"
)














# 2. Plot: Species Richness vs. Bathymetry (Depth)
obis_tutorial %>%
  group_by(bathymetry) %>%
  summarise(species_richness = n_distinct(species)) %>%
  ggplot(aes(x = bathymetry, y = species_richness)) +
  geom_line(color = "#045a8d", linewidth = 1) +
  geom_point(color = "#045a8d", size = 2) +
  geom_smooth(
    method = "gam", 
    formula = y ~ s(x), 
    method.args = list(family = "poisson"),
    se = FALSE, 
    color = "#e34a33", 
    linewidth = 1
  ) +
  labs(
    title = "Marine Species Richness vs. Bathymetry",
    x = "Bathymetry / Depth (m)",
    y = "Number of Unique Species"
  ) +
  theme_minimal()


#-------------------------------------------
# obis-20-26 --------------------------------

# 2.0 
obis_20_26 <- obis_20_26%>% 
  mutate(bathymetry = as.numeric(bathymetry)) %>%
  # Depth > 0 (remove on-land)
  filter(bathymetry > 0)

# 2.1. Plot: Species Richness vs. Sea Surface Temperature (SST)
obis_20_26 %>%
  filter(!is.na(sst), !is.na(species)) %>%
  # Group temperatures into 1°C bins
  mutate(sst_bin = round(sst)) %>% 
  group_by(sst_bin) %>%
  summarise(species_richness = n_distinct(species)) %>%
  ggplot(aes(x = sst_bin, y = species_richness)) +
  geom_col(fill = "#2b8cbe", alpha = 0.85) +
  geom_smooth(method = "gam", formula = y ~ s(x),method.args = list(family = "poisson"), se = FALSE, color = "#e34a33", linewidth = 1) +
  labs(
    title = "Marine Species Richness vs. Sea Surface Temperature",
    x = "Sea Surface Temperature (°C)",
    y = "Number of Unique Species"
  ) +
  theme_minimal()

# 2.2 Plot: Species Richness vs. Bathymetry (Depth)
obis_20_26 %>%
  group_by(bathymetry) %>%
  summarise(species_richness = n_distinct(species)) %>%
  ggplot(aes(x = bathymetry, y = species_richness)) +
  geom_line(color = "#045a8d", linewidth = 1) +
  geom_point(color = "#045a8d", size = 2) +
  geom_smooth(
    method = "gam", 
    formula = y ~ s(x), 
    method.args = list(family = "poisson"),
    se = FALSE, 
    color = "#e34a33", 
    linewidth = 1
  ) +
  labs(
    title = "Marine Species Richness vs. Bathymetry",
    x = "Bathymetry / Depth (m)",
    y = "Number of Unique Species"
  ) +
  theme_minimal()


# 2.3 Plot: Species Richness vs. Shoredistance
obis_20_26 %>%
  group_by(shoredistance) %>%
  summarise(species_richness = n_distinct(species)) %>%
  ggplot(aes(x = shoredistance, y = species_richness)) +
  geom_point(color = "#045a8d", size = 2, alpha = 0.7) +
  geom_smooth(
    method = "gam", 
    formula = y ~ s(x), 
    method.args = list(family = "poisson"),
    se = FALSE, 
    color = "#e34a33", 
    linewidth = 1
  ) +
  labs(
    title = "Marine Species Richness vs. Distance from Shore",
    x = "Distance from Shore (m)",
    y = "Number of Unique Species"
  ) +
  theme_minimal()
