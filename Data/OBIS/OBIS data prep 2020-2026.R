library(dplyr)
library(readr)

Occurrence_20_26 <- read_delim("C:/Users/mayuc/Downloads/Occurrence 2020-2026.tsv", 
                         delim = "\t", escape_double = FALSE, 
                         trim_ws = TRUE)

# 1. Initial data check 
colnames(Occurrence)

# 2.extract only Cnidaria (already filtered by phylum before downloading data, double checknig just in case)
obis_20_26 <- Occurrence_20_26 %>%
  select(where(~ !all(is.na(.)))) %>%
  select(where(~ n_distinct(., na.rm = TRUE) > 1))

# 4. Select columns 
obis_20_26 <- obis_20_26 %>%
  select(
    # --- ID
    id, occurrenceID,
    
    # --- Classification
    scientificName, class, order, family, genus, species, speciesid,
    
    # --- Location
    decimalLatitude, decimalLongitude, shoredistance,
    
    # --- Time
    dateIdentified,
    
    # --- Environment
    bathymetry, sst, sss, brackish,
    
    # --- Occurence
    occurrenceStatus, individualCount, lifeStage, redlist_category
  )

