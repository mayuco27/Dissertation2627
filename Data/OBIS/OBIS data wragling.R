library(dplyr)
library(readr)

Occurrence <- read_delim("C:/Users/mayuc/Downloads/Occurrence.tsv", 
                         delim = "\t", escape_double = FALSE, 
                         trim_ws = TRUE)

# 1. Initial data check 
colnames(Occurrence)

# 2.extract only Cnidaria (already filtered by phylum before downloading data, double checknig just in case)
cnidaria_occurence <- Occurrence %>%
  filter(phylum == "Cnidaria")
sample_obis <- cnidaria_occurence

# 3. Delete all the columns with NA entry
sample_obis <- sample_obis %>%
  select(where(~ !all(is.na(.)))) %>%
  select(where(~ n_distinct(., na.rm = TRUE) > 1))

colnames(sample_obis)

# 4. Select columns 
sample_obis_selected <- sample_obis %>%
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

