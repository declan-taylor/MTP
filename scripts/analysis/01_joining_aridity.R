#####Joining aridity data------

# Creating a dataframe containing all of the NFI plot information and all the
# climate data, joined by location and replicate. This is so the climate data
# has NFI plot numbers associated with it.
#
# Climate data is down to the replicate level, but not to the treatment plot 
# within each replicate, so it is on this level that the data is joined.

plot_IDs <- read_csv("./data/NFI_plot_list.csv") %>%
  drop_na(NFI_PLOT) %>%
  # Functions to account for site name differences between the NFI plot 
  # list and site-climate CSVs.
  mutate(LOCATION = as_factor(LOCATION)) %>%
  mutate(LOCATION = case_match(LOCATION, 
                               "Narrows Creek" ~ "Narrows",
                               "Redfish Creek" ~ "Redfish",
                               "Two-Bit Creek" ~ "Two-Bit",
                               "Peterhope Lake" ~ "Peterhope",
                               .default = LOCATION))

# Use lat long and elevation from plot list CSV, not this one.
climate <- read_csv("./data/climate/1981-2010_site-climate.csv") %>%
  mutate(LOCATION = case_match(LOCATION, 
                               "Narrows Creek" ~ "Narrows",
                               .default = LOCATION)) %>%
  select(-c("Lat", "Long", "Elev (m)"))

climateNFI <- full_join(
  climate,
  plot_IDs,
  by = c("LOCATION", "REPLICATE"),
  suffix = c(".x", ".y"),
  keep = FALSE,
  na_matches = c("na"),
  multiple = "all") %>%
  rename(lat = "Lat",
         long = "Long",
         elev_m = "Elev (m)",
         treatment = "TREATMENT",
         replicate = "REPLICATE",
         NFI_id = "NFI_PLOT") %>%
  filter(!grepl("dropped", treatment)) %>%
  mutate(treatment = gsub("(.*)( \\(burn\\))", "\\1", treatment), # dropping "(burn) from the treatment level.
         treatment = as.factor(treatment)
         # , AHM = as.factor(AHM) # removing this because the models require AHM to be numeric.
         )

rm(plot_IDs, climate)
