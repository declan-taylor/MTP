library(tidyverse)
library(here)

# 1. Load data -----------------------------------------------------------------

# Climate and NFI
source("./scripts/joining_aridity.R")

# Carbon
carbon <- read_csv("./data/carbon/carbon.csv") %>%
  mutate(
    harvest = case_when(
      # Give the meas_seq more descriptive names, and set a coresponding index.
      meas_seq == "pre" ~ "pre-logging",
      meas_seq == 1 ~ "1yr post",
      meas_seq == 3 ~ "3yr post",
      .default = str_to_lower(meas_seq)),
    meas_seq = c("pre-logging" = 0,
                 "1yr post" = 1,
                 "3yr post" = 2)[harvest]) %>%
  
  #' Remove the burned sites from Alex Fraser, only recorded in pre and 1-yr 
  #' logging but not in 3-yr post.
  filter(!grepl("burn", treatment)) %>%
  
  mutate(
    # Set the appropriate columns as factors
    location = factor(location),
    treatment = factor(treatment, levels = c("clearcut", "seed tree", "30% retention", "60% retention", "control")),
    rep = factor(rep),
    # Set the appropriate as numeric
    soil_min_15 = as.numeric(soil_min_15),
    soil_min_55 = as.numeric(soil_min_55),
    soil_min_75 = as.numeric(soil_min_75),
    ff = as.numeric(ff)
  ) %>%
# Dropping non-mineral soil NA values FOR NOW-------------!!!!!!!!!!!!!!
  drop_na(-c("soil_min_15", "soil_min_35", "soil_min_55", "soil_min_75", "soil_min_100"))


  
# 1.1 Group the carbon data by reservoir ---------------------------------------

groupedC <- carbon %>%
  
  # Replace soil NAs with 0
  replace(is.na(.), 0) %>%
  
  # Add a relevel for the treatments and the locations
  mutate(treatment = fct_relevel(treatment,
                                 "clearcut", "seed tree", "30% retention", 
                                 "60% retention", "control")) %>%
  # Add AHM
  left_join(climateNFI %>%
              select(c("NFI_id", "AHM")),
            by = "NFI_id") %>%
 
  # Sum the reservoirs
  summarise(AHM = mean(AHM),
            roots = mean(liveRoot_lrg + liveRoot_sm + stumpRoot),
            soil_min = mean(soil_min_15 + soil_min_35 + soil_min_55 + soil_min_75 + soil_min_100),
            ff = mean(ff),
            debris = mean(cwd + swd + fwd),
            understory = mean(bryoid + herb + shrub_lrg + shrub_sm),
            live_trees = mean(liveTree_lrg + liveTree_sm),
            dead_trees = mean(stump + deadTree_sm + deadTree_lrg),
            .by = c("location", "treatment", "harvest", "meas_seq")) %>%
  pivot_longer(cols = roots:dead_trees,   # all your carbon columns
               names_to = "c_pool",
               values_to = "carbon") %>%
  
  # Assign indices to the carbon pools
  mutate(pool_pos = c("soil_min" = 1,
                      "ff" = 2,
                      "roots" = 3,
                      "debris" = 4,
                      "understory" = 5,
                      "live_trees" = 6,
                      "dead_trees" = 7)[c_pool],
         # Reorder the locations by aridity.
         location = fct_reorder(location, AHM, .desc = TRUE))

