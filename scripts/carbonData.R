library(tidyverse)
library(here)

# 1. Load data -----------------------------------------------------------------

# Climate and NFI
source("./scripts/joining_aridity.R")

# vegData
source("./scripts/vegData.R")

# Carbon
carbon <- read_csv("./data/carbon/carbon.csv") %>%
  mutate(
    harvest = case_when(
      # Give the meas_seq more descriptive names, and set a coresponding index.
      meas_seq == "pre" ~ "pre-logging",
      meas_seq == 1 ~ "1yr post",
      meas_seq == 3 ~ "3yr post",
      .default = str_to_lower(meas_seq)),
    meas_seq = as.factor(
            c("pre-logging" = 0,
                 "1yr post" = 1,
                 "3yr post" = 2)[harvest])) %>%
  
  #### Dropping data ----- 
  filter(
    #' Remove the burned sites from Alex Fraser, only recorded in pre and 1-yr 
    #' logging but not in 3-yr post.
    !grepl("burn", treatment),
    
    #' Remove all year-1 controls because it's only 3 sites.
    !(meas_seq == 1 & treatment == "control"),
    
    #' Remove RF replicate 4 because it doe not have pre-logging measurements or 
    #' soil/ff data in year 1. Also dropped in veg.
    !(location == "RF" & rep == 4)) %>%
  
  #' Remove all soil data below 55cm.
  select(-c(soil_min_75, soil_min_100)) %>%
  
  #' Remove the soil data below 15cm in year 1 as it's mostly missing.
  mutate(
    soil_min_35 = case_when(meas_seq == 1 ~ NA, .default = soil_min_35),
    soil_min_55 = case_when(meas_seq == 1 ~ NA, .default = soil_min_55)
  ) %>%
  
  #### Load data (cont'd) -----
  mutate(
    # Set the appropriate columns as factors
    location = factor(location),
    treatment = factor(treatment, levels = c("clearcut", "seed tree", "30% retention", "60% retention", "control")),
    rep = factor(rep),
    meas_seq = as.factor(meas_seq),
    # Set the appropriate as numeric
    soil_min_15 = as.numeric(soil_min_15),
    soil_min_55 = as.numeric(soil_min_55),
    ff = as.numeric(ff)
  )

  
# 1.1 Group the carbon data by reservoir ---------------------------------------

groupedC <- carbon %>%
  
  # Add AHM
  left_join(climateNFI %>%
              select(c("NFI_id", "AHM")),
            by = "NFI_id") %>%
 
  # Sum the reservoirs
  summarise(AHM = mean(AHM),
            roots = mean(liveRoot_lrg + liveRoot_sm + stumpRoot),
            soil_min = mean(soil_min_15 + soil_min_35 + soil_min_55),
            ff = mean(ff),
            debris = mean(cwd + swd + fwd),
            understory = mean(bryoid + herb + shrub_lrg + shrub_sm),
            live_trees = mean(liveTree_lrg + liveTree_sm),
            dead_trees = mean(stump + deadTree_sm + deadTree_lrg),
            .by = c("location", "treatment", "rep", "NFI_id", "harvest", "meas_seq")) %>%
  
  mutate(
    # Add a relevel for the treatments and locations
    location = fct_reorder(location, AHM, .desc = TRUE),
    treatment = fct_relevel(treatment,
                                 "clearcut", "seed tree", "30% retention", 
                                 "60% retention", "control"),
    
    # Create a numeric retention variable
    retention = case_when(
      treatment == "clearcut" ~ 0,
      treatment == "seed tree" ~ 0.1,
      treatment == "30% retention" ~ 0.3,
      treatment == "60% retention" ~ 0.6,
      treatment == "control" ~ 1)) %>%

  # Add a canopy percent cover value in place of the treatment value. NA values
  # should be zero, as there is no canopy cover on those plots.
  left_join(veg %>%
              filter(EC_id == "A") %>%
              reframe(canopy = sum(ec_spp_pct),
                      .by = c(NFI_id, meas_seq)), # Creating canopy dataframe with join keys.
            by = c("NFI_id", "meas_seq")) %>%
  mutate(canopy = if_else(is.na(canopy), 0, canopy)) 
  

# Separate the pre-treatment values to their own-columns.
C <- left_join(
  
  # Post-logging data
  filter(groupedC, meas_seq != 0),
  
  # Pre-logging data
  groupedC %>%
    filter(meas_seq == 0) %>%
    rename_with(~ paste0("pre_", .x), roots:dead_trees) %>% # Add a "pre-" prefix to each of the response variables
    select(-c(meas_seq, harvest, canopy)), # Drop redundant ID columns
  by = c("location", "rep", "treatment", "retention", "NFI_id", "AHM")
)



  
