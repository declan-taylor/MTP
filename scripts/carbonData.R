library(tidyverse)
library(here)

# 1. Load data -----------------------------------------------------------------

# Climate and NFI
source("./scripts/joining_aridity.R")

# vegData (to extract canopy cover)
source("./scripts/vegData.R")

# Carbon
carbon <- read_csv("./data/carbon/carbonNov12.csv") %>%
  mutate(
    year = case_when(
      # Give the meas_seq more descriptive names, and set a corresponding "year" index.
      meas_seq == "pre" ~ "pre-logging",
      meas_seq == 1 ~ "1yr post",
      meas_seq == 3 ~ "3yr post",
      .default = str_to_lower(meas_seq)),
    meas_seq = c("pre-logging" = 0,
                 "1yr post" = 1,
                 "3yr post" = 2)[year],
    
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
              mutate(meas_seq = as.numeric(meas_seq)) %>%
              reframe(canopy = sum(ec_spp_pct),
                      .by = c(NFI_id, meas_seq)), # Creating canopy dataframe with join keys.
            by = c("NFI_id", "meas_seq")) %>%
  mutate(canopy = case_when(is.na(canopy) ~ retention, 
                            .default = canopy)) %>%
  
  #### Dropping data
  filter(
    #' Remove the burned sites from Alex Fraser, only recorded in pre and 1-yr 
    #' logging but not in 3-yr post.
    !grepl("burn", treatment),
    
    #' Remove all year-1 controls because it's only 3 sites.
    !(meas_seq == 1 & treatment == "control"),
    
    #' Remove RF replicate 4 because it doe not have pre-logging measurements or 
    #' soil/ff data in year 1. Also dropped in veg.
    !(location == "RF" & rep == 4)) %>%
  
    #' Remove all soil data below 15cm.
    select(-c(soil_min_35, soil_min_55, soil_min_75, soil_min_100)) %>%
  
  mutate(
    #' Remove the outlier ff from VEN 2509007
    ff = case_when((NFI_id == 2509007 & meas_seq == 2) ~ NA, .default = ff),
    #' Remove the soil data below 15cm in year 1 as it's mostly missing.
    #' DEC 13: commenting this out because I'm dropping everything below 15cm. 
    #' It is unreasonable to model the change when sometimes more mineral soil was 
    #' measured. See lines 57-58 above.
    # soil_min_35 = case_when(meas_seq == 1 ~ NA, .default = soil_min_35),
    # soil_min_55 = case_when(meas_seq == 1 ~ NA, .default = soil_min_55)
  ) %>%
  
  mutate(
    # Set the appropriate columns as factors
    location = factor(location),
    treatment = factor(treatment, levels = c("clearcut", "seed tree", "30% retention", "60% retention", "control")),
    rep = factor(rep),
    meas_seq = as.factor(meas_seq),
    # Set the appropriate as numeric
    soil_min_15 = as.numeric(soil_min_15),
    ff = as.numeric(ff)
  ) %>%
  
  # Add AHM values
  left_join(climateNFI %>%
              select(c(NFI_id, AHM)),
            by = "NFI_id") %>%
  
  mutate(
    # Add a relevel for the treatments and locations
    location = fct_reorder(location, AHM, .desc = TRUE),
    treatment = fct_relevel(treatment,
                            "clearcut", "seed tree", "30% retention", 
                            "60% retention", "control"),
    year = as.factor(fct_reorder(year, as.numeric(meas_seq))))

  
# 1.1 Group the carbon data by reservoir ---------------------------------------

# NA management: only situations where there are numbers involved should NA be
# treated as 0. Helper function to define this:

sum_or_na <- function(...) {
  x <- c(...)
  if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)
}

groupedC <- carbon %>%
  
  # Sum the reservoirs
  summarise(retention = retention,
            canopy = canopy,
            AHM = AHM,
            roots = sum_or_na(liveRoot_lrg, liveRoot_sm, stumpRoot),
            soil_min = soil_min_15,
            ff = ff,
            debris = sum_or_na(cwd, swd, fwd),
            understory = sum_or_na(bryoid, herb, shrub_lrg, shrub_sm),
            live_trees = sum_or_na(liveTree_lrg, liveTree_sm),
            dead_trees = sum_or_na(stump, deadTree_sm, deadTree_lrg),
            .by = c(location, treatment, rep, NFI_id, year, meas_seq))%>%
  rowwise() %>%
  mutate(above_total = sum_or_na(dead_trees, live_trees, understory, debris),
         below_total = sum_or_na(ff, soil_min, roots),
         total = sum_or_na(above_total, below_total))

rm(climateNFI)