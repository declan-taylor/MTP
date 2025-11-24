# 2. Carbon tables  -----------------------------------------------------------

modTotalTable <- function(tabl, C_pool){  
  tabl %>%
    # change treatment names
    mutate(treatment = gsub(" ", "_", treatment),
           year = gsub("pre-logging", "pre", year),
           year = gsub("1yr post", "1yr", year),
           year = gsub("3yr post", "3yr", year)) %>%
    
    # wider so treatments are horizontal
    pivot_wider(names_from = c(year, treatment),
                values_from = C,
                id_cols = c(AHM, location)) %>%
    
    # name the carbon pool
    mutate(c_pool = C_pool) %>%
    select(c_pool, AHM, location, pre_clearcut, `1yr_clearcut`, `3yr_clearcut`, 
           pre_seed_tree, `1yr_seed_tree`, `3yr_seed_tree`, 
           `pre_30%_retention`, `1yr_30%_retention`, `3yr_30%_retention`, 
           `pre_60%_retention`, `1yr_60%_retention`, `3yr_60%_retention`, 
           pre_control, `3yr_control`) %>%
    arrange(c_pool, AHM, location) %>% 
    gt(rowname_col = NA)
}

modCompTable <- function(tabl){  
  tabl %>%
    # change treatment names
    mutate(treatment = gsub(" ", "_", treatment),
           year = gsub("pre-logging", "pre", year),
           year = gsub("1yr post", "1yr", year),
           year = gsub("3yr post", "3yr", year)) %>%
    
    # wider so treatments are horizontal
    pivot_wider(names_from = c(year, treatment),
                values_from = C,
                id_cols = c(AHM, location, c_pool)) %>%
    
    select(c_pool, AHM, location, pre_clearcut, `1yr_clearcut`, `3yr_clearcut`, 
           pre_seed_tree, `1yr_seed_tree`, `3yr_seed_tree`, 
           `pre_30%_retention`, `1yr_30%_retention`, `3yr_30%_retention`, 
           `pre_60%_retention`, `1yr_60%_retention`, `3yr_60%_retention`, 
           pre_control, `3yr_control`) %>%
    arrange(c_pool, AHM, location) %>% 
    gt(rowname_col = NA)
}

## 2.1 total table ----

totalC_table <- 
  
  # Make the dataframe
  carbon %>%
  
  # sum C reservoirs and average across replicates
  summarise(C = mean(
    rowSums(across(liveRoot_lrg:deadTree_sm), na.rm = TRUE)),
    .by = c(AHM, location, treatment, year, meas_seq)) %>%
  modTotalTable("Total C")

gtsave(totalC_table, "totalC_table.html", path = "./tables")

## 2.2 above ground and component tables ----

above_table <- 
  carbon %>%
  summarise(C = mean(
    rowSums(across(cwd:deadTree_sm), na.rm = TRUE)),
    .by = c(AHM, location, treatment, year, meas_seq)) %>%
  modTotalTable("Aboveground")

gtsave(above_table, "aboveground_table.html", path = "./tables")

aboveComp_table <- 
  carbon %>%
  
  # sum C reservoirs and average across replicates
  summarise(
    cwd        = mean(cwd, na.rm = TRUE),
    sm_debris  = mean(rowSums(across(c(swd, fwd)), na.rm = TRUE)),
    understory = mean(rowSums(across(c(bryoid, herb, shrub_lrg, shrub_sm)), na.rm = TRUE)),
    live_trees = mean(rowSums(across(c(liveTree_lrg, liveTree_sm)), na.rm = TRUE)),
    dead_trees = mean(rowSums(across(c(stump, deadTree_sm, deadTree_lrg)), na.rm = TRUE)),
    .by = c(AHM, location, treatment, year)
  ) %>%
  pivot_longer(
    cols = c(cwd:dead_trees),
    names_to = "c_pool",
    values_to = "C"
  ) %>%
  modCompTable()

gtsave(aboveComp_table, "aboveground_components_table.html", path = "./tables")

## 2.3 below ground and component tables ----


below_table <- 
  carbon %>%
  summarise(C = mean(
    rowSums(across(liveRoot_lrg:ff), na.rm = TRUE)),
    .by = c(AHM, location, treatment, year, meas_seq)) %>%
  modTotalTable("Belowground")

gtsave(below_table, "belowground_table.html", path = "./tables")

belowComp_table <- 
  carbon %>%
  
  # sum C reservoirs and average across replicates
  summarise(
    roots = mean(rowSums(across(c(liveRoot_lrg, liveRoot_sm, stumpRoot)), na.rm = TRUE)),
    soil_min = mean(rowSums(across(c(soil_min_15, soil_min_35, soil_min_55)), na.rm = TRUE)),
    ff = mean(ff, na.rm = TRUE),
    .by = c(AHM, location, treatment, year)
  ) %>%
  pivot_longer(
    cols = c(roots:ff),
    names_to = "c_pool",
    values_to = "C"
  ) %>%
  modCompTable()

gtsave(aboveComp_table, "aboveground_components_table.html", path = "./tables")