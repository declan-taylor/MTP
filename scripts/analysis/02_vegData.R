# VEGETATION DATA PREPARATION -----------------------------------------------------------
#' @Description: Code that appears in the knitted `Veg Report.Rmd` but doesn't
#' exist in a dedicated script. This script isn't intended to be run, rather it 
#' is a stable backup of some of the code in the report.

#' @Author Declan Taylor
#' @Date 20 April 2025



# 1. Data preparation --------------------------------------------------------

library(tidyverse)

# Climate and NFI
source("./scripts/analysis/01_joining_aridity.R")

## 1.1 Load the 2017-2021 data ----

veg2017_2021 <- read_csv("./data/vegetation/veg_ptCov_2017-2021.csv")
# renaming columns
colnames(veg2017_2021) <- c("location", "treatment", "NFI_id", "date", "meas_seq", "plotType", "EC_id", "sppIndex", "spp", "ec_spp_pct", "vegGroup")

## 1.2 Adding in 2024 data----

## veg_2024 combines all of the 2024 files Jean gave me, which I've put in the 
## "raw 2024" folder. This process can easily be repeated for future years by
# coalescing the data to the same format as the original veg data binding the 
# rows as I've done.

veg_2024 <- list.files(path = "./data/vegetation/raw2024",
                      pattern = "*.csv", full.names = TRUE) %>%
  map(read_csv, show_col_types = FALSE) %>%  # Read each CSV
  list_rbind() %>%
  mutate(SPECIES = sub("^(LICHEN.*)", "UNKN \\1", SPECIES),
         SPECIES = case_when(
           # Putting spaces in the species codes to match the original veg data. 
           # Putting a space after POA, or after the 4th character if not POA.
           grepl("POA.*", SPECIES) ~ sub("^(.{3})(.*)$", "\\1 \\2", SPECIES),
           .default = sub("^(.{4})(.*)$", "\\1 \\2", SPECIES)
           ),
        SPECIES = coalesce(str_c(SPECIES, SPP_VARIETY, sep = " "), SPECIES, SPP_VARIETY),
        TREATMENT = gsub("30RET", "30% retention", TREATMENT),
        TREATMENT = gsub("60RET", "60% retention", TREATMENT),
        TREATMENT = gsub("SEED.*", "seed tree", TREATMENT)) %>%
  select(-c("SPP_VARIETY"))

colnames(veg_2024) <- c("location", "treatment", "NFI_id", "date", "meas_seq", "plotType", "EC_id", "sppIndex", "spp", "ec_spp_pct", "vegGroup")

## 1.3 Combine and cleaning data ----

veg <- bind_rows(veg2017_2021, veg_2024) %>%
  ungroup() %>%
  
  # Fix the species codes on direction from Jean, largely reflecting typos and
  # obvious mistakes.
  mutate(spp = gsub(" {2,}", " ", spp),
         spp = gsub("0", "O", spp),
         spp = gsub("^SMI RAC$", "SMIL RAC", spp),
         spp = gsub("PICE GLA ENG", "PICE ENG GLA", spp),
         spp = gsub("PICE GLA$", "PICE ENG GLA", spp),
         spp = gsub("^PSEU MEN$", "PSEU MEN MEN", spp),
         spp = gsub("COLL I.{1,2}", "COLL LIN", spp),
         spp = gsub("ACTA RUB", "ACTE RUB", spp),
         spp = gsub("ALLI CAN", "ALLI CER", spp),
         spp = gsub("ALNU SIT", "ALNU VIR", spp),
         spp = gsub("ALNU SPP", "ALNU VIR", spp),
         spp = gsub("BRYO EUS", "BRYOFUS", spp),
         spp = gsub("MAHO SPP", "MAHO AQU", spp),
         spp = gsub("ACER GLA$", "ACER GLA DOU", spp),
         # Set the unknowns to work with the 4-letter genus system. Could make these more general.
         spp = gsub("MOSS UNK", "UNKN MOSS", spp),
         spp = gsub("SHRU UNK(|N)(.*)", "UNKN SHRUB\\2", spp),
         
         # Adding var. latifolia to all of the lodgepole pine data, at all sites
         # except Malcolm Knapp (MK).
         spp = case_when(
           location != "MK" ~ gsub("^(PINU CON)$", "\\1 LAT", spp),
           .default = spp),
         
         # Fixing the veg groups where species are assigned more than one.
         vegGroup = case_when(
           spp == "LARI OCC" ~ "TREE",
           spp == "ABIE GRA" ~ "TREE",
           spp == "TORT RUR" ~ "BRYOID",
           spp == "PTIL CRI" ~ "BRYOID",
           spp == "CAMP ROT" ~ "BRYOID",
           spp == "RUBU URS" ~ "SHRUB",
           spp == "VACC SCO" ~ "SHRUB",
           spp == "VACC CAE" ~ "SHRUB",
           spp == "JUNI SCO" ~ "SHRUB",
           spp == "SANG CAN" ~ "HERB",
           spp == "LYCO ANN" ~ "HERB",
           spp == "ORTH SEC" ~ "HERB",
           .default = vegGroup)
         ) %>%
  
  # More species code fixes, this time from an external dataframe 
  # removing the factorial nature of spp to support merging in the external dataframe
  mutate(spp = as.character(spp)) |>
  left_join(read_csv("./data/vegetation/sppCode_fixes.csv",
                     col_names = c("location", "NFI_id", "treatment", "rep", "date", "meas_seq", "plotRad", "EC_id", "sppIndex", "spp_new")) %>%
              select(NFI_id, meas_seq, EC_id, sppIndex, spp_new) %>%
              mutate(EC_id = as.factor(EC_id)))  |>
  
  # When the new sppCode is different, replace the old one with the new one.
    mutate(spp = case_when(spp != spp_new ~ spp_new,
                           .default = spp),
           spp = as.factor(spp)) |>
  dplyr::select(-c(spp_new)) %>%
  
  mutate(
    # Fix mixed up treatments
    treatment = case_when(
      NFI_id == 2508005 ~ "60% retention",
      NFI_id == 2507004 ~ "seed tree",
      NFI_id == 2507005 ~ "60% retention",
      .default = str_to_lower(treatment)),
    
    # Replacing trees in the D layer with germinant conifer status.
    vegGroup = case_when(
      EC_id == "D" & vegGroup == "TREE" ~ "GERMINANT",
      vegGroup == "CONIFER GERMINANT" ~ "GERMINANT",
      .default = vegGroup),
    ) %>%
  
  filter(
    # Remove dropped treatments
    !grepl("dropped", treatment),
    
    # Remove burnt treatments
    !grepl("burn", treatment),
    
    # Remove all year-1 controls because it's only 3 sites.
    !(meas_seq == 1 & treatment == "control"),
    
    # Remove RF replicate 4
    !(NFI_id %in% c(2505016, 2505017, 2505018, 2505019, 2505020)),
    
    # Droppipng germinants? They should maybe still be present in total richness calculations?
    # !(vegGroup == "GERMINANT"),
    
    # Remove outlier bryoid from PH 2507003
    !(meas_seq == 1 & NFI_id == 2507003 & spp == "PLEU SCH" & ec_spp_pct == 85),
    # Remove outlier shrubs from RF 2505013 AND JP 2503010
    !(meas_seq == 2 & (NFI_id == 2505013 | NFI_id == 2503010) & vegGroup == "SHRUB"),
    
    # TB year-3 there is no A-layer; trees should be removed so B1 doesn't 
    # represent tree pct cov. And RF#2505011.
    !(meas_seq == 2 & location == "TB" & vegGroup == "TREE"),
    !(meas_seq == 2 & NFI_id == "2505011" & vegGroup == "TREE")) %>%
  
  mutate(location = as.factor(location),
         treatment = as.factor(treatment),
         plotType = as.factor(plotType),
         EC_id = as.factor(EC_id),
         spp = as.factor(spp),
         vegGroup = as.factor(vegGroup),
         meas_seq = as.factor(meas_seq)) %>%
  
  mutate(
    # order the factors properly
    treatment = factor(treatment, levels=c('clearcut',
                                    'seed tree',
                                    '30% retention',
                                    '60% retention', 
                                    'control')),
    
    # Create a numeric retention variable
    retention = case_when(
           treatment == "clearcut" ~ 0,
           treatment == "seed tree" ~ 0.1,
           treatment == "30% retention" ~ 0.3,
           treatment == "60% retention" ~ 0.6,
           treatment == "control" ~ 1),
    
    # Create a more discriptive "year" column from meas_seq
    year = case_when(
      # Give the meas_seq more descriptive names, and set a corresponding "year" index.
      meas_seq == 0 ~ "pre-logging",
      meas_seq == 1 ~ "1yr post",
      meas_seq == 2 ~ "3yr post"),
    
    year = factor(year, levels=c('pre-logging',
                                           '1yr post',
                                           '3yr post'))
    )

rm(veg2017_2021, veg_2024)

# 2. SHANNON + RICHNESS CALCULATIONS  ------------------------------------------

## 2.1 Calculating shannon and richness per plot----

total_calcs <- veg %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, retention, treatment, NFI_id, meas_seq, year, spp)) %>%
  # Calculate Shannon Index and richness
  group_by(location, treatment, retention, NFI_id, meas_seq, year) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(richness = n_distinct(spp),
          total_pct = sum(ec_spp_pct),
            shannon = sum(shannon)) %>%
  arrange(meas_seq, NFI_id)

understory_calcs <- veg %>%
  filter(vegGroup %in% c("BRYOID", "HERB", "SHRUB")) %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, retention, treatment, NFI_id, meas_seq, year, spp)) %>%
  # Calculate Shannon Index and richness
  group_by(location, treatment, retention, NFI_id, meas_seq, year) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(richness = n_distinct(spp),
          total_pct = sum(ec_spp_pct),
          shannon = sum(shannon)) %>%
  arrange(meas_seq, NFI_id)

## 2.2 Calculating shannon and richness per veg group ----

group_calcs <- veg %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, retention, NFI_id, meas_seq, year, vegGroup, spp)) %>%
  # Calculate Shannon Index and richness by group
  group_by(location, treatment, retention, NFI_id, meas_seq, year, vegGroup) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(total_pct = sum(ec_spp_pct),
          richness = n_distinct(spp),
          shannon = sum(shannon))

# 3. Assemble the data frames for modelling ------------------------------------

# Creating 0 row for 2502002 1-yr post, which actually had nothing living.

NAR.2502002 <- 
  group_calcs %>%
  filter(NFI_id == 2502002, meas_seq == 1) %>%
  add_row(location = factor("NAR"), treatment = factor("seed tree"), retention = 0.1, NFI_id = 2502002, meas_seq = factor("1"), year = factor("1yr post"),
          vegGroup = factor(c("TOTAL", "UNDER", "BRYOID", "SHRUB", "HERB", "TREE")), total_pct = 0, richness = 0, shannon = 0)

# Creating pre-logging data
pre_logging <- bind_rows(
  total_calcs %>%
    filter(meas_seq == 0) %>% # pre logging at plot-level
    mutate(vegGroup = as.factor("TOTAL")), # assign "TOTAL" veg Group
  understory_calcs %>%
    filter(meas_seq == 0) %>% # pre logging at plot-level
    mutate(vegGroup = as.factor("UNDER")),
  filter(group_calcs, meas_seq == 0), # pre logging by veg group
)

## 3.1 Shannon ---- 

shannon <- group_calcs %>%
  ungroup() %>%
  # Add total, and understory, note that they != the sum of the veg groups; rather it is the plot-level Shannon calculations.
  bind_rows(total_calcs%>%
              mutate(vegGroup = "TOTAL")) %>%
  bind_rows(understory_calcs %>%
              mutate(vegGroup = "UNDER")) %>%
  bind_rows(NAR.2502002) %>%
  
  # Remove pre-logging from long data
  filter(meas_seq != 0) %>%
  
  # Transform data to make each veg Group it's own column.
  pivot_wider(id_cols = c("location", "treatment", "retention", "NFI_id", "meas_seq", "year"),
              names_from = vegGroup,
              #names_prefix = "shannon",
              values_from = shannon) %>%
  
  # Add pre-logging as it's own column
  left_join(pre_logging %>%
              pivot_wider(id_cols = c("location", "treatment", "NFI_id"),
                          names_from = vegGroup,
                          names_prefix = "pre",
                          values_from = shannon),
            by = c("location", "treatment", "NFI_id")) %>%
  
  # Add a canopy percent cover value in place of the treatment value.
  left_join(veg %>%
              filter(EC_id == "A") %>% # Do we want shrubs to be part of the canopy calculation or only trees?
              reframe(canopy = sum(ec_spp_pct),
                      .by = c(NFI_id, meas_seq, year)), # Creating canopy dataframe with join keys.
            by = c("NFI_id", "meas_seq", "year")) %>%
  replace(is.na(.), 0) %>% # All NAs are true 0s.
  
  # Add climate data
  left_join(climateNFI %>%
              select(NFI_id, treatment, AHM, replicate),
            by = c("NFI_id", "treatment"))

## 3.2 Richness -----

richness <- group_calcs %>%
  ungroup() %>%
  
  # Add all-functional-group values
  bind_rows(total_calcs%>%
              mutate(vegGroup = "TOTAL")) %>%
  bind_rows(understory_calcs %>%
              mutate(vegGroup = "UNDER")) %>%
  bind_rows(NAR.2502002) %>%
  
  # Remove pre-logging from long data
  filter(meas_seq != 0) %>%
  
  # Transform data to make each veg Group it's own column.
  pivot_wider(id_cols = c("location", "treatment", "retention", "NFI_id", "meas_seq", "year"),
              names_from = vegGroup,
              values_from = richness) %>%
  
  # Add pre-logging back in as it's own column
  left_join(pre_logging %>%
              pivot_wider(id_cols = c("location", "treatment", "NFI_id"),
                          names_from = vegGroup,
                          names_prefix = "pre",
                          values_from = richness),
            by = c("location", "treatment", "NFI_id")) %>%
  
  # Add a canopy percent cover value in place of the treatment value.
  left_join(veg %>%
              filter(EC_id == "A") %>% # Do we want shrubs to be part of the canopy calculation or only trees?
              reframe(canopy = sum(ec_spp_pct),
                      .by = c(NFI_id, meas_seq, year)),
            by = c("NFI_id", "meas_seq", "year")) %>%
  replace(is.na(.), 0) %>% # All NAs are true 0s.
  # Add climate data
  left_join(climateNFI %>%
              select(NFI_id, treatment, AHM, replicate),
            by = c("NFI_id", "treatment"))



## 3.3 Percent Cover ----

pctCov <- group_calcs %>%
  ungroup() %>%
  bind_rows(total_calcs%>%
              mutate(vegGroup = "TOTAL")) %>%
  bind_rows(understory_calcs %>%
              mutate(vegGroup = "UNDER")) %>%
  bind_rows(NAR.2502002) %>%
  filter(meas_seq != 0) %>%
  
  # Converting percent cover to a decimal percent to see if it helps the models. Still can exceed 1.
#  mutate(total_pct = total_pct/100) %>% 
  
  
  pivot_wider(id_cols = c("location", "treatment", "retention", "NFI_id", "meas_seq", "year"),
              names_from = vegGroup,
              values_from = total_pct) %>%
  left_join(pre_logging %>%
              pivot_wider(id_cols = c("location", "treatment", "NFI_id"),
                          names_from = vegGroup,
                          names_prefix = "pre",
                          values_from = total_pct),
            by = c("location", "treatment", "NFI_id")) %>%
  replace(is.na(.), 0) %>% # All NAs are true 0s.
  left_join(climateNFI %>%
              select(NFI_id, treatment, AHM, replicate),
            by = c("NFI_id", "treatment"))


# 4. Export master dataframe ----
write_csv(veg, here("data/data_export/raw_vegetation.csv"))
write_csv(shannon, here("data/data_export/shannon.csv"))
write_csv(richness, here("data/data_export/richness.csv"))
write_csv(pctCov, here("data/data_export/abundance.csv"))

# ————————----
veg_long <- group_calcs %>%
  ungroup() %>%
  add_row(filter(NAR.2502002, vegGroup != "TOTAL")) %>% # 2502002 has nothing alive
  # Drop pre-logging
  filter(meas_seq != 0) %>%
  # Add pre-logging back in as it's own column
  left_join(pre_logging %>%
              select(-c(retention, meas_seq, year, total_pct)) %>%
              rename_with(~ paste0("pre_", .x), c(richness, shannon)),
            by = c("location", "treatment", "NFI_id", "vegGroup")) %>%
  # Create canopy column  
  left_join(veg %>%
              filter(EC_id == "A") %>% # Do we want shrubs to be part of the canopy calculation or only trees?
              reframe(canopy = sum(ec_spp_pct),
                      .by = c(NFI_id, meas_seq, year)),
            by = c("NFI_id", "meas_seq", "year")) %>%
  replace(is.na(.), 0) %>% # All NAs are true 0s.
  # Add climate data
  left_join(climateNFI %>%
              select(NFI_id, treatment, AHM, replicate),
            by = c("NFI_id", "treatment"))

rm(NAR.2502002, pre_logging)
