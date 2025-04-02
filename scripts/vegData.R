library(tidyverse)

# VEG DATA PREPARATION------
## Loading climate data ----
source("./scripts/joining_aridity.R")

## Loading data ----
## Load the 2017-2021 data
veg2017_2021 <- read_csv("./data/vegetation/veg_ptCov_2017-2021.csv")
# renaming columns
colnames(veg2017_2021) <- c("location", "treatment", "NFI_id", "date", "meas_seq", "plotType", "EC_id", "sppIndex", "spp", "ec_spp_pct", "vegGroup")
### Addressing the burned data at Alex Fraser---- 
# Jean and Suzanne decided to include this, so we need to repair the treatment
# info upstream of the rest of the data cleaning.

# Looking for the correct treatments from the climateNFI dataframe
climateNFI %>%
  select(c(NFI_id, treatment)) %>%
  filter(NFI_id %in% unique(
    (filter(veg2017_2021, grepl("burn", treatment)))$NFI_id # burned NFI_id plots
    ))

veg2017_2021 <- veg2017_2021 %>%
  mutate(treatment = case_when(
    NFI_id == 2508011 ~ "seed tree",
    NFI_id == 2508012 ~ "30% retention",
    NFI_id == 2508013 ~ "60% retention",
    NFI_id == 2508014 ~ "clearcut",
    NFI_id == 2508015 ~ "control",
    .default = treatment
  ))
  

### Adding in 2024 data----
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

## Combine and cleaning data ----
## For explanation of the modifications below, see `vegCleaning.R`
veg <- bind_rows(veg2017_2021
                 , veg_2024) %>%
  ungroup() %>%
  # Fix the species codes
  mutate(spp = gsub(" {2,}", " ", spp),
         spp = gsub("0", "O", spp),
         spp = gsub("^SMI RAC$", "SMIL RAC", spp),
         spp = gsub("PICE GLA ENG", "PICE ENG GLA", spp),
         spp = gsub("COLL I.{1,2}", "COLL LIN", spp),
         # Set the unknowns to work with the 4-letter genus system.
         spp = gsub("MOSS UNK", "UNKN MOSS", spp),
         spp = gsub("SHRU UNK(|N)(.*)", "UNKN SHRUB\\2", spp),
         # Adding var. latifolia to all of the lodgepole pine data, at all sites
         # except Malcolm Knapp (MK).
         spp = case_when(
           location != "MK" ~ gsub("^(PINU CON)$", "\\1 LAT", spp),
           .default = spp)
         ) %>%
  mutate(
    treatment = case_when(
      # Fix mixed up treatments
      NFI_id == 2508005 ~ "60% retention",
      NFI_id == 2507004 ~ "seed tree",
      NFI_id == 2507005 ~ "60% retention",
      .default = treatment),
    meas_seq = case_when(
      # Fixed mixed up sequence-year matches
      location == "RF" & meas_seq == 0 & grepl("2018", date) ~ 1,
      .default = meas_seq
    ),
    vegGroup = case_when(
      # Replacing trees in the D layer with germinant conifer status.
      EC_id == "D" & vegGroup == "TREE" ~ "GERMINANT",
      vegGroup == "CONIFER GERMINANT" ~ "GERMINANT",
      .default = vegGroup),
    
    ) %>%
  filter(!grepl("burn", treatment)
         , !grepl("dropped", treatment)) %>%
  mutate(location = as.factor(location),
         treatment = as.factor(str_to_lower(treatment)),
         plotType = as.factor(plotType),
         EC_id = as.factor(EC_id),
         spp = as.factor(spp),
         vegGroup = as.factor(vegGroup),
         meas_seq = as.factor(meas_seq)
  )

rm(veg2017_2021, veg_2024)

# SHANNON CALCULATIONS------------------------------------
## Shannon per plot
totalShannon <- veg %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, NFI_id, meas_seq, spp)) %>%
  # Calculate Shannon Index and richness
  group_by(location, treatment, NFI_id, meas_seq) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(richness = n_distinct(spp),
          total_pct = sum(ec_spp_pct),
            shannon = sum(shannon)) %>%
  arrange(meas_seq, NFI_id)

## Shannon grouped by plant type
groupShannon <- veg %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, NFI_id, meas_seq, vegGroup, spp)) %>%
  # Calculate Shannon Index and richness by group
  group_by(location, treatment, NFI_id, meas_seq, vegGroup) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(total_pct = sum(ec_spp_pct),
          richness = n_distinct(spp),
          shannon = sum(shannon))

## Data frames for models ----
# Loading climate data
source("./scripts/joining_aridity.R")

# Creating 0 row for 2502002 1-yr post, which actually had nothing living.
NAR.2502002 <- 
  groupShannon %>%
  filter(NFI_id == 2502002, meas_seq == 1) %>%
  mutate(total_pct = 0,
         richness = 0,
         shannon = 0) %>%
  add_row(location = factor("NAR"), treatment = factor("seed tree"), NFI_id = 2502002, meas_seq = factor("1"), vegGroup = "TOTAL", total_pct = 0, richness = 0, shannon = NA)

shannon <- groupShannon %>%
  ungroup() %>%
  # Add the total rows back in.
  bind_rows(totalShannon%>%
              mutate(vegGroup = "TOTAL")) %>%
  bind_rows(NAR.2502002) %>%
  # Transform data to make each veg Group it's own column.
  pivot_wider(id_cols = c("location", "treatment", "NFI_id", "meas_seq"),
              names_from = vegGroup,
              #names_prefix = "shannon",
              values_from = shannon) %>%
  left_join(climateNFI,
            by = c("NFI_id", "treatment"))

richness <- groupShannon %>%
  ungroup() %>%
  # Add the total rows back in.
  bind_rows(totalShannon%>%
              mutate(vegGroup = "TOTAL")) %>%
  bind_rows(NAR.2502002) %>%
  # Transform data to make each veg Group it's own column.
  pivot_wider(id_cols = c("location", "treatment", "NFI_id", "meas_seq"),
              names_from = vegGroup,
              #names_prefix = "shannon",
              values_from = richness) %>%
  # NA indicates richness = 0.
  replace(is.na(.), 0) %>%
  left_join(climateNFI,
            by = c("NFI_id", "treatment"))

rm(NAR.2502002)
