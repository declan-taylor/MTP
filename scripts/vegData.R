library(tidyverse)

# VEG DATA PREPARATION------
# load the data
veg2017_2021 <- read_csv("./data/vegetation/veg_ptCov_2017-2021.csv")
# renaming columns
colnames(veg2017_2021) <- c("location", "treatment", "NFI_id", "date", "meas_seq", "plotType", "EC_id", "sppIndex", "spp", "ec_spp_pct", "vegGroup")

## Adding in 2024 data------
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

veg <- bind_rows(veg2017_2021
                 , veg_2024)

rm(veg2017_2021, veg_2024)
## Cleaning veg data------
## Species code strings of concern:
### 1. Species code errors: SMI RAC (4th letter?)------
veg_list <- unique(veg$spp)
grep("^[A-z]{0,3}\\s[A-z]{3}", veg_list, value = TRUE) # list of 7
grep("^[A-z]{4}\\s[A-z]{3}", veg_list, value = TRUE) # list of 553

#### SMI RAC should be SMIL RAC
veg_list[!veg_list %in% grep("^[A-z]{4}\\s[A-z]{3}", veg_list, value = TRUE)]
### double check
grep("^[A-z]{0,3}\\s[A-z]{3}", gsub("^SMI\\sRAC", "^SMIL\\sRAC", veg_list), value = TRUE)

### 2. DOUBLE SPACES------
### search for double spaces
dbl_space <- grep(" {2,}", veg_list, value = TRUE) # 24 unique dbl spaced codes
sgl_space <- gsub(" {2,}", " ", veg_list) 
unique(sgl_space) # 554 long, compared to 577 for dbl_space
### 23 instances where double-spaced and single-spaced strings exist

### 3. NUMBERS, zero(0) INSTEAD OF letter O------
grep("[0-9]", veg_list, value = TRUE) # yields DICR SC0

### 4. NFI 2508005 treatment value------
# Noticing that there are discrepancies between NFI and veg data treatment 
# labels. Notably NFI 2508005 is 30% retention in veg data and 60% retention in 
# the NFI data. Printing the discrepancies for Jean.
treatmentTerminology <- veg %>%
  mutate(treatment = str_to_lower(treatment)) %>%
  select(-c(sppIndex, spp, ec_spp_pct, vegGroup
            , EC_id
  )) %>%
  left_join(plot_IDs, 
            veg,
            by = join_by(NFI_id == NFI_PLOT)) %>%
  filter(treatment != TREATMENT
         # Option to remove rows that are for burned or "dropped" (at RF) 
         # blocks, the strings differ in language but generally match.
         #, !grepl("burn", treatment)
         #, !grepl("dropped", treatment)
         ) %>%
  select(location, treatment, TREATMENT, NFI_id, `FIELD PLOT NO.`) %>%
  arrange(treatment) %>%
  distinct() 

# write_csv(treatmentTerminology,
#           "./info_for_boss/treatment_discrepancies.csv",
#           append = FALSE)

# Checking the rest of the veg data to see where the 30% retention plot 
# actually is. Confirmed from the plot map that ICH5 (2508005) is in fact 60%.
discrepancyAF <- veg %>%
  mutate(treatment = str_to_lower(treatment)) %>%
  select(-c(sppIndex, spp, ec_spp_pct, vegGroup
            , EC_id
            )) %>%
  left_join(plot_IDs, 
            veg,
            by = join_by(NFI_id == NFI_PLOT)) %>%
  filter(location == "AF") %>%
         # It seems as though the issue is between 30% and 60% blocks.
  select(location, treatment, TREATMENT, NFI_id, `FIELD PLOT NO.`) %>%
  arrange(`FIELD PLOT NO.`) %>%
  distinct() 

# write_csv(discrepancyAF,
#          "./info_for_boss/AlexFraser_site_discrepancy.csv",
#          append = FALSE)

rm(treatmentTerminology, discrepancyAF, veg_list)
### 5. Missing measurements------
# Several plots don't have all 3 measurement sequence values, i.e., RF 2505016
# was done in 2018 (0) and 2020 (2) but not in between? Is 2 actually 1?

# This process does not catch duplicates, see 6b. It also does not catch
# instances where an entire plotType (i.e.)
missing_data <- anti_join(
  # Create all combos of location/treatment/NFI_id/meas_seq.
  expand_grid(
    location = unique(veg$location),
    treatment = unique(veg$treatment),
    meas_seq = unique (veg$meas_seq)
  ) %>%
    filter(!grepl("burn", treatment)
              , !grepl("dropped", treatment))
    , 
  # Distinct location/treatment/meas_seq combos in the veg data.
  veg %>%
    select(location:meas_seq, NFI_id) %>%
    # Removing the dropped RF sites.
    filter(!grepl("dropped", treatment)) %>%
    distinct(),
  by = c("location", "treatment", "meas_seq")
)

write_csv(missing_data,
          "./info_for_boss/missing plots.csv",
          append = FALSE)

#### 5b. Duplicated measurements------
duplicate_meas_list <-
  veg %>%
    select(location:meas_seq) %>%
    distinct() %>%
    arrange(location, treatment, NFI_id, meas_seq, date) %>%
    group_by(location, treatment, NFI_id,  meas_seq) %>%
    filter(n() > 1)

duplicate_meas <- veg %>%
  semi_join(duplicate_meas_list, by = c("NFI_id", "meas_seq")) %>%
  arrange(location, treatment, NFI_id, meas_seq, date)
  
write_csv(duplicate_meas_list,
         "./info_for_boss/duplicate_measurements_list.csv",
         append = FALSE)
write_csv(duplicate_meas,
          "./info_for_boss/duplicate_measurements_data.csv",
          append = FALSE)

### Finally, update `veg` with cleaned strings------
veg <- veg %>%
  ungroup() %>%
  mutate(spp = gsub(" {2,}", " ", spp),
         spp = gsub("0", "O", spp),
         spp = gsub("^SMI\\sRAC", "^SMIL\\sRAC", spp),
         spp = gsub("PICE GLA ENG", "PICE ENG GLA", spp),
         # Adding var. latifolia to all of the lodgepole pine data, at all sites
         # except Malcolm Knapp (MK).
         spp = case_when(
           location != "MK" ~ gsub("^(PINU CON)$", "\\1 LAT", spp),
           .default = spp)
         ) %>%
  mutate(treatment = case_when(
    NFI_id == 2508005 ~ "60% retention",
     .default = treatment)) %>%
  filter(!grepl("burn", treatment)
         , !grepl("dropped", treatment)) %>%
  mutate(location = as.factor(location),
         treatment = as.factor(str_to_lower(treatment)),
         plotType = as.factor(plotType),
         EC_id = as.factor(EC_id),
         spp = as.factor(spp),
         vegGroup = as.factor(vegGroup)
  )

##### Extra Exploration
# NOTE that RF has a few things dropped, location may read:
## "RF Control - dropped"
## or "RF clearcur dropped"
## or "control - dropped"
#
# NOTE that AF has burned, location may read:
## SBS - burn OR seed tree (burn), 30% retention (burn), clearcut (burn), 60% retention (burn) at Alex Fraser

# SHANNON CALCULATIONS------------------------------------
## Shannon per plot------
totalShannon <- veg %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, NFI_id, date, meas_seq, spp)) %>%
  # Calculate Shannon Index and richness
  group_by(location, treatment, NFI_id, date, meas_seq) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(total_pct = sum(ec_spp_pct),
            richness = n(),
            shannon = sum(shannon)) %>%
  arrange(meas_seq, NFI_id)

## Shannon grouped by plant type------
groupShannon <- veg %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, NFI_id, date, meas_seq, vegGroup, spp)) %>%
  # Calculate Shannon Index and richness
  group_by(location, treatment, NFI_id, date, meas_seq, vegGroup) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(total_pct = sum(ec_spp_pct),
          richness = n(),
          shannon = sum(shannon)) %>%
  arrange(meas_seq, NFI_id)

## Attach aridity, lat, long, and elevation values to the veg data.------
totalShannon <- left_join(totalShannon,
                          climateNFI,
                          by = c("NFI_id", "treatment"))
groupShannon <- left_join(groupShannon,
                          climateNFI,
                          by = c("NFI_id", "treatment"))
