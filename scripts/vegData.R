library(tidyverse)

# VEG DATA PREPARATION------
# load the data
veg <- read_csv("./data/vegetation/veg_ptCov_2017-2021.csv")
# renaming columns
colnames(veg) <- c("location", "treatment", "NFI_id", "date", "meas_seq", "plotType", "EC_id", "sppIndex", "spp", "ec_spp_pct", "vegGroup")

## Cleaning veg data------
# Ensuring factors are appropriate
veg_list <- unique(veg$spp)

# Showing which years we have data for: TwoBit, Peterhope, and Venebles don't
# have the latest data.
View(veg %>%
       select(location, NFI_id, meas_seq) %>%
       summarise(meas_seq = toString(unique(meas_seq)),
                 .by = location, NFI_id) %>%
       distinct()
)

## Species code strings of concern:
### 1. SMI RAC (4th letter?)------
grep("^[A-z]{0,3}\\s[A-z]{3}", veg_list, value = TRUE) # list of 7
grep("^[A-z]{4}\\s[A-z]{3}", veg_list, value = TRUE) # list of 553

#### Noticing 2 terms of wrong_length are not in the veg_list: SMI RAC should 
#### be SMIL RAC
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
#           "./treatment_discrepancies.csv",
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
#          "./AlexFraser_site_discrepancy.csv",
#          append = FALSE)

rm(treatmentTerminology, discrepancyAF, veg_list)
### 6. Missing measurements------
# Several plots don't have all 3 measurement sequence values, i.e., RF 2505016
# was done in 2018 (0) and 2020 (2) but not in between? Is 2 actually 1?

### Finally, update `veg` with cleaned strings------
veg <- veg %>%
  ungroup() %>%
  mutate(spp = gsub(" {2,}", " ", spp),
         spp = gsub("0", "O", spp),
         spp = gsub("^SMI\\sRAC", "^SMIL\\sRAC", spp)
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
