# All of the code bits I used to hunt through, clean, and fix the veg data.
# Only the code which assembles and tidies the actual data is left in `vegData.R`,
# this script is how I came to the modifications in that script.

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

### 4. NFI and veg data treatment discrepancies ------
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

# Noticing that for 2507004 and 2507005, the NFIclimate sheet calls 004 "seed" and 005 
# "60%", and the veg sheet vice versa. 2025.02.24 confirmed with Jean that the
# climateNFI sheet is correct.
View(veg %>% dplyr::filter(NFI_id == "2507004" | NFI_id == "2507005"))
View(climateNFI %>% dplyr::filter(NFI_id == "2507004" | NFI_id == "2507005"))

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

#write_csv(missing_data,
#          "./info_for_boss/missing plots.csv",
#          append = FALSE)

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

#write_csv(duplicate_meas_list,
#          "./info_for_boss/duplicate_measurements_list.csv",
#          append = FALSE)
#write_csv(duplicate_meas,
#          "./info_for_boss/duplicate_measurements_data.csv",
#          append = FALSE)


##### Extra Exploration
# NOTE that RF has a few things dropped, location may read:
## "RF Control - dropped"
## or "RF clearcur dropped"
## or "control - dropped"
#
# NOTE that AF has burned, location may read:
## SBS - burn OR seed tree (burn), 30% retention (burn), clearcut (burn), 60% retention (burn) at Alex Fraser
