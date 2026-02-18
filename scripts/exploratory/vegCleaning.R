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
### 5. MISSING MEASUREMENTS ------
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

### 6. DUPLICATE MEASUREMENTS------
duplicate_meas_list <-
  veg %>%
  select(location:meas_seq) %>%
  distinct() %>%
  arrange(location, treatment, NFI_id, meas_seq, date) %>%
  group_by(location, treatment, NFI_id,  meas_seq) %>%
  filter(n() > 1)
  
pre.log.duplicates.AF <- duplicate_meas_list %>%
  ungroup() %>%
  left_join(groupShannon %>%
              filter(vegGroup == "TREE") %>%
              select(NFI_id, date, richness, shannon, total_pct),
            by = c("NFI_id", "date")) %>%
  mutate(year = as.factor(sub("^([0-9]{4}).*", "\\1", date))) %>%
  filter(meas_seq == 0) %>%
  pivot_wider(id_cols = c("location", "treatment", "NFI_id", "meas_seq"),
              names_from = year,
              values_from = c("total_pct", "richness", "shannon"))

duplicate_meas <- veg %>%
  semi_join(duplicate_meas_list, by = c("NFI_id", "meas_seq")) %>%
  arrange(location, treatment, NFI_id, meas_seq, date)

# New tactic to hunt for idential lines of data, except for the date and measurement sequence.
duplicates <- janitor::get_dupes(veg,
                                 c(location, treatment, plotType, EC_id, sppIndex, spp, ec_spp_pct, vegGroup)) %>%
  arrange(NFI_id, EC_id, meas_seq, sppIndex) # exploring Janitor dupe tags

exact.duplicates <- janitor::get_dupes(veg,
                                 c(location, treatment, plotType, EC_id, sppIndex, spp, ec_spp_pct, vegGroup, NFI_id, date, meas_seq)) %>%
  arrange(NFI_id, EC_id, meas_seq, sppIndex) # exploring Janitor dupe tags

duplicates <- veg %>%
  filter(location == "RF" & EC_id == "A") %>%
  arrange(NFI_id, EC_id, meas_seq, sppIndex) # honing in on Redfish

#write_csv(duplicate_meas_list,
#          "./info_for_boss/duplicate_measurements_list.csv",
#          append = FALSE)
# write_csv(pre.log.duplicates.AF,
#          "./info_for_boss/pre logging duplicates AF.csv")
# write_csv(duplicates,
#          "./info_for_boss/duplicate_measurements_data.csv",
#          append = FALSE)

#### Final comparison to Jean's data----
# FEB 26 NOTE TO SELF. Do this again with the 2018 and 2016 data merged.
# Load Jean's grouped data
vegJean <- read_csv("./data/vegetation/veg_byGroup_2017-2021.csv") %>%
  mutate(meas_seq = as.factor(case_when(
    `yrs POSTLOG` == "pre" ~ 0,
    `yrs POSTLOG` == "1" ~ 1,
    `yrs POSTLOG` == "3" ~ 2
    ))) %>%
  rename(vegGroup = GROUP,
         location = LOC,
         NFI_id = NFI_PLOT) %>%
  select(-c("yrs POSTLOG", "group #", "TREAT"))

coalesceVeg <- groupShannon %>%
  bind_rows(totalShannon%>%
              mutate(vegGroup = "TOTAL")) %>%
  arrange(location, NFI_id, meas_seq, vegGroup) %>%
  left_join(vegJean,
            by = c("location", "NFI_id", "meas_seq", "vegGroup")) %>%
  filter(vegGroup != "TOTAL")
  
# It appears someone has ignored the 0.1% measurements at JAF and JP for the 1yr post data.
coalesceVeg %>%
  filter(richness > RICHNESS &
        total_pct > `% COVER`)

coalesceVeg %>% 
  filter(richness > RICHNESS & total_pct > `% COVER`) %>%
  group_by(treatment) %>%
  tally() # Not done to any controls. 

veg %>%
  filter(ec_spp_pct == 0.1
         , treatment == "control",
         location == "JP"
         ) %>%
  distinct(NFI_id, meas_seq, .keep_all = TRUE) # Confirm that ditching the 0.1s was done quite selectively.
## 295 rows total: this means that there are 295 plot records with 1 or more species 
## at 0.1%, far more than what is excluded (39 instances).
## 0.1% occurred in 41 times control NFI observations, including 6 times at JAF 
## (B2, C), and 5 times at JP (A, B2, C)

## RESULT: we will be including the 0.1s.

# Looking at missing / duped cover data.
coalesceVeg %>% # 12 instances where jean's tree % cov is much larger than mine.
  filter((total_pct+3) < `% COVER` & vegGroup == "TREE"
         & !(location == "AF" & meas_seq == 0)) # ignore year 0 AF, I have to coalese the 2018 values data.

veg %>%
  filter(vegGroup == "TREE" & NFI_id == 2503001 & meas_seq == 2) 
# JP 2503001 I'm missing a bit of data it seems. Richness is the same. It's fine. Doesn't match pervious data.
# TB 2506001 is missing it's A layer, as noted by Jean. It's a copy of the 2021 (1 yr post) data.
# TB 2506009 is missing its A layer, it's a copy of the 2021 (1 yr post) data.


##### Extra Exploration
# NOTE that RF has a few things dropped, location may read:
## "RF Control - dropped"
## or "RF clearcur dropped"
## or "control - dropped"
#
# NOTE that AF has burned, location may read:
## SBS - burn OR seed tree (burn), 30% retention (burn), clearcut (burn), 60% retention (burn) at Alex Fraser

# DOUBLE CHECKING VEG CALCULATIONS----
## 1. looking for high % cover in clearcuts
groupShannon %>%
  filter(treatment == "clearcut", total_pct > 5, meas_seq != 0, vegGroup == "TREE")

write_csv(groupShannon %>%
            filter(treatment == "clearcut", total_pct > 5, meas_seq != 0, vegGroup == "TREE"),
          file = "./info_for_boss/clearcut_info.csv")

veg %>%
  filter(NFI_id == 2504004, vegGroup == "TREE", meas_seq == 2)

## 2. Richness calculations
richness %>%
  mutate(check_total = BRYOID + SHRUB + HERB + TREE) %>%
  filter(TOTAL != check_total) %>%  # 20 of the total richness
  mutate(check_total = check_total + GERMINANT) %>%
  filter(TOTAL != check_total) %>%
  mutate(check_total = check_total - GERMINANT) %>%
  mutate(difference = TOTAL - check_total) 
  # Difference between total and check_total is less than richness of germinants.

## 3. Missing veg groups
shannon %>% 
  filter(is.na(BRYOID) | is.na(HERB) | is.na(SHRUB) | is.na(TREE))

write_csv(
richness %>% select(-c(GERMINANT)) %>%
  filter(is.na(BRYOID) | is.na(HERB) | is.na(SHRUB) | is.na(TREE)) %>% 
  arrange(meas_seq, treatment)
, file = "./info_for_boss/missing_veg.csv")



### 4. Addressing the burned data at Alex Fraser---- 

#' Spring2025: Jean and Suzanne decided to include this, so we need to repair the treatment
#' info upstream of the rest of the data cleaning.
#' Fall 2025: I really don't think we should be including the burned data, so 
#' I commented out the code below, removed it from vegData.R, and left it in vegCleaning.R.

# Looking for the correct treatments from the climateNFI dataframe

climateNFI %>%
  select(c(NFI_id, treatment)) %>%
  filter(NFI_id %in% unique(
    (filter(veg2017_2021, grepl("burn", treatment)))$NFI_id # burned NFI_id plots
  ))

#veg2017_2021 <- veg2017_2021 %>%
#  mutate(treatment = case_when(
#    NFI_id == 2508011 ~ "seed tree",
#    NFI_id == 2508012 ~ "30% retention",
#    NFI_id == 2508013 ~ "60% retention",
#    NFI_id == 2508014 ~ "clearcut",
#    NFI_id == 2508015 ~ "control",
#    .default = treatment
#  ))
