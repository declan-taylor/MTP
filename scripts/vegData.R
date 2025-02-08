library(tidyverse)

#####Veg data preparation------
# load the data
veg <- read_csv("./data/vegetation/veg_ptCov_2017-2021.csv")
# renaming columns
colnames(veg) <- c("location", "treatment", "NFI_id", "date", "meas_seq", "plotType", "EC_id", "sppIndex", "spp", "ec_spp_pct", "vegGroup")

######Cleaning veg data------
# Ensuring factors are appropriate
veg_list <- unique(veg$spp)
## Species code strings of concern:
## 1. SMI RAC (4th letter?)
grep("^[A-z]{0,3}\\s[A-z]{3}", veg_list, value = TRUE) # list of 7
grep("^[A-z]{4}\\s[A-z]{3}", veg_list, value = TRUE) # list of 553
### noticing 2 terms of wrong_length not in veg_list
veg_list[!veg_list %in% grep("^[A-z]{4}\\s[A-z]{3}", veg_list, value = TRUE)]
### SMI RAC should be SMIL RAC
### double check
grep("^[A-z]{0,3}\\s[A-z]{3}", gsub("^SMI\\sRAC", "^SMIL\\sRAC", veg_list), value = TRUE)

## 2. DOUBLE SPACES
### search for double spaces
dbl_space <- grep(" {2,}", veg_list, value = TRUE) # 24 unique dbl spaced codes
sgl_space <- gsub(" {2,}", " ", veg_list) 
unique(sgl_space) # 554 long, compared to 577 for dbl_space
### 23 instances where double-spaced and single-spaced strings exist

## 3. NUMBERS, zero(0) INSTEAD OF letter O
grep("[0-9]", veg_list, value = TRUE) # yields DICR SC0

## update `veg` with cleaned strings
veg <- veg %>%
  mutate(spp = gsub(" {2,}", " ", spp),
         spp = gsub("0", "O", spp),
         spp = gsub("^SMI\\sRAC", "^SMIL\\sRAC", spp)) %>%
  mutate(location = as.factor(location))

##### Extra Exploration
# NOTE that RF has a few things dropped, location may read:
## "RF Control - dropped"
## or "RF clearcur dropped"

##### SHANNON CALCULATIONS------------------------------------
######Shannon per plot------
totalShannon <- veg %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  group_by(location, treatment, NFI_id, date, meas_seq, spp) %>%
  summarise(ec_spp_pct = sum(ec_spp_pct)) %>%
  # Calculate Shannon Index and richness
  group_by(location, treatment, NFI_id, date, meas_seq) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  summarise(total_pct = sum(ec_spp_pct),
            richness = n(),
            shannon = sum(shannon)) %>%
  arrange(meas_seq, NFI_id)

######Shannon grouped by plant type------
groupShannon <- veg %>%
  # Sum percent cover when the same species reoccurs across multiple EC levels
  group_by(location, treatment, NFI_id, date, meas_seq, vegGroup, spp) %>%
  summarise(ec_spp_pct = sum(ec_spp_pct)) %>%
  # Calculate Shannon Index and richness
  group_by(location, treatment, NFI_id, date, meas_seq, vegGroup) %>%
  mutate(pi = ec_spp_pct/sum(ec_spp_pct),
         shannon = - pi * log(pi)) %>%
  summarise(total_pct = sum(ec_spp_pct),
            richness = n(),
            shannon = sum(shannon)) %>%
  arrange(meas_seq, NFI_id)

