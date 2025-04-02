# Coastal variation
View(veg %>%
  filter(spp == "PSEU MEN MEN") %>%
  select(location, spp, EC_id, date, NFI_id)
) # All at MK except notably JP 2021-SEP-13 NFI# 2503012

# Interior variation
View(veg %>%
       filter(spp == "PSEU MEN GLA") %>%
       select(location, spp, EC_id, date, NFI_id)
) # Pretty much all the time.

# No variation given
View(veg %>%
       filter(spp == "PSEU MEN") %>%
       select(location, spp, EC_id, date, NFI_id)
) # Only once, 2019-JUN-24 NFI# 2508001

View(veg %>%
       filter(spp == "PSEU MEN MEN" | spp == "PSEU MEN GLA" | spp == "PSEU MEN") %>%
      filter(location == "MK") %>%
       select(location, spp, EC_id, date, NFI_id)
) # Malcolm Knapp has all PSEU MEN MEN except NFI# 2504010 which has an A-layer GLA tree




# COLL LIN only appears in the 2024 data, COLL PAR is the only one pre 2024.
# COLL LIN
unique(grep("^COLL.*", veg_2024$SPECIES, value = TRUE))
unique(grep("^COLL.*", veg2017_2021$SPP, value = TRUE))
unique(grep("^COLL.*", veg$spp, value = TRUE))

# CONIFER GERMINANT: are any of these not conifers?
veg2017_2021 %>%
  filter(EC_id == "D" & vegGroup == "TREE") %>%
  select(spp) %>%
  distinct()

veg %>%
  filter(EC_id == "D" & vegGroup == "CONIFER GERMINANT")
