# Investigate the burned SBS site, through comparison with the other two sites 
# at Alex Fraser. Focus on crown cover.
library(tidyverse)
library(ggplot2)
library(patchwork)

# 1. Import Data ---------------------------------------------------------------

veg_burn <- read_csv("./data/vegetation/veg_ptCov_2017-2021.csv")
colnames(veg_burn) <- c("location", "treatment", "NFI_id", "date", "meas_seq", "plotType", "EC_id", "sppIndex", "spp", "ec_spp_pct", "vegGroup")

## 1a. climate data----
plot_IDs <- read_csv("./data/NFI_plot_list.csv") %>%
  drop_na(NFI_PLOT) %>%
  # Functions to account for site name differences between the NFI plot 
  # list and site-climate CSVs.
  mutate(LOCATION = as_factor(LOCATION)) %>%
  mutate(LOCATION = case_match(LOCATION, 
                               "Narrows Creek" ~ "Narrows",
                               "Redfish Creek" ~ "Redfish",
                               "Two-Bit Creek" ~ "Two-Bit",
                               "Peterhope Lake" ~ "Peterhope",
                               .default = LOCATION))

# Use lat long and elevation from plot list CSV, not this one.
climate <- read_csv("./data/climate/1981-2010_site-climate.csv") %>%
  mutate(LOCATION = case_match(LOCATION, 
                               "Narrows Creek" ~ "Narrows",
                               .default = LOCATION)) %>%
  select(-c("Lat", "Long", "Elev (m)"))

burnClimate <- full_join(
  climate,
  plot_IDs,
  by = c("LOCATION", "REPLICATE"),
  suffix = c(".x", ".y"),
  keep = FALSE,
  na_matches = c("na"),
  multiple = "all") %>%
  rename(lat = "Lat",
         long = "Long",
         elev_m = "Elev (m)",
         treatment = "TREATMENT",
         NFI_id = "NFI_PLOT") %>%
  filter(!grepl("dropped", treatment)) %>%
  mutate(treatment = as.factor(treatment),
         AHM = as.factor(AHM))

rm(climate, plot_IDs)

## 1b. Clean up burn data as we do in the vegData.R workflow.----
burnAF <- veg_burn %>%
  ungroup() %>%
  # Fix the species codes
  mutate(spp = gsub(" {2,}", " ", spp),
         spp = gsub("0", "O", spp),
         spp = gsub("^SMI RAC$", "SMIL RAC", spp),
         spp = gsub("PICE GLA ENG", "PICE ENG GLA", spp),
         spp = gsub("^PSEU MEN$", "PSEU MEN MEN", spp),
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
    # Fix treatment and sequence year irregularities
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
    # Replacing trees in the D layer with germinant conifer status.
    vegGroup = case_when(
      EC_id == "D" & vegGroup == "TREE" ~ "GERMINANT",
      vegGroup == "CONIFER GERMINANT" ~ "GERMINANT",
      .default = vegGroup),
  ) %>%
  
  filter(
    # Remove dropped treatments
    !grepl("dropped", treatment),
    
    # Remove all year-1 controls because it's only 3 sites.
    !(meas_seq == 1 & treatment == "control"),
    
    # Remove RF replicate 4 (done by NFI_id because replicate values aren't 
    # added until later.)
    !(NFI_id == (2505016 | 2505017 | 2505018 | 2505019 | 2505020)),
    
    location == "AF") %>%
  
  mutate(location = as.factor(location),
         treatment = as.factor(str_to_lower(treatment)),
         plotType = as.factor(plotType),
         meas_seq = as.factor(meas_seq),
         EC_id = as.factor(EC_id),
         spp = as.factor(spp),
         vegGroup = as.factor(vegGroup)
  ) %>%
  
  left_join(burnClimate,
            by = c("NFI_id")) %>%
  select(-c('treatment.x')) %>%
  rename(treatment = treatment.y) %>%
  mutate(forest_type = gsub("[0-9]", "", `FIELD PLOT NO.`)) %>%
  select(forest_type, treatment, NFI_id, AHM, meas_seq, EC_id, vegGroup, spp, ec_spp_pct)

burn_canopy <- burnAF %>%
  filter(EC_id == "A" | EC_id == "B1") %>%
  reframe(spp_pct = sum(ec_spp_pct),
          .by = c(forest_type, treatment, NFI_id, AHM, meas_seq, vegGroup, spp))

burn_canopy_shannon <- burn_canopy %>%
  mutate(pi = spp_pct/sum(spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(richness = n_distinct(spp),
          total_pct = sum(spp_pct),
          shannon = sum(shannon)
          ,.by = c(forest_type, treatment, NFI_id, AHM, meas_seq)
          )
  
burn_all <- burnAF %>%
  reframe(spp_pct = sum(ec_spp_pct),
          .by = c(forest_type, treatment, NFI_id, AHM, meas_seq, vegGroup, spp))%>%
  arrange(forest_type, meas_seq)

burn_all_shannon <- burn_all %>%
  mutate(pi = spp_pct/sum(spp_pct),
         shannon = - pi * log(pi)) %>%
  reframe(richness = n_distinct(spp),
          total_pct = sum(spp_pct),
          shannon = sum(shannon)
          ,.by = c(forest_type, treatment, NFI_id, AHM, meas_seq)
          )
#write_csv(burn_canopy, "./info_for_boss/AF_data.csv")

# Subset the burn data to disregard treatment information.
burn_noTreatment <- burn_canopy %>%
  reframe(spp_pct = sum(spp_pct),
          .by = c(forest_type, AHM, meas_seq, vegGroup, spp))%>%
  arrange(forest_type, spp, meas_seq)

## 1c. Set a custom ggplot theme.
theme_custom <- theme(
  text = element_text(size = 12),
  panel.grid = element_blank(),
  panel.grid.major.y = element_line(colour = "#e3e1e1",
                                    linetype = 1),
  plot.title.position = 'plot',
  legend.position = 'top'
)

# 2. Make Figures --------------------------------------------------------------

## 2a. Radial SPP figure.----
burnSPP <- 
  ggplot(burn_noTreatment,
                       aes(x = spp)) +
  geom_col(aes(
    # x = reorder(spp, sqrt(spp_pct)), 
    y = sqrt(spp_pct),
    fill = factor(meas_seq, level = c("0","1","2"))
    ),
    position = "dodge"
  ) +
  coord_radial(start = 20,
               clip = "off",
               rotate.angle = FALSE) +
  geom_text(aes(y = case_when(
    spp_pct <= 200 ~ sqrt(spp_pct)*1.06 + 1,
    spp_pct > 200 ~ sqrt(spp_pct)*0.95
    ),
                label = spp_pct),
            position = position_dodge2(width = 1,
                                      preserve = "total"),
           # vjust = -0.5, # Can't use vjust on polar coordinates.
            size = 3.5) +
  labs(x = "",
       y = "Percent Cover") + 
  scale_fill_manual(
    values = c("1" = "grey60", "2" = "lightblue", "0" = "#70C247"),
    labels = c("0" = "pre-logging","1" = "1 yr post log","2" = "3yr post log")) +
  scale_x_discrete(labels = function(x) str_wrap(x, width = 7))+
  # geom_text(aes(y = 15, label = spp)) +
  theme_set(theme_bw() + theme_custom)+
  theme(legend.title=element_blank(),
        axis.text.y=element_blank(),
        axis.ticks = element_blank(),
        ,axis.text.x = element_text(size = 11,
                                    margin = margin(0)),
        axis.title.y = element_text(size = 14, margin = margin(r = 15)),
        #strip.background = element_blank(),
        panel.border = element_blank(),
        panel.spacing = unit(20, "pt")
  )+
  facet_wrap(~forest_type)

burnSPP

ggsave("AF veg overview.png",
       plot = burnSPP,
       path = "./info_for_boss/",
       device = "png",
       scale = 1.1)

## 2b. Richness figure----
burnRichness <-
ggplot() +
  geom_bar(data = burn_canopy %>%
                 reframe(spp = n(),
                         .by = c(forest_type, treatment, meas_seq, vegGroup)),
           aes(x = meas_seq,
               fill = vegGroup))+
  scale_fill_manual(
    values = c("SHRUB" = "#70C247", "TREE" ="#115D33" )) +
  scale_x_discrete(labels = c('pre-logging','1yr post log','3yr post log'))+
  ylab("Species Richness (A & B1 layers)") +
  theme_set(theme_bw() + theme_custom)+
  theme(legend.title=element_blank(),
        ,axis.text.x = element_text(size = 11,
                                    margin = margin(0)),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14, margin = margin(r = 15)),
        #strip.background = element_blank(),
        panel.border = element_blank(),
        panel.spacing = unit(20, "pt"),
        legend.position = 'bottom'
  )+
  facet_wrap(~forest_type)

burnRichness

## 2c. Percent cover figure----
burnCover <-
  ggplot() +
  geom_col(data = burn_canopy %>%
             reframe(tot_pct = sum(spp_pct),
                     .by = c(forest_type, treatment, meas_seq)),
           aes(x = meas_seq,
               y = tot_pct,
               fill = factor(treatment, level = c("control",
                                                  "60% retention",
                                                  "30% retention",
                                                  "seed tree",
                                                  "clearcut",
                                                  "control (burn)",
                                                  "60% retention (burn)",
                                                  "30% retention (burn)",
                                                  "seed tree (burn)",
                                                  "clearcut (burn)"))),
           position = "dodge")+
  scale_fill_manual(
    values = c("control" = "#115D33",
               "60% retention" = "#737B4C",
               "30% retention" = "#A2A569",
               "seed tree" = "#C49E78",
               "clearcut" = "#DaBC94",
               "control (burn)" = "#115D33",
               "60% retention (burn)" = "#737B4C",
               "30% retention (burn)" = "#A2A569",
               "seed tree (burn)"     = "#C49E78",
               "clearcut (burn)" = "#DaBC94"),
    breaks = c("control",
               "60% retention",
               "30% retention",
               "seed tree",
               "clearcut",
               NA, NA, NA, NA, NA)) +
  scale_x_discrete(labels = c('pre-logging','1yr post log','3yr post log'))+
  ylab("Canopy (A & B1 layer) % cov") +
  theme_set(theme_bw() + theme_custom)+
  theme(legend.title=element_blank(),
        ,axis.text.x = element_text(size = 11,
                                    margin = margin(0)),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14, margin = margin(r = 15)),
        strip.background = element_blank(),
        strip.text = element_blank(),
        panel.border = element_blank(),
        panel.spacing = unit(20, "pt"),
        legend.position = 'bottom'
  )+
  facet_wrap(~forest_type)

burnCover

# Test the patchwork layout.
burnRichness + burnCover + plot_layout(ncol = 1)

# Save the compound richness/cover figure.
ggsave("AF cover and richness.png",
       plot = burnRichness + burnCover + plot_layout(ncol = 1),
       path = "./info_for_boss/",
       device = "png",
       scale = 1.1)


## 2d. Understory cover --------------
# !!destructive step that overwrites the veg_burn dataframe above. Also requires
# loading in `veg` from `vegData.R`.
# November 2025 addition to confirm we're dropping burned sites.

veg_burn <- burnAF %>%
  filter(EC_id != "A")%>%
  filter(vegGroup != "GERMINANT")

# calculate total understory pct cover for each plot
burn_pct_cov <- veg_burn %>%
  summarise(plot_pct_cov = sum(ec_spp_pct),
            .by = c("forest_type", "meas_seq"))

veg_burn <- veg_burn %>%
  mutate(treatment = gsub(" \\(burn\\)", "", treatment, perl = TRUE)) %>%
  filter(treatment == "control") %>%
  summarise(spp_pct = sum(ec_spp_pct),
            .by = c("forest_type", "meas_seq", "vegGroup", "spp")) %>%
  left_join(burn_pct_cov,
            by = c("forest_type", "meas_seq")) %>%
  mutate(meas_seq = as.factor(meas_seq),
         
         # Create harvest column
         harvest = case_when(
           # Give the meas_seq more descriptive names, and set a coresponding index.
           meas_seq == 0 ~ "pre-logging",
           meas_seq == 1 ~ "1yr post",
           meas_seq == 2 ~ "3yr post")) %>%
  mutate(harvest = fct_reorder(harvest, as.numeric(meas_seq)))

ggplot(veg_burn,
       aes(x = 1, 
           y = spp_pct, 
           fill = vegGroup)) +
  
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y") +
  facet_grid(forest_type ~ harvest) +
  scale_fill_manual(values = c("#2E7D32", "#A3C373", "#A5D6A7", "#7A6F55")) +
  scale_y_continuous(expand = c(0, 0)) +
  
  # stripping the radial plot of requisite / messy elements
  theme_bw() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "right",
    strip.background = element_rect(fill="white")
  )

## 2e. Overall cover cover --------------
# !!destructive step that overwrites the veg_burn dataframe above. Also requires
# loading in `veg` from `vegData.R`.
# November 2025 addition to confirm we're dropping burned sites.

veg_burn <- burnAF %>%
 # filter(EC_id != "A")%>%
  filter(vegGroup != "GERMINANT")

# calculate total understory pct cover for each plot
burn_pct_cov <- veg_burn %>%
  summarise(plot_pct_cov = sum(ec_spp_pct),
            .by = c("forest_type", "meas_seq"))

veg_burn <- veg_burn %>%
  mutate(treatment = gsub(" \\(burn\\)", "", treatment, perl = TRUE)) %>%
  filter(treatment == "control") %>%
  summarise(spp_pct = sum(ec_spp_pct),
            .by = c("forest_type", "meas_seq", "vegGroup", "spp")) %>%
  left_join(burn_pct_cov,
            by = c("forest_type", "meas_seq")) %>%
  mutate(spp_pct_frac = spp_pct / plot_pct_cov,
         #prop = spp_pct_frac / sum(spp_pct_frac),
         meas_seq = as.factor(meas_seq),
         
         # Create harvest column
         harvest = case_when(
           # Give the meas_seq more descriptive names, and set a corresponding index.
           meas_seq == 0 ~ "pre-logging",
           meas_seq == 1 ~ "1yr post",
           meas_seq == 2 ~ "3yr post")) %>%
  mutate(harvest = fct_reorder(harvest, as.numeric(meas_seq)))

ggplot(veg_burn,
       aes(x = 1, 
           y = spp_pct, 
           fill = vegGroup)) +
  
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y") +
  facet_grid(forest_type ~ harvest) +
  scale_fill_manual(values = c("#2E7D32", "#A3C373", "#A5D6A7", "#7A6F55")) +
  scale_y_continuous(expand = c(0, 0)) +
  
  # stripping the radial plot of requisite / messy elements
  theme_bw() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "right",
    strip.background = element_rect(fill="white")
  )


## 2f. Compute burn numbers  ----
#' (1), veg composition of big species at SBS and ICH
#' (2), the change in large / small tree carbon pools, mineral soil and FF ammounts.

### 2e.1 veg composition -----
View(
veg_burn %>%
  #filter(EC_id != "A")%>% # STOP AND ASK WHETHER THIS IS NEEDED!
  arrange(vegGroup, meas_seq, spp_pct, .desc = FALSE))

View(
  burnC %>%
    filter(treatment == "control (burn)" | treatment == "control") %>%
    select(-c("treatment")) %>%
    arrange(c_pool, meas_seq, carbon, .desc = FALSE))
  

### 2e.2 AF Control Data for Jean ----
write_csv(
burnC %>%
  filter(treatment == "control (burn)" | treatment == "control") %>%
  # Add a total carbon pool measurement
  left_join(burnC %>% 
              filter(treatment == "control (burn)" | treatment == "control") %>%
              summarise(totalC = sum(carbon),
                                .by = c(forest_type, year))) %>%
  select(forest_type, AHM, treatment, year, c_pool, carbon, totalC) %>%
  arrange(forest_type, year, c_pool, carbon, totalC, .desc = FALSE),
file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/AF_controls.csv")

write_csv(
  filter(carbon, location == "AF", (treatment == "control (burn)" | treatment == "control")),
  file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/AF_controls_original.csv"
)

# 3. Carbon burn figures -------------------------------------------------------

#' Requires figC from `carbonExplore.R`, but ensure the parent data is dropping 
#' burnt treatments!

burnC <- carbon %>%
  
  filter(location == "AF") %>%
  
  # Add a relevel for the treatments and the locations
  # mutate(treatment = fct_relevel(treatment,
  #                               "clearcut", "seed tree", "30% retention", 
  #                               "60% retention", "control")) %>%
  # Add AHM
  left_join(climateNFI %>%
              select(c("NFI_id", "replicate", "AHM")),
            by = "NFI_id") %>%
  
  # For sums to not destroy NAs, NAs must be 0 (mathamatically sound since 2+3+NA = NA, 2+3+0 = 5).
  mutate(replace(., is.na(.), 0)) %>%
  
  # Sum the reservoirs
  summarise(AHM = mean(AHM),
            roots = mean(liveRoot_lrg + liveRoot_sm + stumpRoot),
            soil_min = mean(soil_min_15 + soil_min_35 + soil_min_55),
            ff = mean(ff),
            debris = mean(cwd + swd + fwd),
            liveTree_lrg = mean(liveTree_lrg),
            liveTree_sm = mean(liveTree_sm),
            understory = mean(bryoid + herb + shrub_lrg + shrub_sm),
            dead_trees = mean(stump + deadTree_sm + deadTree_lrg),
            .by = c("location", "replicate", "treatment", "harvest", "meas_seq")) %>%
  pivot_longer(cols = roots:dead_trees,   # all your carbon columns
               names_to = "c_pool",
               values_to = "carbon") %>%
  
  # Assign indices to the carbon pools
  mutate(pool_pos = c("soil_min" = 1,
                      "ff" = 2,
                      "roots" = 3,
                      "debris" = 4,
                      "understory" = 5,
                      "liveTree_lrg" = 7,
                      "liveTree_sm" = 6,
                      "dead_trees" = 8)[c_pool],
         forest_type = case_when(
           replicate == 1 ~ "ICH",
           replicate == 2 ~ "IDF",
           replicate == 3 ~ "SBS (burnt)"),
         
  # Reorder the locations by aridity.
         location = fct_reorder(location, AHM, .desc = TRUE),
          year = fct_reorder(harvest, as.numeric(meas_seq))
  )

ggplot(burnC %>%
         mutate(treatment = gsub(" \\(burn\\)", "", treatment, perl = TRUE)) %>%
         mutate(treatment = fct_relevel(treatment, 
                                 "clearcut", "seed tree", 
                                 "30% retention", "60% retention", "control"),
                c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE)) %>%
                  filter(treatment == "control"), 
       aes(x = 1, 
           y = carbon, 
           fill = c_pool)) +
  
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y") +
  facet_grid(forest_type ~ harvest) +
  scale_fill_viridis_d(option = "cividis") +
  scale_y_continuous(expand = c(0, 0)) +
  
  # stripping the radial plot of requisite / messy elements
  theme_bw() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    axis.title = element_blank(),
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "right",
    strip.background = element_rect(fill="white")
  )



# 4. Burn Statistics -----------------------------------------------------------

## 4a. canopy ANOVA ----

canopy <- aov(shannon ~ forest_type, data = burn_canopy_shannon)
summary(canopy)
shapiro.test(resid(canopy)) # nope

kruskal.test(shannon ~ forest_type, data = burn_canopy_shannon)
FSA::dunnTest(shannon ~ forest_type, data = burn_canopy_shannon)
TukeyHSD(canopy)

## 4b. total ANOVA ----
SBS <- aov(shannon ~ forest_type, data = burn_all_shannon)
summary(SBS)
shapiro.test(resid(SBS)) # p = 0.217
TukeyHSD(SBS)

TukeyHSD(aov(carbon ~ forest_type, data = burnC))

# Remove all burn objects from the environment.
rm(list = ls(pattern = "burn"))
rm(SBS)
