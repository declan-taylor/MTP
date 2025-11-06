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
  filter( location == "AF"
    #grepl("burn", treatment)
    ) %>%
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

veg_burn <- veg %>%
  filter(location == "AF", EC_id != "A") %>%
  left_join(burnClimate,
            by = c("NFI_id")) %>%
  select(-c('treatment.x')) %>%
  rename(treatment = treatment.y) %>%
  mutate(forest_type = gsub("[0-9]", "", `FIELD PLOT NO.`)) %>%
  filter(vegGroup != "GERMINANT")

# calculate total understory pct cover for each plot
burn_pct_cov <- veg_burn %>%
  summarise(plot_pct_cov = sum(ec_spp_pct),
            .by = c("forest_type", "meas_seq"))

veg_burn <- veg_burn %>%
  summarise(spp_pct = sum(ec_spp_pct),
            .by = c("forest_type", "meas_seq", "vegGroup", "spp")) %>%
  left_join(burn_pct_cov,
            by = c("forest_type", "meas_seq")) %>%
  mutate(spp_pct_frac = spp_pct / plot_pct_cov,
         prop = spp_pct_frac / sum(spp_pct_frac),
         meas_seq = as.factor(meas_seq))

ggsave("burn_veg_composition.jpeg", 
       plot = last_plot(), device = "jpeg",
       path = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/burn")

ggplot(veg_burn, aes(x = 1, y = prop, fill = vegGroup)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y") +
  facet_grid(forest_type ~ meas_seq) +
  # only label slices >= 10%
  geom_text(
    data = subset(veg_burn, spp_pct_frac >= 0.09),
    aes(label = spp),
    #position = position_stack(vjust = 0.5),
    size = 3,
    color = "black"
  ) +
  scale_fill_manual(values = c("#2E7D32", "#A3C373", "#A5D6A7", "#7A6F55")) +
  theme_void() +
  theme(
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "right"
  ) +
  scale_y_continuous(expand = c(0, 0))


# 3. Burn Statistics----
## 3a. canopy ANOVA
canopy <- aov(shannon ~ forest_type, data = burn_canopy_shannon)
summary(canopy)
shapiro.test(resid(canopy)) # nope

kruskal.test(shannon ~ forest_type, data = burn_canopy_shannon)
FSA::dunnTest(shannon ~ forest_type, data = burn_canopy_shannon)
TukeyHSD(canopy)

## 3b. total ANOVA
SBS <- aov(shannon ~ forest_type, data = burn_all_shannon)
summary(SBS)
shapiro.test(resid(SBS)) # p = 0.217
TukeyHSD(SBS)

# Remove all burn objects from the environment.
rm(list = ls(pattern = "burn"))
rm(SBS)
