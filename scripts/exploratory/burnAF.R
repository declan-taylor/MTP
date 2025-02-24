# Investigate the burned SBS site, through comparison with the other two sites 
# at Alex Fraser. Focus on crown cover.
library(tidyverse)
library(ggplot2)
library(patchwork)

# 1. Import Data----
burn <- read_csv("./data/vegetation/veg_ptCov_2017-2021.csv")
colnames(burn) <- c("location", "treatment", "NFI_id", "date", "meas_seq", "plotType", "EC_id", "sppIndex", "spp", "ec_spp_pct", "vegGroup")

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

rm(plot_IDs)

## 1b. Clean up burn data as we do in the vegData.R workflow.----
burnAF <- burn %>%
  ungroup() %>%
  mutate(spp = gsub(" {2,}", " ", spp),
         spp = gsub("0", "O", spp),
         spp = gsub("^SMI\\sRAC", "^SMIL\\sRAC", spp),
         spp = gsub("PICE GLA ENG", "PICE ENG GLA", spp),
  ) %>%
  mutate(treatment = case_when(
    NFI_id == 2508005 ~ "60% retention",
    .default = treatment)) %>%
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
  select(forest_type, treatment, NFI_id, AHM, meas_seq, EC_id, vegGroup, spp, ec_spp_pct) %>%
  filter(EC_id == "A" | EC_id == "B1") %>%
  reframe(spp_pct = sum(ec_spp_pct),
          .by = c(forest_type, treatment, NFI_id, AHM, meas_seq, vegGroup, spp))%>%
  arrange(forest_type, meas_seq)

#write_csv(burnAF, "./info_for_boss/AF_data.csv")

# Subset the burn data to disregard treatment information.
burn_noTreatment <- burnAF %>%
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

# 2. Make Figures----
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

ggsave("AF veg overview.png",
       plot = burnSPP,
       path = "./info_for_boss/",
       device = "png",
       scale = 1.1)

## 2b. Richness figure----
burnRichness <-
ggplot() +
  geom_bar(data = burnAF %>%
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

## 2c. Percent cover figure----
burnCover <-
  ggplot() +
  geom_col(data = burnAF %>%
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

# Test the patchwork layout.
burnRichness + burnCover + plot_layout(ncol = 1)

# Save the compound richness/cover figure.
ggsave("AF cover and richness.png",
       plot = burnRichness + burnCover + plot_layout(ncol = 1),
       path = "./info_for_boss/",
       device = "png",
       scale = 1.1)

# Remove all burn objects from the environment.
rm(list = ls(pattern = "burn"))
