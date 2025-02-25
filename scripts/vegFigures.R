library(viridis)

#####Overview & Exploratory Figures------
treatment_order <- c('clearcut', 'seed tree', '30% retention', '60% retention', 'control') 

veg_all <- left_join(veg,
                     climateNFI,
                     by = c("NFI_id", "treatment"))

# CLIMATE FIGURES----
## rainfall and temp 1----
ggplot(climateNFI) +
  geom_col(aes(x = AHM,
               y = MAP/400),
           fill = "#8dcfec",
           alpha = 0.1,
           position = "jitter")+
  geom_point(aes(x = AHM,
                 y = MAT,
                 colour = LOCATION,
                 fill = LOCATION,
                 size = `Mean warmest month temp` - `Mean coldest month temp`),
                 alpha = 0.1)+
    scale_size(range = c(3, 25)) +
  geom_point(aes(x = AHM,
                 y = MAT,
                 colour = LOCATION),
             size = 2) +
  scale_y_continuous(sec.axis = sec_axis(~ . * (max(climateNFI$MAP)/max(climateNFI$MAT)), 
                                         name = "Rainfall(mm)"))+
  guides(size = "none") +
  labs(fill = "Site",
       colour = "Site",
       linetype = NULL,
       x = "Aridity (AHM)",
       y = "Temperature (ºC)") +
  theme_bw()+
  # Remove gridlines
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
  
# SHANNON FIGURES ----  
## 1. Points and trendlines----
  ggplot(totalShannon,
         (aes(x = as.numeric(AHM),
              y = shannon))) +
    geom_point(aes(colour = treatment)) + 
    geom_smooth(aes(colour = treatment),
                method = lm,
                se = FALSE) +
    guides(size = "none") +
    labs(#fill = "Site",
         #colour = "Site",
         linetype = NULL,
         x = "Aridity (AHM)",
         y = "Shannon Index") +
    theme_bw()+
    # Remove gridlines
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) + 
    facet_wrap(~meas_seq)

# RICHNESS FIGURES ----   
## 1a. Stacked bars over time----
# Split out the function groups - Suzanne doesn't like them split out.
ggplot() +
  geom_bar(data = veg_all %>%
             reframe(spp = n(),
                     .by = c(location, treatment, meas_seq, vegGroup)),
           aes(x = meas_seq,
               fill = vegGroup))+
  scale_fill_viridis(discrete=TRUE) +
  #scale_x_discrete(#name = NULL,
  #                 breaks = c('pre-logging','1yr post log','3yr post log'),
  #                 labels = c('pre-logging','1yr post log','3yr post log'))+
  ylab("Species Richness") +
  theme_bw()+
  theme(legend.title=element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14, margin = margin(r = 15)),
        #strip.background = element_blank(),
        panel.border = element_blank(),
        panel.spacing = unit(20, "pt"),
        legend.position = 'bottom',
        axis.ticks.x = element_line(), 
        axis.text.x = element_text(size = 14)
  )+
  facet_wrap(~factor(treatment, levels=c('clearcut',
                                         'seed tree',
                                         '30% retention',
                                         '60% retention', 
                                         'control')),
             nrow = 1)

  
## 1b. Stacked bars by treatment----
ggplot() +
  geom_bar(data = veg_all %>%
             reframe(spp = n(),
                     .by = c(location, treatment, meas_seq, vegGroup)),
           aes(x = factor(treatment, 
                          levels = c('clearcut',
                                              'seed tree',
                                              '30% retention',
                                              '60% retention', 
                                              'control')),
               fill = vegGroup))+
  scale_fill_viridis(discrete=TRUE) +
  scale_x_discrete(labels = c('clearcut',
                                       'seed',
                                       '30%',
                                       '60%', 
                                       'control'))+
  ylab("Species Richness") +
  theme_bw()+
  theme(legend.title=element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14, margin = margin(r = 15)),
        #strip.background = element_blank(),
        panel.border = element_blank(),
        panel.spacing = unit(20, "pt"),
        legend.position = 'bottom',
        axis.ticks.x = element_line(), 
        axis.text.x = element_text(size = 14)
  )+
  facet_wrap(~factor(meas_seq),
             nrow = 1)

#Build a basic bryoid figure. And basic veg figure. Stacked bars faceted by treatment.
# SHANNON FIGURES ----   
## 1a. Split bars over time ----
## Split by treatment.
ggplot() +
  geom_col(data = groupShannon,
           aes(x = meas_seq,
               y = shannon,
               fill = vegGroup),
           position = "dodge")+
  scale_fill_viridis(discrete=TRUE) +
  #scale_x_discrete(#name = NULL,
  #                 breaks = c('pre-logging','1yr post log','3yr post log'),
  #                 labels = c('pre-logging','1yr post log','3yr post log')) +
  theme_bw()+
  theme(legend.title=element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14, margin = margin(r = 15)),
        #strip.background = element_blank(),
        panel.border = element_blank(),
        panel.spacing = unit(20, "pt"),
        legend.position = 'bottom',
        axis.ticks.x = element_line(), 
        axis.text.x = element_text(size = 14)
  )+
  facet_wrap(~factor(treatment, levels=c('clearcut',
                                         'seed tree',
                                         '30% retention',
                                         '60% retention', 
                                         'control')),
             nrow = 1)
