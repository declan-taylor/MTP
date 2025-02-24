# Visualization of percent cover by plot number, site, and year, to determine 
# missing data.

veg_plot <- left_join(veg,
          climateNFI,
          by = c("NFI_id", "treatment"))

#masterPlot <-
  ggplot() +
  geom_col(data = veg_plot %>%
             reframe(tot_pct = sum(ec_spp_pct),
                     .by = c(location, treatment, meas_seq, `FIELD PLOT NO.`)),
           aes(x = meas_seq,
               y = abs(log(tot_pct)),
               fill = factor(treatment, level = c("control",
                                                  "60% retention",
                                                  "30% retention",
                                                  "seed tree",
                                                  "clearcut"))),
           position = "dodge")+
  scale_x_discrete(labels = c('pre-logging','1yr post log','3yr post log'))+
    viridis::scale_fill_viridis(discrete = TRUE)+
  ylab("Canopy (A & B1 layer) % cov") +
  theme_set(theme_bw() + theme_custom)+
  theme(legend.title=element_blank(),
        ,axis.text.x = element_text(size = 11,
                                    margin = margin(0)),
        axis.title.x = element_blank(),
        axis.title.y = element_text(size = 14, margin = margin(r = 15)),
        panel.border = element_blank(),
        strip.text = element_text(size = 10),
        legend.position = 'bottom'
  )+
  facet_grid(location~`FIELD PLOT NO.`)
