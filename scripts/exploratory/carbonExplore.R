# source("./scripts/carbonData.R")

# Irregularities  --------------------------------------------------------------

str(carbon)

unique(carbon$location) #good
unique(carbon$treatment)
unique(carbon$replicate)
unique(carbon$meas_seq)

## 1.1 Investigate AF replicate 3 ----------------------------------------------

View(filter(carbon,
       location == "AF", rep == 3, meas_seq == 2))

### Confirming that 'pre' was called 3-yr post accidentaly and is distinct from the real 3-yr post data.

## 1.2 Look at which plots have how much data ----------------------------------

View(carbon %>%
       select(-c("soil_min_15", "soil_min_35", "soil_min_55", "soil_min_75", "soil_min_100")) %>%
       filter(if_any(everything(), ~ is.na(.)),
              location != "AF")
     )

write_csv(
  carbon %>%
    select(-c("soil_min_15", "soil_min_35", "soil_min_55", "soil_min_75", "soil_min_100")) %>%
    filter(if_any(everything(), ~ is.na(.))),
  "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/carbon/missing_C_data.csv"
  )


##### SOOME OF PETER HOPE IS MISSING 3 YEAR DATA

unique(filter(carbon, location == "PH")$meas_seq) # not all

### 1.2.1 Missing data overview ----

ggplot(carbon %>%
         mutate(treatment = fct_relevel(treatment, 
                                        "clearcut", "seed tree", "30% retention", "60% retention", "control")) %>%
         summarise(.by = c(location, treatment, NFI_id, meas_seq)), # Redundant step bc only 1 line of data per NFI_id/meas_seq instance here.
       aes(treatment, NFI_id))+
  geom_col(colour = "black",
           fill = "lightgrey") +
  facet_grid(meas_seq ~ location,
             #labeller doesnt work.
             labeller = labeller(c('1'='1yr post', '2'='3yr post'))) + 
  labs(y = "No. NFI plots",
       x = "Treatment")+
  theme(
    axis.text.x = element_text(angle = 75,
                               hjust = 1),
    axis.text.y = element_blank(),
    panel.grid = element_blank()
  )



## 1.3 NFI 2508005, 2507004, 2507005 site discrepancies ------------------------

carbon %>%
  filter(NFI_id == 2508005) # All are called as they should be.

## 1.4 Burn --------------------------------------------------------------------

unq_plts <- veg %>%
  summarise(NFI = n_distinct(NFI_id),
            .by = c("location", "meas_seq", "treatment")) 
#
#  left_join(select(carbon, c("location", "meas_seq", "treatment", "NFI_id")), 
#                   by = c("location", "meas_seq", "treatment"))

# 2. Exploratory figures -------------------------------------------------------

#' These figures require the groupedC dataframe from `carbonData.R`.

## 2.1 Carbon against location ----

c_v_loc <- 
    ggplot(groupedC %>%
             # Order sites by AHM
             mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                    harvest = fct_reorder(harvest, meas_seq)) %>%
           summarise(carbon = mean(carbon),
                     AHM = mean(AHM),
                     .by = c(location, harvest, meas_seq, c_pool, pool_pos)),
           aes(location,carbon,
               fill = c_pool)) +
      geom_col() +
      scale_fill_viridis_d(option = "cividis") +
      labs(#x = "Location\n\u2192 Increasing site-averaged annual heat-moisture index (AHM) \u2192",
           x = "Location<br><span style='font-size:9pt;'>Increasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
           y = "Carbon (Mg/ha)",
           fill = "Carbon Pool") +
      theme_classic(base_size = 12) +
      theme(
        legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = ggtext::element_markdown()
      ) + 
      facet_grid(~ harvest)

## 2.2 Carbon against treatment by location ----
    
    ggplot(groupedC %>%
             # Order sites by AHM
             mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                    harvest = fct_reorder(harvest, meas_seq)),
           aes(treatment,carbon,
               fill = c_pool)) +
      geom_col() +
      scale_fill_viridis_d(option = "cividis") +
      labs(x = "Harvest retention",
           y = "Carbon (Mg/ha)",
           fill = "Carbon Pool") +
      theme_classic(base_size = 12) +
      theme(
        legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = ggtext::element_markdown()
      ) + 
      facet_grid(location ~ harvest)

## 2.2 Carbon against treatment ----

c_v_treat <- 
    ggplot(groupedC %>%
             # Order sites by AHM
             mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                    harvest = fct_reorder(harvest, meas_seq)) %>%
             summarise(carbon = mean(carbon),
                       AHM = mean(AHM),
                       .by = c(treatment, harvest, meas_seq, c_pool, pool_pos)),
           aes(treatment,carbon,
               fill = c_pool)) +
      geom_col() +
      scale_fill_viridis_d(option = "cividis") +
      labs(x = "Harvest retention",
           y = "Carbon (Mg/ha)",
           fill = "Carbon Pool") +
      theme_classic(base_size = 12) +
      theme(
        legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = ggtext::element_markdown()
      ) + 
      facet_grid( ~ harvest)

# 3. Master overview figures ---------------------------------------------------

rm_x_text = theme(axis.title.x=element_blank(),
                      axis.text.x=element_blank(),
                      axis.ticks.x=element_blank())
rm_fct_labs = theme(strip.text = element_blank())

## 3.1 Retention ----

(pct_v_loc + guides(fill="none") + rm_x_text) + 
  (rich_v_loc + rm_x_text + rm_fct_labs) + 
  (shan_v_loc + guides(fill="none") + rm_x_text + rm_fct_labs) + 
  (c_v_treat + rm_fct_labs) + 
  plot_layout(ncol = 1)

## 3.2 Location ----

(pct_v_loc + guides(fill="none") + rm_x_text) + 
  (rich_v_loc + rm_x_text + rm_fct_labs) + 
  (shan_v_loc + guides(fill="none") + rm_x_text + rm_fct_labs) + 
  (c_v_loc + rm_fct_labs) + 
  plot_layout(ncol = 1)


# 4. Pie graphs ---------------------------------------------------------------

## 4.1 treatment pie ----

treatment_pie <- 
    ggplot(groupedC %>%
             # Order sites by AHM
             mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                    harvest = fct_reorder(harvest, meas_seq)) %>%
             summarise(carbon = mean(carbon),
                       AHM = mean(AHM),
                       .by = c(treatment, harvest, meas_seq, c_pool, pool_pos)),
           aes(x = 1, y = carbon, fill = c_pool)) +
      geom_bar(stat = "identity", width = 1, color = "white") +
      coord_polar(theta = "y") +
      facet_grid(treatment ~ harvest) +
      scale_fill_viridis_d(option = "cividis") +
      labs(fill = "Carbon Pool") +
      theme_classic()+
      theme(
        strip.text = element_text(face = "bold", size = 10),
        axis.title=element_blank(),
        axis.text=element_blank(),
        axis.ticks=element_blank(),
        legend.position = "right"
      ) +
      scale_y_continuous(expand = c(0, 0))

## 4.1 location by treatment pie ----

  ggplot(groupedC %>%
           # Order sites by AHM
           mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                  harvest = fct_reorder(harvest, meas_seq)) %>%
           summarise(carbon = mean(carbon),
                     AHM = mean(AHM),
                     .by = c(location, treatment, harvest, meas_seq, c_pool, pool_pos)) %>%
           filter(meas_seq == 0),
         aes(x = 1, y = carbon, fill = c_pool)) +
  geom_bar(stat = "identity", width = 1, color = "white") +
  coord_polar(theta = "y") +
  facet_grid(location ~ treatment) +
  scale_fill_viridis_d(option = "cividis") +
  labs(fill = "Pre-harvest<br>carbon pool<br><span style='font-size:9pt;'>100% is the maximum<br>mean-aggregate carbon<br>recorded in a plot<br>at Malcom Knapp</span>") +
  theme_classic()+
  theme(
    strip.text = element_text(face = "bold", size = 10),
    axis.title=element_blank(),
    axis.text=element_blank(),
    axis.ticks=element_blank(),
    legend.title = ggtext::element_markdown(),
    legend.position = "right"
  ) +
  scale_y_continuous(expand = c(0, 0))

