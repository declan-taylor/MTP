# VEGETATION FIGURES -----------------------------------------------------------
#' @Description: A variety of figures for use in understanding of vegetation 
#' responses to logging.

#' @Author Declan Taylor
#' @Date 02 April 2024


# 1. Load packages -------------------------------------------------------------
library(tidyverse)

## 1.1 Load data
# we would want to run at least vegData and vegAnalysis

# 2. Data figures --------------------------------------------------------------

## 2.1 Richness bar graph ----

richness_time_plot <- 
  ggplot(data = veg %>%
           mutate(vegGroup = sub("GERMINANT", "TREE", vegGroup)) %>%
           dplyr::reframe(richness = n_distinct(spp),
                          .by = c(treatment, vegGroup, meas_seq))) +
  geom_col(aes(x = meas_seq,
               y = richness,
               fill = vegGroup),
           position = "stack")+
  #width = 0.7) + 
  scale_fill_manual(values = c("#7A6F55", "#2E7D32", "#A5D6A7", "#D4A373")) +
  scale_x_discrete(labels = c('pre-harvest','1 yr post','3 yr post'),
                   guide = guide_axis(angle = 30)) +
  labs(x = "Retention treatment",
       y = "Species richness",
       fill = "Vegetation group") +
  theme_bw() +
  facet_grid(~ treatment, switch = "x") +
  theme(strip.placement = "outside",
        strip.background = element_blank(),
        strip.text = element_text(size = 11))


percent_cover_time <- 
  ggplot(data = veg %>%
           reframe(ec_spp_pct = sum(ec_spp_pct),
                   .by = c(location, retention, treatment, NFI_id, meas_seq, vegGroup, spp)) %>%
           mutate(vegGroup = sub("GERMINANT", "TREE", vegGroup))) +
  geom_col(aes(x = meas_seq,
               y = ec_spp_pct,
               fill = vegGroup),
           position = "stack")+
  #width = 0.7) + 
  scale_fill_manual(values = c("#7A6F55", "#2E7D32", "#A5D6A7", "#D4A373")) +
  scale_x_discrete(labels = c('pre-harvest','1 yr post','3 yr post'),
                   guide = guide_axis(angle = 30)) +
  labs(x = "Retention treatment",
       y = "Percent cover",
       fill = "Vegetation group") +
  theme_bw() +
  facet_grid(~ treatment, switch = "x") +
  theme(strip.placement = "outside",
        strip.background = element_blank(),
        strip.text = element_text(size = 11))
  

## 2.1 Percent cover bar graph ----

pct_cov_bar <- ggplot(data = veg_long)+
  geom_col(aes(treatment, total_pct,
               fill = vegGroup),
           width = 0.7)+
  scale_fill_manual(values = c("#2E7D32", "#8D6E63", "#A5D6A7", "#D4A373")) +
  labs(x = "Retention Treatment",
       y = "Percent cover by vegetation group") +
  theme_bw()


# 3. Model figures -------------------------------------------------------------

