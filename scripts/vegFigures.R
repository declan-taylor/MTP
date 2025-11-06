# VEGETATION FIGURES -----------------------------------------------------------
#' @Description: A variety of figures for use in understanding of vegetation 
#' responses to logging.

#' @Author Declan Taylor
#' @Date 02 April 2024


# 1. Load packages -------------------------------------------------------------
library(tidyverse)
library(patchwork)

## 1.1 Load data ---------------------------------------------------------------
# we would want to run at least vegData and vegAnalysis

# 2. Data figures --------------------------------------------------------------
#' We need to modify the veg_fig dataframe a lilttle bit to add in some indicies 
#' that will spread the data more nicely.

veg_fig <- veg %>%
  left_join(select(climateNFI, c("NFI_id", "AHM")),
            by = "NFI_id") %>%
  # Order treatment, location appropriately
  mutate(
    treatment = fct_reorder(treatment, retention),
    location = fct_reorder(location, AHM, .desc = TRUE),
    harvest = case_when(
      # Give the meas_seq more descriptive names, and set a coresponding index.
      meas_seq == 0 ~ "pre-logging",
      meas_seq == 1 ~ "1yr post",
      meas_seq == 2 ~ "3yr post",
      .default = str_to_lower(meas_seq))
  ) %>%
  mutate(harvest = fct_reorder(harvest, as.numeric(meas_seq))) %>%
  # Drop germinants
  filter(vegGroup != "GERMINANT")

## 2.1 Richness v. retention ----

rich_v_ret <- 
  ggplot(data = veg_fig %>%
           # Calculating richness for every plot by vegGroup
           reframe(richness = n_distinct(spp),
                          .by = c(retention, treatment, NFI_id, harvest, meas_seq, vegGroup)) %>%
           #' Averaging across all replicates and locations. Plots only 
           #' distinguished by treatment and measurement year.
           summarise(richness = mean(richness),
                     .by = c(retention, treatment, harvest, meas_seq, vegGroup))) +
  geom_col(aes(x = treatment,
               y = richness,
               fill = vegGroup),
           position = "stack") +
         #  width = 0.7)+
  scale_fill_manual(values = c("#7A6F55", "#2E7D32", "#A5D6A7", "#D4A373")) +
  labs(x = "Retention treatment",
       y = "Species richness",
       fill = "Vegetation group") +
  theme_classic() +
  facet_grid(~ harvest) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.x = element_text(vjust = -0.5))

  

## 2.2 Percent cover v. retention ----

pct_v_ret <- 
    ggplot(data = veg_fig %>%
             # Combining percent cover across canopy levels for the same species.
             reframe(ec_spp_pct = sum(ec_spp_pct),
                     .by = c(retention, treatment, NFI_id, harvest, meas_seq, vegGroup)) %>%
             #' Averaging across replicates: now agnostic to location, replicates but 
             #' cumulative across species. If a species is only in one replicate 
             #' it will still show up and add to the total percent cover.
             summarise(ec_spp_pct = mean(ec_spp_pct),
                       .by = c(retention, treatment, harvest, meas_seq, vegGroup))) +
      geom_col(aes(x = treatment,
                   y = ec_spp_pct,
                   fill = vegGroup),
               position = "stack")+
      scale_fill_manual(values = c("#7A6F55", "#2E7D32", "#A5D6A7", "#D4A373")) +
      labs(x = "Retention treatment",
           y = "Percent cover",
           fill = "Vegetation group") +
      theme_classic() +
      facet_grid(~ harvest) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            axis.title.x = element_text(vjust = -0.5))

## 2.3 Richness vs location ----

rich_v_loc <- 
    ggplot(data = veg_fig %>%
             dplyr::reframe(richness = n_distinct(spp),
                            .by = c(location, vegGroup, harvest, meas_seq))) +
      geom_col(aes(x = location,
                   y = richness,
                   fill = vegGroup),
               position = "stack") +
      #  width = 0.7)+
      scale_fill_manual(values = c("#7A6F55", "#2E7D32", "#A5D6A7", "#D4A373")) +
      labs(x = "Site<br><span style='font-size:9pt;'>Increasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
           y = "Species richness",
           fill = "Vegetation group") +
      theme_classic() +
      facet_grid(~ harvest) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            axis.title.x = element_text(vjust = -0.5),
            axis.title = ggtext::element_markdown())

## 2.4 Percent cover vs location ----

pct_v_loc <-     
    ggplot(veg_fig %>%
             # Combining percent cover across canopy levels for the same species.
             reframe(ec_spp_pct = sum(ec_spp_pct),
                     .by = c(location, treatment, NFI_id, harvest, meas_seq, vegGroup)) %>%
             #' Averaging across replicates: now agnostic to replicates but 
             #' cumulative across species. If a species is only in one replicate 
             #' it will still show up and add to the total percent cover.
             summarise(ec_spp_pct = mean(ec_spp_pct),
                       .by = c(location, treatment, harvest, meas_seq, vegGroup))) +
  geom_col(aes(x = location,
                   y = ec_spp_pct,
                   fill = vegGroup),
               position = "stack")+
      scale_fill_manual(values = c("#7A6F55", "#2E7D32", "#A5D6A7", "#D4A373")) +
      labs(x = "Site<br><span style='font-size:9pt;'>Increasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
           y = "Percent cover",
           fill = "Vegetation group") +
      theme_classic() +
      facet_grid(~ harvest) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            axis.title = ggtext::element_markdown())
    
# 3. Shannon figures -----------------------------------------------------------

graphable_shannon <- veg %>%
      
      # Sum percent cover when the same species reoccurs across multiple EC levels
      reframe(ec_spp_pct = sum(ec_spp_pct),
              .by = c(location, treatment, retention, NFI_id, meas_seq, vegGroup, spp)) %>%
      # Calculate Shannon Index and richness by group
      group_by(location, treatment, retention, NFI_id, meas_seq, vegGroup) %>%
      mutate(pi = ec_spp_pct/sum(ec_spp_pct),
             shannon = - pi * log(pi)) %>%
      reframe(total_pct = sum(ec_spp_pct),
              richness = n_distinct(spp),
              shannon = sum(shannon)) %>%
  
  
      # Add in AHM
      left_join(select(climateNFI, c("NFI_id", "AHM")),
                by = "NFI_id") %>%
      
      # Bring in missing plot from veg.Data
      bind_rows(NAR.2502002) %>%
      mutate(
        harvest = case_when(
          # Give the meas_seq more descriptive names, and set a coresponding index.
          meas_seq == 0 ~ "pre-logging",
          meas_seq == 1 ~ "1yr post",
          meas_seq == 2 ~ "3yr post",
          .default = str_to_lower(meas_seq)),
        meas_seq = c("pre-logging" = 0,
                     "1yr post" = 1,
                     "3yr post" = 2)[harvest]) %>%
      mutate(harvest = fct_reorder(harvest, meas_seq),
             location = fct_reorder(location, AHM, .desc = TRUE)) %>%
      
      # Remove the total and germinant layers.
      filter(vegGroup != "GERMINANT", vegGroup != "TOTAL")

## 3.1 Shannon v. aridity/location -------

shan_v_loc <-     
    ggplot(graphable_shannon%>%
             # Average shannon for each treatment/vegGroup combo
             summarise(shannon = mean(shannon),
                       AHM = mean(AHM),
                       .by = c(location, treatment, harvest, meas_seq, vegGroup)))+
           geom_col(aes(x = location,
                   y = shannon,
                   fill = vegGroup),
               position = "stack") +
      #  width = 0.7)+
      scale_fill_manual(values = c("#7A6F55", "#2E7D32", "#A5D6A7", "#D4A373")) +
      labs(x = "Site<br><span style='font-size:9pt;'>Increasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
           y = "Shannon diversity index (H)",
           fill = "Vegetation group") +
      theme_classic() +
      facet_grid(~ harvest) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            axis.title.x = element_text(vjust = -0.5),
            axis.title = ggtext::element_markdown())
    
## 3.2 Shannon v. retention -------

shan_v_ret <-     
    ggplot(graphable_shannon %>%
             # Average shannon for each treatment/vegGroup combo
             summarise(shannon = mean(shannon),
                       AHM = mean(AHM),
                       .by = c(retention, treatment, harvest, meas_seq, vegGroup)))+
      geom_col(aes(x = treatment,
                   y = shannon,
                   fill = vegGroup),
               position = "stack") +
      #  width = 0.7)+
      scale_fill_manual(values = c("#7A6F55", "#2E7D32", "#A5D6A7", "#D4A373")) +
      labs(x = "Retention treatment",
           y = "Shannon diversity index (H)",
           fill = "Vegetation group") +
      theme_classic() +
      facet_grid(~ harvest) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            axis.title.x = element_text(vjust = -0.5))

# 4. Figs to print  -------------------------------------------------------------

## 4.1 Retention ----

pct_v_ret + rich_v_ret + shan_v_ret + plot_layout(ncol = 1)

## 4.2 Location ----

pct_v_loc + rich_v_loc + shan_v_loc + plot_layout(ncol = 1)

# 5. Missing data overview fig  -----------------------------------------------------------

    ggplot(veg %>%
             mutate(treatment = fct_relevel(treatment, 
                                            "clearcut", "seed tree", "30% retention", "60% retention", "control")) %>%
             summarise(.by = c(location, treatment, NFI_id, meas_seq)),
           aes(treatment, NFI_id))+
      geom_col(colour = "black",
               fill = "lightgrey") +
      facet_grid(meas_seq ~ location) + 
      labs(y = "No. NFI plots",
           x = "Treatment")+
      theme(
        axis.text.x = element_text(angle = 75,
                                   hjust = 1),
        axis.text.y = element_blank(),
        panel.grid = element_blank()
      )
