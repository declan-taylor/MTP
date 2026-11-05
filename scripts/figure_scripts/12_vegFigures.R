# VEGETATION FIGURES -----------------------------------------------------------
#' @Description: A variety of figures for use in understanding of vegetation 
#' responses to logging.

#' @Author Declan Taylor
#' @Date 02 April 2024


# 1. Setup ---------------------------------------------------------------------
library(tidyverse)
library(patchwork)

theme_MTPemm <- function(base_size = 15, base_family = "Times New Roman") {
  theme(
    panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.75),
    panel.grid.major = element_line(colour = "gray60", linewidth = 0.05),
    panel.grid.minor = element_blank(),
    axis.text  = element_text(size = base_size, family = base_family),
    axis.title = element_text(size = base_size, family = base_family),
    text       = element_text(family = base_family)
  )
}

borderless_themeMTP <- function(base_size = 15, base_family = "Times New Roman") {
  theme_classic() +
    theme(
      panel.grid.major = element_line(colour = "gray60", linewidth = 0.05),
      panel.grid.minor = element_blank(),
      axis.text  = element_text(size = base_size, family = base_family),
      axis.title = element_text(size = base_size, family = base_family),
      text       = element_text(family = base_family)
    )
}


## 1.1 Load data ---------------------------------------------------------------
# we would want to run at least vegData and vegAnalysis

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

# Second iteration, so far only used on the shannon/richness - v - location.
figC <- group_calcs %>%
  filter(vegGroup != "GERMINANT") %>%
  mutate(meas_seq = as.numeric(meas_seq),
         year = fct_reorder(year, meas_seq)) %>%
  summarise(richness = mean(richness, na.rm = TRUE),
            shannon = mean(shannon, na.rm = TRUE),
            total_pct = mean(total_pct, na.rm = TRUE),
            .by = c(treatment, year, meas_seq, vegGroup))

# 2. Richness / pctCov figures --------------------------------------------------------------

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

## 2.3 Richness v. location ----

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

## 2.4 Percent cover v. location ----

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

## 2.5 richness v. treatment ----

#rich_v_treat <- 
  ggplot(figC,
         aes(treatment, richness,
             fill = vegGroup)) +
  geom_col() +
  geom_text(data = figC %>%
              summarise(tot_richness = sum(richness, na.rm = TRUE),
                        .by = c(treatment, year, meas_seq)),
            aes(treatment, tot_richness, 
                label = round(tot_richness, 1)),
            vjust = -0.4,
            size = 10,
            size.unit = "pt",
            inherit.aes = FALSE) +
  scale_fill_viridis_d(option = "cividis") +
  labs(x = "year retention",
       y = "Species richness",
       fill = "Vegetation group") +
  borderless_themeMTP(12, base_family = "helvetica") +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = ggtext::element_markdown()
    
  ) + 
  facet_grid( ~ year)
    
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


## 3.3 shannon v. treatment ----

#tot_shan <-  
  figC %>%
  summarise(sum_shannon = sum(shannon, na.rm = TRUE),
            .by = c(treatment, year, meas_seq)) %>%
  left_join(
    # Get total shannon values averaged across treatment-years
    total_calcs %>%
      mutate(meas_seq = as.numeric(meas_seq)) %>%
      summarise(tot_shannon = mean(shannon),
                .by = c(treatment, year, meas_seq)),
    # Join on the treatment years to the shannon-sum data
    by = c("treatment", "year", "meas_seq")
  )

# shan_v_loc <- 
  ggplot(figC) +
  geom_col(aes(treatment, shannon,
               fill = vegGroup)) +
  geom_errorbar(data = tot_shan,
                aes(x = treatment,
                    ymin = tot_shannon, 
                    ymax = tot_shannon), 
                width = 0.89, 
                color = "red", 
                size = 1.5) +
  geom_text(data = tot_shan,
            aes(treatment, sum_shannon + 0.08, 
                label = round(tot_shannon, 1)),
            colour = "red",
            vjust = -0.4,
            size = 10,
            fontface = "bold",
            size.unit = "pt",
            inherit.aes = FALSE) +
  scale_fill_viridis_d(option = "cividis") +
  labs(x = "year retention",
       y = "Shannon diversity (H)",
       fill = "Vegetation group") +
  borderless_themeMTP(12, base_family = "helvetica") +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = ggtext::element_markdown()
  ) + 
  facet_grid( ~ year)

# 4. Figs to print  -------------------------------------------------------------

## 4.1 Retention ----

pct_v_ret + rich_v_ret + shan_v_ret + plot_layout(ncol = 1)

## 4.2 Location ----

pct_v_loc + rich_v_loc + shan_v_loc + plot_layout(ncol = 1)


# 5. Recovery figures ----------------------------------------------------------

## 5.1 Calculate recovery (dataframe) ----
delta_veg <- group_calcs |>
  ungroup() |>
  bind_rows(total_calcs |>
              mutate(vegGroup = "TOTAL")) %>%
  filter(meas_seq != 0) |>
  left_join(veg |>
              mutate(yyyy = as.numeric(substr(date, 1, 4))) |>
              distinct(NFI_id, meas_seq, yyyy),
            by = c("NFI_id", "meas_seq")) |>
  add_row(location = factor("NAR"), treatment = factor("seed tree"), retention = 0.1, NFI_id = 2502002, meas_seq = factor("1"), year = factor("1yr post"),
          vegGroup = factor(c("TOTAL", "BRYOID", "SHRUB", "HERB", "TREE", "GERMINANT")), total_pct = 0, richness = 0, shannon = 0, yyyy = 2019) |>
  filter(vegGroup != "GERMINANT") |>
  pivot_longer(total_pct:shannon,
               names_to = "response") |> 
  pivot_wider(names_from = vegGroup,
              id_cols = c(location, treatment, retention, NFI_id, meas_seq, year, yyyy, response)) %>%
  replace(is.na(.), 0) %>% # All NAs are true 0s. This is what requires the pivoting, to expose missing 0s.
  summarise(
    across(c(yyyy, HERB, SHRUB, TREE, BRYOID, TOTAL),
           ~ .[meas_seq == 2] - .[meas_seq == 1]),
    .by = c(location, treatment, retention, NFI_id, response))|>
  
  # annualize the carbon deltas
  mutate(across(HERB:TOTAL,
                ~ . / yyyy)) |>
  select(-c(yyyy)) |>
  pivot_longer(HERB:TOTAL,
               names_to = "vegGroup") |>
  pivot_wider(names_from = response,
              values_from = value) %>%
  left_join(climateNFI %>%
              select(NFI_id, AHM),
            by = c("NFI_id")) %>%
  mutate(veg_order = c("TREE" = 1,
                       "SHRUB" = 2,
                       "HERB" = 3,
                       "BRYOID" = 4,
                       "TOTAL" = 5)[vegGroup],
         location = fct_reorder(location, AHM, .desc = TRUE)) |>
  mutate(vegGroup = fct_reorder(vegGroup, veg_order)) |>
  summarise(total_pct = mean(total_pct),
            shannon = mean(shannon),
            richness = mean(richness),
            AHM = mean(AHM),
            .by = c(location, treatment, vegGroup, veg_order)) |>
  arrange(location, treatment, vegGroup)

## 5.2 Recovery figures

veg_recovery_fig <- function(response, response_title){
  ggplot(delta_veg %>%
           filter(vegGroup != "TOTAL"),
         aes(location, get(response),
             fill = vegGroup)) +
    geom_col() +
    geom_hline(yintercept = 0) +
    # Label the bars
    #geom_text(
    #  aes(label = #pool_pos),
    #        ifelse(abs(carbon) > 1, pool_pos, "")),
    #  position = position_stack(vjust = 0.5),
    #  size = 2.5,
    #  colour = "white") +
    
    scale_fill_manual(values = c("#7A6F60", "#2E7D32", "#A5D6A7", "#D4A373")) +
    labs(#x = "Location\n\u2192 Increasing site-averaged annual heat-moisture index (AHM) \u2192",
      x = "Location<br><span style='font-size:9pt;'>
          Increasing aridity (site-averaged annual heat-moisture index; AHM) &rarr;</span>",
      y = response_title,
      fill = "Vegetation group") +
    theme_MTPemm(base_size = 12) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.title.x = ggtext::element_markdown(),  # explicit
      axis.title.y = ggtext::element_markdown() 
    ) + 
    facet_grid(~ treatment)
}

delta_veg$location <- fct_rev(delta_veg$location)

veg_recovery_fig("shannon", "Shannon's diversity index (ΔH yr<sup>-1</sup>)")  
ggsave("recovery_shannon.jpeg", 
       scale = 1.25,
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/veg")

veg_recovery_fig("richness", "Species richness change (Δspp yr<sup>-1</sup>)")  
ggsave("recovery_richness.jpeg", 
       scale = 1.25,
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/veg")

veg_recovery_fig("total_pct", "Percent cover change yr<sup>-1</sup>")  
ggsave("recovery_pctCov.jpeg", 
       scale = 1.25,
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/veg")


# 6. Veg composition change  ---------------------------------------------------

spp_comp <- veg |> 
  filter(EC_id != "A" & EC_id != "B1" & vegGroup != "GERMINANT" & vegGroup != "TREE"
         ) |>
  # Sum percent cover when the same species reoccurs across multiple EC levels
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, retention, NFI_id, meas_seq, year, vegGroup, spp)) |>
  add_row(location = factor("NAR"), treatment = factor("seed tree"), retention = 0.1, NFI_id = 2502002, meas_seq = factor("1"), year = factor("1yr post"),
          vegGroup = factor(c("BRYOID", "SHRUB", "HERB")), spp = NA, ec_spp_pct = 0) |>
  # Add aridity data and replicate number
  left_join(climateNFI %>%
              select(NFI_id, treatment, AHM, replicate),
            by = c("NFI_id", "treatment")) |>
  
  # Add vegetation characteristics
  left_join(
    read_csv("./data/vegetation/veg_characteristics.csv") |>
      mutate(spp = case_when(
           grepl("POA.*", spp) ~ sub("^(.{3})(.*)$", "\\1 \\2", spp),
           .default = sub("^(.{4})(.*)$", "\\1 \\2", spp)
         )),
    by = c("spp", "vegGroup")) |>
  mutate(characteristic = case_when(
    invasive == 1 ~ "invasive",
    disturbance_preferred == 1 ~ "disturbance_preferred",
    disturbance == 1 ~ "disturbance",
    shade == 1 ~ "shade_pref",
    .default = "none"
  )) |>
  
  # Relative abundance = pctCov_sppA / totalPctCov by NFI & meas_seq (each plot-year combination)
  group_by(treatment, year, vegGroup) |>
  mutate(
    total_pct = sum(ec_spp_pct, na.rm = TRUE),
    rel_abn = ec_spp_pct / total_pct
  ) |>
  ungroup()



# factor by year, x-axis is AHM, and the bars are species percent cover colour coded by the tags we've created. could do relative abundance and absolute abundance.
# could repeat this and qualify by vegetation group



ggplot(spp_comp,
       aes(x = year,
           y = rel_abn,
           fill = characteristic)) +
  geom_col() +
  
  scale_fill_manual(values = c("#F7A531", "#F9C03F", "#D55E00", "#8FBF8A", "#107F69"),
                      labels = c("disturbance-prefrence","disturbance-compatible", "invasive", "neither preference", "shade-preference")) +
  scale_x_discrete(guide = guide_axis(angle = 20)) +
  
  labs(x = "Measurement year",
       y = "Relative abundance",
       fill = "Plant habitat characteristic") +
  
  #facet_grid(. ~ treatment) +
  facet_grid(factor(vegGroup, levels = c("SHRUB", "HERB", "BRYOID")) 
             ~ treatment) +
  
  theme_MTPemm(12) +
  theme(strip.text = element_text(face = "bold"),
        axis.text = element_text(size = 10),
        panel.border = element_rect(color = "gray45", fill = NA, linewidth = 1),
        strip.background = element_rect(color = "gray45", fill = "grey98", linewidth = 1))



ggsave("veg_comp_by_group.jpeg", path = "./figures/veg",
       scale = 1.3)
       
ggsave("veg_comp.jpeg", path = "./figures/veg",
       scale = 1)


# 7. Missing data overview fig  ------------------------------------------------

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
