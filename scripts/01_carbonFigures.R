#' C
#' 

# Setup  -----------------------------------------------------------------------
## 1.1 Universal serif font theme -----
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

## Distinct colour function --------
scale_C_distinct <- function(scale = c("colour", "fill"), palette = 7, update_legend = TRUE) {
  
  
  palettes <- list(
    `7` = list(
      values = c("#1B7F5A", "#E69F00", "#D55E00", "#CC79A7", "#8ECae6", "grey20", "#0072B2"),
      labels = if (update_legend) {
        c("Live trees", "Dead trees", "Understory", "Debris", "Roots", "Forest floor", "Mineral soil") # option to pretty up the legend
      } else {NULL}
    ),
    `4` = list(values = c("#1B7F5A", "#5DA5DA", "#C98C1D", "#4B1D5A")),
    `5` = list(
      values = c("lightgreen", "#5DA5DA", "#C98C1D", "#4B1D5A", "#1B7F5A"))
  )
  
  pal <- palettes[[as.character(palette)]]
  
  
  labels <- if (update_legend) {
    c("Live trees", "Dead trees", "Understory", "Debris", "Roots", "Forest floor", "Mineral soil")
  } else {NULL}
  
  out <- list()
  
  if ("colour" %in% scale) {out <- c(out, scale_color_manual(name = "Carbon Pools",
                                                             values = values,
                                                             labels = labels))}
  if ("fill" %in% scale) {out <- c(out, scale_fill_manual(name = "Carbon Pools",
                                                          values = values,
                                                          labels = labels))}

  out
}

## 1.3 Grouped long dataframe -------
figC <- groupedC |> 
  filter(!(meas_seq == 1 & treatment == "control")) |>
  pivot_longer(cols = roots:dead_trees,   # all your carbon columns
                                 names_to = "c_pool",
                                 values_to = "carbon") |>
  
  # Assign indices to the carbon pools
  mutate(pool_pos = c("soil_min" = 1,
                      "ff" = 2,
                      "roots" = 3,
                      "debris" = 4,
                      "understory" = 5,
                      "live_trees" = 6,
                      "dead_trees" = 7)[c_pool],
         # Reorder the locations by aridity.
         location = fct_reorder(location, AHM, .desc = TRUE))


### 1.3.1 total carbon values---------
# to place above the bars on figures.

tot_by_trt <- figC %>%
  mutate(meas_seq = as.numeric(meas_seq),
         year = fct_reorder(year, meas_seq)) %>%
  summarise(carbon = mean(carbon, na.rm = TRUE),
            .by = c(treatment, year, meas_seq, c_pool, pool_pos)) %>%
  summarise(total_carbon = sum(carbon),
            .by = c(treatment, year))


## 1.4 Calculate Recovery ------
    #' as an annualized subtraction, resistant to small changes in small pools yr 3 - yr 1. Divided by Δy.
    #' In these scenarios, we will need to again drop the controls because there is no year 1.

### 1.4.1 groupedC recovery ------
# For aggregated carbon pools in fig 3.1 below.

deltaC <- 
  groupedC |>
  
  left_join(veg |>
              mutate(yyyy = as.numeric(substr(date, 1, 4))) |>
              distinct(NFI_id, meas_seq, yyyy),
            by = c("NFI_id", "meas_seq")) |>
  
  # Paste in a value for the missing 2502002 in veg.  
  mutate(yyyy = case_when(NFI_id == 2502002 & meas_seq == 1 ~ 2019,
              .default = yyyy)) |>
  
  # Pull out the pre-logging data and create the subtraction
  filter(meas_seq != 0 & treatment != "control") |>
  filter(NFI_id != 2504001) |>
  
  ungroup() |>
  
  # subtract 3 (or 4)y-after by 1y-post.
  summarise(
    across(roots:yyyy,
           ~ .[meas_seq == 2] - .[meas_seq == 1]),
    .by = c(location, rep, treatment, retention, NFI_id, AHM))|>
    
  # annualize the carbon deltas
  mutate(across(roots:total,
                ~ . / yyyy)) |>
  select(-c(yyyy)) |>
  
  pivot_longer(cols = roots:dead_trees,
               names_to = "c_pool",
               values_to = "carbon") |>
  # ---- For plotting: order sites by AHM and C pools by 'height' ---
  mutate(pool_pos = c("soil_min" = 7,
                      "ff" = 6,
                      "roots" = 5,
                      "debris" = 4,
                      "understory" = 3,
                      "live_trees" = 1,
                      "dead_trees" = 2,
                      "total" = 8,
                      "above_total" = 9,
                      "below_total" = 10)[c_pool],
         # Reorder the locations by aridity.
         location = fct_reorder(location, AHM, .desc = TRUE)) |>
  mutate(c_pool = fct_reorder(c_pool, pool_pos)) |>
  summarise(carbon = mean(carbon),
            AHM = mean(AHM),
            .by = c(location, treatment, c_pool, pool_pos))


### 1.4.2 carbon recovery -----
# For unaggregated figures

delta_carbon <- 
  carbon |>
  summarise(retention = retention,
            canopy = canopy,
            AHM = AHM,
            roots = sum_or_na(liveRoot_lrg, liveRoot_sm, stumpRoot),
            soil_min_15 = soil_min_15,
            ff = ff,
            cwd = cwd,
            sfwd = sum_or_na(cwd, swd, fwd),
            bryoid = bryoid,
            herb = herb,
            shrub = sum_or_na(shrub_lrg, shrub_sm),
            liveTree_lrg = liveTree_lrg,
            liveTree_sm = liveTree_sm,
            dead_trees = sum_or_na(stump, deadTree_sm, deadTree_lrg),
            .by = c(location, treatment, rep, NFI_id, year, meas_seq)) |>
  left_join(veg |>
              mutate(yyyy = as.numeric(substr(date, 1, 4))) |>
              distinct(NFI_id, meas_seq, yyyy),
            by = c("NFI_id", "meas_seq")) |>
  
  # Paste in a value for the missing 2502002 in veg.  
  mutate(yyyy = case_when(NFI_id == 2502002 & meas_seq == 1 ~ 2019,
                          .default = yyyy)) |>
  
  # Pull out the pre-logging data and create the subtraction
  filter(meas_seq != 0 & treatment != "control") |>
  filter(NFI_id != 2504001) |>
  
  ungroup() |>
  relocate(location, AHM, treatment, retention, rep, NFI_id, year, meas_seq, yyyy) |>
  
  # subtract 3 (or 4)y-after by 1y-post.
  summarise(
    across(yyyy:dead_trees,
           ~ .[meas_seq == 2] - .[meas_seq == 1]),
    .by = c(location, rep, treatment, NFI_id, AHM))|>
  
  # annualize the carbon deltas
  mutate(across(roots:dead_trees,
                ~ . / yyyy)) |>
  select(-c(yyyy)) |>
  
  pivot_longer(cols = roots:dead_trees,
               names_to = "c_pool",
               values_to = "carbon") |>
  # ---- For plotting: order sites by AHM and C pools by 'height' ---
  mutate(pool_pos = c("roots" = 11,
                      "soil_min_15" = 10,
                      "ff" = 9,
                      "cwd" = 8,
                      "sfwd" = 7,
                      "bryoid" = 6,
                      "herb" = 5,
                      "shrub" = 4,
                      'liveTree_lrg' = 1,
                      'liveTree_sm' = 2,
                      "dead_trees" = 3)[c_pool],
         # Reorder the locations by aridity.
         location = fct_reorder(location, AHM, .desc = TRUE)) |>
  mutate(c_pool = fct_reorder(c_pool, pool_pos)) |>
  summarise(carbon = mean(carbon),
            AHM = mean(AHM),
            .by = c(location, treatment, c_pool, pool_pos))

# 2. Basic stocks figures  -------------------------------------------------------------

## 2.1 Carbon against location ----

c_v_loc <- 
  ggplot(figC %>%
           # Order sites by AHM
           mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                  year = fct_reorder(year, meas_seq)) %>%
           summarise(carbon = mean(carbon),
                     AHM = mean(AHM),
                     .by = c(location, year, meas_seq, c_pool, pool_pos)),
         aes(location,carbon,
             fill = c_pool)) +
  geom_col() +
  scale_fill_viridis_d(option = "cividis") +
  labs(#x = "Location\n\u2192 Increasing site-averaged annual heat-moisture index (AHM) \u2192",
    x = "Location<br><span style='font-size:9pt;'>Increasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
    y = "Carbon (Mg/ha)",
    fill = "Carbon Pool") +
  theme_MTPemm(base_size = 12) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = ggtext::element_markdown()
  ) + 
  facet_grid(~ year)


## 2.2 Carbon against treatment ----

c_v_treat <- 
  ggplot(figC %>%
           # Order sites by AHM
           mutate(meas_seq = as.numeric(meas_seq),
                  c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                  year = fct_reorder(year, meas_seq)) %>%
           summarise(carbon = mean(carbon, na.rm = TRUE),
                     AHM = mean(AHM),
                     .by = c(treatment, year, meas_seq, c_pool, pool_pos)),
         aes(treatment,carbon,
             fill = c_pool)) +
  geom_col() +
  geom_text(data = tot_by_trt,
            aes(treatment, total_carbon, label = round(total_carbon, 1)),
            vjust = -0.4,
            size = 10,
            size.unit = "pt",
            inherit.aes = FALSE) +
  scale_fill_viridis_d(option = "cividis") +
  labs(x = "year retention",
       y = "Carbon (Mg/ha)",
       fill = "Carbon Pool") +
  borderless_themeMTP(12, base_family = "helvetica") +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.title = ggtext::element_markdown()
    
  ) + 
  facet_grid( ~ year)


## 2.3 Master overview figures
rm_x_text = theme(axis.title.x=element_blank(),
                  axis.text.x=element_blank(),
                  axis.ticks.x=element_blank())
rm_fct_labs = theme(strip.text = element_blank())


## 2.3 Retention layout ----

(pct_v_loc + guides(fill="none") + rm_x_text) + 
  (rich_v_loc + rm_x_text + rm_fct_labs) + 
  (shan_v_loc + guides(fill="none") + rm_x_text + rm_fct_labs) + 
  (c_v_treat + rm_fct_labs) + 
  plot_layout(ncol = 1)

## 2.4 Location layout ----

(pct_v_loc + guides(fill="none") + rm_x_text) + 
  (rich_v_loc + rm_x_text + rm_fct_labs) + 
  (shan_v_loc + guides(fill="none") + rm_x_text + rm_fct_labs) + 
  (c_v_loc + rm_fct_labs) + 
  plot_layout(ncol = 1)

# 3. Aggregate recovery figures ------------------------------------------------

## 3.1 All aggregate pools -----------


ggplot(deltaC,
       aes(location, carbon,
           fill = c_pool)) +
  geom_col() +
  geom_hline(yintercept = 0) +
  # Label the bars
  #geom_text(
  #  aes(label = #pool_pos),
  #        ifelse(abs(carbon) > 1, pool_pos, "")),
  #  position = position_stack(vjust = 0.5),
  #  size = 2.5,
  #  colour = "white") +
  
  scale_C_distinct(scale = "fill") +
  labs(#x = "Location\n\u2192 Increasing site-averaged annual heat-moisture index (AHM) \u2192",
    x = "Location<br><span style='font-size:9pt;'>
          Decreasing site-averaged annual heat-moisture index (AHM) &rarr;</span>",
    y = "Carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)",
    fill = "Carbon Pool") +
  theme_MTPemm(base_size = 12) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.title = ggtext::element_markdown()
  ) + 
  facet_grid(~ treatment)

ggsave("recovery_aggregate.jpeg", 
       scale = 0.9, units = "px",
       width = 3000,
       height = 2500,
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon")


 ## 3.2 Aboveground Pools ----------
above_recovery <- 
  ggplot(delta_carbon |>
           filter(pool_pos <= 6),
         aes(location, carbon,
             fill = c_pool)) +
    geom_col() +
    geom_hline(yintercept = 0) +
    # Label the bars
    # geom_text(
    #  aes(label = #pool_pos),
    #        ifelse(abs(carbon) > 1, pool_pos, "")),
    #  position = position_stack(vjust = 0.5),
    #  size = 2.5,
    #  colour = "white") +
    
    scale_fill_manual(
      values = c("#1B7F5A", "#F0E442", "grey80", "#D55E00", "#8ECae6", "#0072B2"),
      labels = c("Live trees (lrg)", "Live trees (sm)", "Dead trees", 
          "Shrubs", "Herbs", "Bryoids")) +
    labs(
      x = "Location<br><span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
      y = "Carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)",
      fill = "<span style='font-size:9pt;'>Aboveground</span><br>Carbon Pools") +
    theme_MTPemm(base_size = 12) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.title = ggtext::element_markdown(),
      legend.title = ggtext::element_markdown()
    ) + 
    facet_grid(~ treatment)

## 3.3 Belowground pools (with debris) ----------

below_recovery <- 
  ggplot(delta_carbon |>
           filter(pool_pos >= 7),
         aes(location, carbon,
             fill = c_pool)) +
    geom_col() +
    geom_hline(yintercept = 0) +
    # Label the bars
    # geom_text(
    #  aes(label = #pool_pos),
    #        ifelse(abs(carbon) > 1, pool_pos, "")),
    #  position = position_stack(vjust = 0.5),
    #  size = 2.5,
    #  colour = "white") +
    
    scale_fill_manual(
      values = c("#F0E442", "#E69F00", "#8ECae6", "#0072B2", "grey20"),
      labels = c("Woody debris (small - fine)", "Woody debris (coarse)",
                 "Forest floor", "Mineral soil (to 15cm)", "Roots")) +
    labs(
      x = "Location<br><span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
      y = "Carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)",
      fill = "<span style='font-size:9pt;'>Belowground</span><br>Carbon Pools") +
    theme_MTPemm(base_size = 12) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.title = ggtext::element_markdown(),
      legend.title = ggtext::element_markdown()
    ) + 
    facet_grid(~ treatment)

## 3.4 compound figure ----

above_recovery + theme(axis.title.x = element_blank()) + 
  below_recovery +
  patchwork::plot_layout(ncol = 1)

# Removing more labels (looks worse?)
 #above_recovery + theme(axis.title.x = element_blank(),
#                       axis.text.x = element_blank()) + 
#  below_recovery + theme(strip.text = element_blank(),
#                         strip.background = element_blank()) + 
#  patchwork::plot_layout(ncol = 1)

ggsave("recovery_by_component.jpeg", 
       scale = 0.9, units = "px",
       width = 3000,
       height = 3000,
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon")
 