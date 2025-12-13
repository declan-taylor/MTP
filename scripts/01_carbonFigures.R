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

## Distinct colour function --------
scale_C_distinct <- function(scale = c("colour", "fill"), update_legend = TRUE) {
  
  values <- c("#1B7F5A", "#E69F00", "#D55E00", "#CC79A7", "#8ECae6", "grey20", "#0072B2")
  labels <- if (update_legend) {
    c("1 – Live trees", "2 – Dead trees", "3 – Understory", "4 – Debris", "5 – Roots", "6 – Forest floor", "7 – Mineral soil")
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

## 1.3 Calculate Recovery ------
    #' as an annualized subtraction, resistant to small changes in small pools yr 3 - yr 1. Divided by Δy.
    #' In these scenarios, we will need to again drop the controls because there is no year 1.

### 1.3.1 groupedC recovery ------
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


### 1.3.2 carbon recovery -----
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

# 3. Aggregate recovery figures ------------------------------------------------

## 3.1 All aggregate pools -----------


ggplot(deltaC,
       aes(location, carbon,
           fill = c_pool)) +
  geom_col() +
  geom_hline(yintercept = 0) +
  # Label the bars
  geom_text(
    aes(label = #pool_pos),
          ifelse(abs(carbon) > 1, pool_pos, "")),
    position = position_stack(vjust = 0.5),
    size = 2.5,
    colour = "white") +
  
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
           filter(pool_pos <= 8),
         aes(location, carbon,
             fill = c_pool)) +
    geom_col() +
    geom_hline(yintercept = 0) +
    # Label the bars
    geom_text(
      aes(label = #pool_pos),
            ifelse(abs(carbon) > 1, pool_pos, "")),
      position = position_stack(vjust = 0.5),
      size = 2.5,
      colour = "white") +
    
    scale_fill_manual(
      values = c("#1B7F5A", "#E69F00", "#D55E00", "#CC79A7", "#F0E442", "#8ECae6", "grey20", "#0072B2"),
      labels = c("1 – Live trees (lrg)", "2 – Live trees (sm)", "3 – Dead trees", 
          "4 – Shrubs", "5 – Herbs", "6 – Bryoids", 
          "7 – Woody debris (small - fine)", "8 - Woody debris (coarse)")) +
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
    geom_text(
      aes(label = #pool_pos),
            ifelse(abs(carbon) > 1, pool_pos, "")),
      position = position_stack(vjust = 0.5),
      size = 2.5,
      colour = "white") +
    
    scale_fill_manual(
      values = c("#F0E442", "#E69F00", "#8ECae6", "#0072B2", "grey20"),
      labels = c("7 – Woody debris (small - fine)", "8 - Woody debris (coarse)",
                 "9 - Forest floor", "10 - Mineral soil (to 15cm)", "11 - Roots")) +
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
above_recovery + theme(axis.title.x = element_blank(),
                       axis.text.x = element_blank()) + 
  below_recovery + theme(strip.text = element_blank(),
                         strip.background = element_blank()) + 
  patchwork::plot_layout(ncol = 1)

ggsave("recovery_by_component.jpeg", 
       scale = 0.9, units = "px",
       width = 3000,
       height = 3000,
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon")
 