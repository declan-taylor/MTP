#' C
#' 

# 1. Setup  -----------------------------------------------------------------------
## 1.1 Universal serif font theme -----
theme_MTPemm <- function(base_size = 10, base_family = "Times New Roman") {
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
        c("Live trees", "Dead trees", "Understory", "Debris", "Roots", "Forest floor", "Mineral soil")
      } else { NULL }
    ),
    `4` = list(values = c("#1B7F5A", "#5DA5DA", "#C98C1D", "#4B1D5A")),
    `5` = list(
      values = c("lightgreen", "#5DA5DA", "#C98C1D", "#4B1D5A", "#1B7F5A"))
  )
  
  pal <- palettes[[as.character(palette)]]
  
  # Use pal$values and pal$labels instead of bare `values` and `labels`
  out <- list()
  
  if ("colour" %in% scale) {
    out <- c(out, scale_color_manual(name = "Carbon Pools",
                                     values = pal$values,
                                     labels = pal$labels))
  }
  if ("fill" %in% scale) {
    out <- c(out, scale_fill_manual(name = "Carbon Pools",
                                    values = pal$values,
                                    labels = pal$labels))
  }
  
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

### 1.4.1 recovery data ------

# ── Shared intermediate: wide, per-rep, annualized ───────────────────────────
delta_wide <- carbon |>
  summarise(
    retention = retention, canopy = canopy, AHM = AHM,
    roots      = sum_or_na(liveRoot_lrg, liveRoot_sm, stumpRoot),
    soil_min   = soil_min_15,
    ff         = ff,
    cwd        = cwd,
    sfwd       = sum_or_na(swd, fwd),
    bryoid     = bryoid,
    herb       = herb,
    shrub      = sum_or_na(shrub_lrg, shrub_sm),
    liveTree_lrg = liveTree_lrg,
    liveTree_sm  = liveTree_sm,
    dead_trees   = sum_or_na(stump, deadTree_sm, deadTree_lrg),
    .by = c(location, treatment, rep, NFI_id, year, meas_seq)
  ) |>
  
  # Add year
  left_join(
    veg |> mutate(yyyy = as.numeric(substr(date, 1, 4))) |> distinct(NFI_id, meas_seq, yyyy),
    by = c("NFI_id", "meas_seq")) |>
  
  # Paste in a value for the missing 2502002 in veg.  
  mutate(yyyy = case_when(NFI_id == 2502002 & meas_seq == 1 ~ 2019, .default = yyyy)) |>
  
  # Extract pre-logging data
  filter(meas_seq != 0, treatment != "control", NFI_id != 2504001) |>
  ungroup() |>
  summarise(
    across(roots:yyyy, ~ .[meas_seq == 2] - .[meas_seq == 1]),
    .by = c(location, rep, treatment, NFI_id, AHM)
  ) |>
  mutate(across(roots:dead_trees, ~ . / yyyy),
         across(roots:dead_trees, ~replace_na(., 0))
  ) |>
  select(-yyyy)

# ── fine-grained pools (Figs 3.2 / 3.3) ────────────────────────
deltaC_fine <- delta_wide |>
  pivot_longer(cols = roots:dead_trees, names_to = "c_pool", values_to = "carbon") |>
  mutate(
    pool_pos = c(roots = 11, soil_min = 10, ff = 9, cwd = 8, sfwd = 7,
                 bryoid = 6, herb = 5, shrub = 4,
                 liveTree_lrg = 1, liveTree_sm = 2, dead_trees = 3)[c_pool],
    location = fct_reorder(location, AHM, .desc = TRUE)
  ) |>
  mutate(c_pool = fct_reorder(c_pool, pool_pos)) |>
  summarise(carbon = mean(carbon), AHM = mean(AHM),
            .by = c(location, treatment, c_pool, pool_pos))


# ── deltaC: aggregated pools (Fig 3.1) ───────────────────────────────────────
deltaC <- delta_wide |>
  mutate(
    live_trees  = sum_or_na(liveTree_lrg, liveTree_sm),
    debris      = sum_or_na(cwd, sfwd),
    understory  = sum_or_na(bryoid, herb, shrub),
    .by = c(location, treatment, rep, NFI_id)
  ) |>
  select(location, rep, treatment, NFI_id, AHM,
         roots, soil_min, ff, debris, understory, live_trees, dead_trees) |>
  pivot_longer(cols = roots:dead_trees, names_to = "c_pool", values_to = "carbon") |>
  mutate(
    pool_pos = c(soil_min = 7, ff = 6, roots = 5, debris = 4,
                 understory = 3, live_trees = 1, dead_trees = 2)[c_pool],
    location = fct_reorder(location, AHM, .desc = TRUE)
  ) |>
  mutate(c_pool = fct_reorder(c_pool, pool_pos)) |>
  summarise(carbon = mean(carbon), AHM = mean(AHM),
            .by = c(location, treatment, c_pool, pool_pos))

deltaC_noLoc <- deltaC %>%
  summarise(carbon = sum(carbon),
            .by = c(treatment, c_pool, pool_pos))

### 1.4.2 standard error calculation --------------------------------------------
# standard error calculated for coarse-scale, location averaged pools

se_data <- delta_wide %>%
  pivot_longer(cols = roots:dead_trees, names_to = "c_pool", values_to = "carbon") %>%
  mutate(half = ifelse(carbon >= 0, "top", "bottom"),
         .by = c(treatment, c_pool)) %>%
  summarise(
    total = sum(carbon, na.rm = TRUE),
    .by = c(half, treatment, NFI_id)) %>%
  summarise(
    se = sd(total) / sqrt(n()),
    .by = c(half, treatment)) %>%
  # Add y-positioning values (summed across tre)
  left_join(deltaC %>%
              summarise(carbon = sum(carbon), # per-plot avg within location, summed across locations.
                        .by = c(treatment, c_pool, pool_pos)) %>%
              mutate(half = ifelse(carbon >= 0, "top", "bottom"),
                     .by = c(treatment, c_pool)) %>%
              summarise(carbon = sum(carbon),
                        .by = c(half, treatment)),
            by = c("half", "treatment"))


# 2. Basic stocks figures  -------------------------------------------------------------

## 2.1 Carbon against location ----

c_v_loc <- 
  ggplot(figC %>%
           # Order sites by AHM
           mutate(meas_seq = as.numeric(meas_seq),
                  year = fct_reorder(year, meas_seq),
                  c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE)) %>%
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
  labs(x = "", # "year retention",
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

## 3.1 All-pools recovery -----
ggplot(deltaC,
       aes(location, carbon,
           fill = c_pool)) +
  geom_col() +
  geom_hline(yintercept = 0) +
  scale_x_discrete( # To supplant the treatment labels with a couple AHM values.
    breaks = c("VEN", "MK"),
    labels = c("36.5", "6.6")) +
  scale_C_distinct(scale = "fill") +
  labs(#x = "Location\n\u2192 Increasing site-averaged annual heat-moisture index (AHM) \u2192",
    #x = "Location<br><span style='font-size:9pt;'>
    #      Decreasing site-averaged annual heat-moisture index (AHM) &rarr;</span>",
    x = "Site humidity<br>
    <span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
    y = "Carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)",
    fill = "Carbon Pool") +
  theme_MTPemm(base_size = 12) +
  theme(
    legend.position = "right",
    #axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.x = element_text(size = 8),
    axis.title.x = ggtext::element_markdown(),
    axis.title.y = ggtext::element_markdown()
  ) + 
  facet_grid(~ treatment)

ggsave("recovery_aggregate.jpeg", 
       scale = 0.9, units = "px",
       width = 3000,
       height = 2500,
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon/recovery")


### 3.1.1 all-pools no-location ----

ggplot(deltaC %>%
         summarise(carbon = mean(carbon), # per-plot avg within location, summed across locations.
                   .by = c(treatment, c_pool, pool_pos)),
       aes(treatment, carbon,
           fill = c_pool)) +
  geom_col() +
  geom_hline(yintercept = 0) +
  #geom_errorbar(
  #  data = se_data,
  #  aes(x = treatment, y = carbon, ymin = carbon - se, ymax = carbon + se),
  #  inherit.aes = FALSE,
  #  width = 0.08, linewidth = 0.35, colour = "grey30") +
  
  scale_C_distinct(scale = "fill") +
  scale_x_discrete(labels = c("Clearcut", "Seed tree", "Small patch", "Large patch")) +
  labs(#x = "Location\n\u2192 Increasing site-averaged annual heat-moisture index (AHM) \u2192",
    x = "Retention Treatment",
    y = "Carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)",
    fill = "Carbon Pool") +
  theme_MTPemm(base_size = 10) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
    #axis.text.x = element_text(size = 8),
    axis.title.y = ggtext::element_markdown()
  )

ggsave("recovery_avgLoc.jpeg", 
       height = 2000, width = 1600, unit = "px",
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon/recovery") # update path to real spot


## 3.2 Aboveground Pools (fine) ----------

#' For fine-scale pools: 
##' roots = 11, soil_min = 10, ff = 9, cwd = 8, sfwd = 7, bryoid = 6, herb = 5, 
##' shrub = 4, liveTree_lrg = 1, liveTree_sm = 2, dead_trees = 3

above_recovery <- 
  ggplot(deltaC_fine |>
           filter(pool_pos <= 8),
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
  
    scale_x_discrete(limits = rev) + 
    scale_fill_manual(
      values = c("#1B7F5A", "#CBFFBB", "#D55E00", "#8ECae6", "#F0E442", "#0072B2", "grey80", "grey29"),
      labels = c("Live trees (lrg)", "Live trees (sm)", "Dead trees", 
          "Shrubs", "Herbs", "Bryoids", "Woody debris (coarse)", "Woody debris (small - fine)")) +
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

## 3.3 Aboveground Pools (coarse) ----------

above_recovery <- 
  ggplot(deltaC |>
           filter(pool_pos <= 4),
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
  
  scale_x_discrete(limits = rev) + 
  
  scale_fill_manual(
    values = c("#1B7F5A", "#D55E00", "#8ECae6", "#654321"),
    labels = c("Live trees", "Dead trees", "Understory", "Debris")
    ) +
  labs(
    x = "Location<br><span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
    y = "Carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)",
    fill = "<span style='font-size:9pt;'>Aboveground</span><br>Carbon Pools") +
  theme_MTPemm(base_size = 12) +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.title.x = ggtext::element_markdown(),
    axis.title.y = ggtext::element_markdown(),
    legend.title = ggtext::element_markdown()
  ) + 
  facet_grid(~ treatment)

## 3.4 Belowground pools ----------

below_recovery <- 
  ggplot(deltaC_fine |>
           filter(pool_pos >= 9),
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
    
    scale_x_discrete(limits = rev) + 
    scale_fill_manual(
      values = c("grey29", "grey80", "#CBFFBB"),
      labels = c("Forest floor", "Mineral soil (to 15cm)", "Roots")) +
    labs(
      x = "Location<br><span style='font-size:9pt;'>Increasing site-averaged humidity \u2192</span>",
      y = "Carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)",
      fill = "<span style='font-size:9pt;'>Belowground</span><br>Carbon Pools") +
    theme_MTPemm(base_size = 12) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.title.x = ggtext::element_markdown(),
      axis.title.y = ggtext::element_markdown(),
      legend.title = ggtext::element_markdown()
    ) + 
    facet_grid(~ treatment)

## 3.6 Compound figure assembly ----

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

## 3.5 Individual pools ----

ggplot(deltaC_fine |>
         filter(c_pool %in% c("liveTree_lrg", "liveTree_sm")),
       aes(location, carbon, fill = c_pool)) +
  geom_col() +
  geom_hline(yintercept = 0) +
  labs(
    x = "Site humidity<br><span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
    y = "Live tree carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)") +
  scale_fill_manual(
    values = c("#1B7F5A", "#ABDF9B"),
    labels = c("Large trees (≥ 9cm DBH)", "Small trees (< 9cm DBH)")
    ) +
  #scale_y_continuous(transform = scales::transform_pseudo_log(sigma = 0.5)) +
  scale_x_discrete(
    breaks = c("VEN", "MK"),
    labels = c("36.5", "6.6")) +
  theme_MTPemm(base_size = 12) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.title.x = ggtext::element_markdown(),
    axis.title.y = ggtext::element_markdown()
  ) + 
  facet_grid(~ treatment)

ggsave("ff_recovery_reverseAxis.jpeg",
       path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon/recovery/recovery_by_pool")

ggplot(deltaC_fine |>
         filter(c_pool == "ff"),
       aes(fct_rev(location), carbon,
           fill = c_pool)) +
  geom_col() +
  geom_hline(yintercept = 0) +
  labs(
    x = "Site aridity<br><span style='font-size:9pt;'>Increasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
    y = "Forest floor carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)") +
  # scale_y_continuous(transform = scales::transform_pseudo_log(sigma = 0.5)) +
  scale_x_discrete(
    breaks = c("VEN", "MK"),
    labels = c("36.5", "6.6")) +
  scale_fill_manual(
    values = c("grey30"),
    labels = c("Forest floor")
  ) +
  theme_MTPemm(base_size = 12) +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    axis.text.x = element_text(size = 8),
    axis.title.x = ggtext::element_markdown(),
    axis.title.y = ggtext::element_markdown()
  ) + 
  facet_grid(~ treatment)

ggplot(deltaC_fine |>
                   filter(c_pool %in% c("shrub", "herb")),
               aes(location, carbon, fill = fct_rev(c_pool))) +
     geom_col() +
     geom_hline(yintercept = 0) +
     labs(
         x = "Site humidity<br><span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
         y = "Understory carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)") +
     scale_fill_manual(
         values = c("#E8915E", "#D55E00")#,
         #labels = c("Large trees (≥ 9cm DBH)", "Small trees (< 9cm DBH)")
           ) +
    # scale_y_continuous(transform = scales::transform_pseudo_log(sigma = 0.5)) +
     scale_x_discrete(
         breaks = c("VEN", "MK"),
         labels = c("36.5", "6.6")) +
     theme_MTPemm(base_size = 12) +
     theme(
         legend.position = "top",
         legend.title = element_blank(),
         axis.text.x = element_text(size = 8),
         axis.title.x = ggtext::element_markdown(),
         axis.title.y = ggtext::element_markdown()
       ) + 
     facet_grid(~ treatment)
