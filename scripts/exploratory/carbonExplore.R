
source("./scripts/carbonData.R")
source("./scripts/vegData.R")
source("./scripts/vegFigures.R")

# Irregularities  --------------------------------------------------------------

str(carbon)

unique(carbon$location) #good
unique(carbon$treatment)
unique(carbon$replicate)
unique(carbon$meas_seq)

## 1.1 Investigate AF replicate 3 ----------------------------------------------

filter(carbon,
       location == "AF", rep == 3, meas_seq == 2)

### Confirming that 'pre' was called 3-yr post incidentally and is distinct from the real 3-yr post data.

## 1.2 Look at which plots have how much data ----------------------------------

carbon %>%
  select(-c("soil_min_75", "soil_min_100")) %>%
  filter(if_any(everything(), ~ is.na(.)))

View(carbon %>%
       select(-c(soil_min_15,soil_min_35,soil_min_55,soil_min_75, soil_min_100)) %>%
       filter(if_any(everything(), ~ is.na(.))))

#write_csv(
  carbon %>%
    #select(-c("soil_min_15", "soil_min_35", "soil_min_55", "soil_min_75", "soil_min_100")) %>%
    filter(if_any(everything(), ~ is.na(.)))#,
 # "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/carbon/missing_C_data.csv"
 # )
  # Everything is looking pretty good <- matches veg data!


##### SOOME OF PETER HOPE IS MISSING 3 YEAR DATA ====

unique(filter(carbon, location == "PH")$meas_seq) # not all

### 1.2.1 Missing data overview ----

plot_grid <- 
    ggplot(carbon %>%
             mutate(treatment = fct_relevel(treatment, 
                                            "clearcut", "seed tree", "30% retention", "60% retention", "control")) %>%
             summarise(.by = c(location, treatment, NFI_id, meas_seq)), # Redundant step bc only 1 line of data per NFI_id/meas_seq instance here.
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

### 1.2.2 Mineral soil ----


## 1.3 NFI 2508005, 2507004, 2507005 site discrepancies ------------------------

carbon %>%
  filter(NFI_id == 2508005) # All are called as they should be.

## 1.4 NFI / treatment discrepancies  ------------------------------------------

unq_plts <- veg %>%
  summarise(NFI = n_distinct(NFI_id),
            .by = c("location", "meas_seq", "treatment")) 

#' I need to develop some code to hunt out when an NFI plot is associated with 
#' more than one treatment.
#' - [ ] Run the code on the veg data too?

carbon %>%
  select(location, treatment, rep, NFI_id, year) %>%
  group_by(NFI_id) %>%
  summarise(
    n_treatment = n_distinct(treatment),
    n_replicate = n_distinct(rep),
    n_location = n_distinct(location)
  ) %>%
  filter(n_treatment > 1 | n_replicate > 1 | n_location > 1)

#' NFI 2508009 and NFI 2508010 are both doubled up. The culprits!
#' Veg data is all good.
 
carbon %>%
  select(location, treatment, rep, NFI_id, year) %>%
  filter(NFI_id == 2508009 | NFI_id == 2508010)
# the treatments between these two plots switch in year three. 
# will just switch back in raw data.




## 1.5 MAJOR treatment/NFI misalignment  ------------------------------------------

### 1.5.1 PH live_tree bar graph ----

# Have a look at how the amount of live_trees does crazy shit in some of the plots.
write_csv(
  
  groupedC %>%
            filter(location == "PH") %>% 
            arrange(NFI_id, treatment, meas_seq) %>%
            mutate(year = as.factor(year)) %>%
            select(location, treatment, rep, NFI_id, year, AHM, live_trees) %>%
            pivot_wider(names_from = year,
                        names_prefix = "live_tree ",
                        values_from = live_trees)
  
  ,
          "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/carbon/PH_C_data.csv")

#' A point for live_tree at each year, with a line connecting them, this will 
#' show how most follow linear trends and a couple bounce around.
#' 
ggplot(data = figC %>% filter(location == "PH") %>% arrange(NFI_id, treatment, meas_seq),
       aes(x = meas_seq,
           y = live_trees,
           colour = treatment))+
  geom_point()+
  geom_line(aes(group = NFI_id)) +
  scale_colour_viridis_d(option = "cividis") +
  theme_bw()

#' I want to make a spreadsheet to compare what NFIs are called for a given treatment 
#' in the veg, carbon, and climateNFI dataframes, across each mesurement year, to see 
#' if it's all the same. Interestingly while PH is wrong, it's conserved across years.
left_join(
  select(veg, location, treatment, NFI_id),
  select(C, location, treatment, rep, NFI_id),
  by = c("location", "NFI_id"))



### 1.5.2 Other plots dataframe
#' Filter for sites where the live_tree carbon jumps erratically.

nfi_align <- groupedC %>%
  arrange(NFI_id, treatment, meas_seq) %>%
  mutate(year = fct_reorder(year, as.numeric(meas_seq)),
         year = as.factor(year)) %>%
  select(location, treatment, rep, NFI_id, year, AHM, ff) 
  
  # For export one can see the years side-by-side:
  #pivot_wider(names_from = year,
  #            names_prefix = "live_tree ",
  #            values_from = live_trees)

ggplot(data = nfi_align,
       aes(x = year,
           y = ff,
           colour = treatment))+
  geom_point()+
  geom_line(aes(group = NFI_id)) +
  scale_colour_viridis_d(option = "cividis") +
  theme_bw() +
  facet_grid(rep ~ location)

# 2. Exploratory figures -------------------------------------------------------

## 2.1 Create aggregated long data. ----
#' These figures require a long figC dataframe.


figC <- carbon %>%

  # Sum the reservoirs
  summarise(AHM = mean(AHM),
            roots = mean(liveRoot_lrg + liveRoot_sm + stumpRoot),
            soil_min = mean(soil_min_15 + soil_min_35 + soil_min_55),
            ff = mean(ff),
            debris = mean(cwd + swd + fwd),
            understory = mean(bryoid + herb + shrub_lrg + shrub_sm),
            live_trees = mean(liveTree_lrg + liveTree_sm),
            dead_trees = mean(stump + deadTree_sm + deadTree_lrg),
            .by = c("location", "treatment", "year", "meas_seq")) %>%
  pivot_longer(cols = roots:dead_trees,   # all your carbon columns
               names_to = "c_pool",
               values_to = "carbon") %>%
  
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


## 2.2 Carbon against location ----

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
      theme_classic(base_size = 12) +
      theme(
        legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = ggtext::element_markdown()
      ) + 
      facet_grid(~ year)

## 2.3 Carbon against treatment by location ----
    
    ggplot(figC %>%
             # Order sites by AHM
             mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                    year = fct_reorder(year, meas_seq)),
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
      facet_grid(location ~ year)

## 2.4 Carbon against treatment ----

c_v_treat <- 
    ggplot(figC %>%
             # Order sites by AHM
             mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                    year = fct_reorder(year, meas_seq)) %>%
             summarise(carbon = mean(carbon),
                       AHM = mean(AHM),
                       .by = c(treatment, year, meas_seq, c_pool, pool_pos)),
           aes(treatment,carbon,
               fill = c_pool)) +
      geom_col() +
      scale_fill_viridis_d(option = "cividis") +
      labs(x = "year retention",
           y = "Carbon (Mg/ha)",
           fill = "Carbon Pool") +
      theme_classic(base_size = 12) +
      theme(
        legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = ggtext::element_markdown()
      ) + 
      facet_grid( ~ year)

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
    ggplot(figC %>%
             # Order sites by AHM
             mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                    year = fct_reorder(year, meas_seq)) %>%
             summarise(carbon = mean(carbon),
                       AHM = mean(AHM),
                       .by = c(treatment, year, meas_seq, c_pool, pool_pos)),
           aes(x = 1, y = carbon, fill = c_pool)) +
      geom_bar(stat = "identity", width = 1, color = "white") +
      coord_polar(theta = "y") +
      facet_grid(treatment ~ year) +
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
loc_treat_pie <- 
    ggplot(figC %>%
             # Order sites by AHM
             mutate(c_pool = fct_reorder(c_pool, pool_pos, .desc = TRUE),
                    year = fct_reorder(year, meas_seq)) %>%
             summarise(carbon = mean(carbon),
                       AHM = mean(AHM),
                       .by = c(location, treatment, year, meas_seq, c_pool, pool_pos)) %>%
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




# 5. New Nov 2025 data from Jean -----------------------------------------------

#' line-by-line comparison with the previous data to see what has been fixed 
#' with the PH realignment.
#' 
#' 
## 5.1 carbonNov12 ------

carbonNov12 <- read_csv("/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/data/carbon/carbonNov12.csv") %>%
  mutate(
    year = case_when(
      # Give the meas_seq more descriptive names, and set a coresponding index.
      meas_seq == "pre" ~ "pre-logging",
      meas_seq == 1 ~ "1yr post",
      meas_seq == 3 ~ "3yr post",
      .default = str_to_lower(meas_seq)),
    meas_seq = as.factor(
      c("pre-logging" = 0,
        "1yr post" = 1,
        "3yr post" = 2)[year])) %>%
  
filter(
  !grepl("burn", treatment),
  !(meas_seq == 1 & treatment == "control"),
  !(location == "RF" & rep == 4)) %>%
  select(-c(soil_min_75, soil_min_100)) %>%
  mutate(
    soil_min_35 = case_when(meas_seq == 1 ~ NA, .default = soil_min_35),
    soil_min_55 = case_when(meas_seq == 1 ~ NA, .default = soil_min_55)
  ) %>%

mutate(
  # Set the appropriate columns as factors
  location = factor(location),
  treatment = factor(treatment, levels = c("clearcut", "seed tree", "30% retention", "60% retention", "control")),
  rep = factor(rep),
  meas_seq = as.factor(meas_seq),
  # Set the appropriate as numeric
  soil_min_15 = as.numeric(soil_min_15),
  soil_min_55 = as.numeric(soil_min_55),
  ff = as.numeric(ff)
) %>%
  
  left_join(climateNFI %>%
              select(c("NFI_id", "AHM")),
            by = "NFI_id") %>%
  mutate(
    # Add a relevel for the treatments and locations
    location = fct_reorder(location, AHM, .desc = TRUE),
    treatment = fct_relevel(treatment,
                            "clearcut", "seed tree", "30% retention", 
                            "60% retention", "control"),
    year = as.factor(fct_reorder(year, as.numeric(meas_seq))))


## 5.2 grouped data carbonNov12 -------

groupedC.Nov12 <- carbonNov12 %>%

  # Sum the reservoirs
  summarise(AHM = mean(AHM),
            roots = mean(sum(liveRoot_lrg, liveRoot_sm, stumpRoot, na.rm = TRUE)),
            soil_min = mean(sum(soil_min_15, soil_min_35, soil_min_55, na.rm = TRUE)),
            ff = mean(ff, na.rm = TRUE),
            debris = mean(sum(cwd, swd, fwd, na.rm = TRUE)),
            understory = mean(sum(bryoid, herb, shrub_lrg, shrub_sm, na.rm = TRUE)),
            live_trees = mean(sum(liveTree_lrg, liveTree_sm, na.rm = TRUE)),
            dead_trees = mean(sum(stump, deadTree_sm, deadTree_lrg, na.rm = TRUE)),
            .by = c("location", "treatment", "rep", "NFI_id", "year", "meas_seq")) 


# For export one can see the years side-by-side:
#pivot_wider(names_from = year,
#            names_prefix = "live_tree ",
#            values_from = live_trees)



## 5.3 overview live_tree figure
ggplot(data = groupedC,
       aes(x = year,
           y = ff,
           colour = treatment))+
  geom_point()+
  geom_line(aes(group = NFI_id)) +
  scale_colour_viridis_d(option = "cividis") +
  theme_bw() +
  facet_grid(rep ~ location)



waldo::compare(carbon, carbonNov12)


carbonNov12 %>% 
  filter((location == "PH" | location == "VEN"),
         ff >= 50) %>% 
  select(c(location, treatment, rep, NFI_id, meas_seq, ff))


## 5.3 Year-to-year changes in C data -----
# Large increases in ff (>30%) from pre-tmt to yr 1 in any treatment.

write_csv(
  
  carbonNov12 %>% 
    select(c(location, treatment, rep, NFI_id, meas_seq, ff)) %>%
    pivot_wider(names_from = meas_seq, 
                names_prefix = "ff_",
                values_from = ff) %>%
    mutate(ff02 = 1 - pmin(ff_0, ff_2) / pmax(ff_0, ff_2),
           ff01 = 1 - pmin(ff_0, ff_1) / pmax(ff_0, ff_1),
           ff12 = 1 - pmin(ff_1, ff_2) / pmax(ff_1, ff_2)) %>%
    filter(#treatment == "control",
      (ff02 >= 0.3 | ff01 >= 0.3 | ff12 >= 0.3)),
  
  file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/oddities/ff.csv"
)


# Any large increases or decreases in mineral soil over time (>50%) are possible but suspicious

write_csv(
  
  carbonNov12 %>% 
    summarise(minSoil = sum(soil_min_15, soil_min_35, soil_min_55),
              .by = c(location, treatment, rep, NFI_id, meas_seq)) %>%
    pivot_wider(names_from = meas_seq, 
                names_prefix = "minSoil_",
                values_from = minSoil) %>%
    mutate(minSoil02 = 1 - pmin(minSoil_2,minSoil_0) / pmax(minSoil_2,minSoil_0)) %>%
    filter(minSoil02 >= 0.5),
  
  file = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/oddities/minSoil.csv"
)


# 6. Double checking ff and mineral soil zeros and sig-figs -----------------------
 #' NFI 2502004 has 0 in ff, the only plot
 #' 
 #' 

## 6.1 Sig figs
View(
  filter(carbon, nchar(gsub("\\.|-", "", as.character(soil_min_15))) == 2)
)


# 7. Examining 30% trend in above.total glmm --------------------------------------------

#' The model trends up in 30% right at the end

ggplot(data = C,
       aes(x = AHM,
           y = above_total))+
  geom_smooth(aes(fill = year),
              colour = "grey80",
              alpha = 0.2)+
  geom_point(aes(colour = year,
                 shape = year,
                 group = NFI_id))+
  scale_colour_viridis_d(option = "cividis") +
  scale_fill_viridis_d(option = "cividis") +
  facet_grid(treatment ~ .,
             scales = "free_y") +
  labs(y = "Total Aboveground carbon",
       x = "AHM (increasing aridity ->)")+
  theme_bw() + 
  theme_MTPemm()

ggplot(data = groupedC %>%
  ungroup() %>%
  filter(treatment == "30% retention" & year != "pre-logging") %>%
  summarise(above_total = mean(above_total),
                               .by = c(AHM, location, treatment, year)),
  aes(x = AHM, y = above_total))+
  scale_colour_viridis_d(option = "cividis") +
  geom_point(aes(colour = location,
                 shape = year)) +
  labs(y = "Total Aboveground carbon",
       x = "AHM (increasing aridity ->)",
       tag = "30% retention")+
  theme_MTPemm()


boxplot((filter(C, treatment == "30% retention"))$above_total) # some outliers, one particularly high, but real.
hist((filter(C, treatment == "30% retention"))$above_total, breaks=60)
summary((filter(C, treatment == "30% retention"))$above_total) # no zeroes


# Examining aboveground without the huge tree at MK

above.total.outlier <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) 
                               #+ meas_seq 
                               + (1 | location/rep),
                               family = Gamma(link="log"),
                               dispformula = ~ treatment,
                               data = (filter(C, NFI_id != 2504001)))

AHM_treatment_figure(above.total.outlier, "(a)") + theme(aspect.ratio = 1) + interaction_slope_figure(above.total.outlier, "(d)") + theme(aspect.ratio = 0.3) + patchwork::plot_layout(ncol = 1) # export 1000x1600px



# 8. Recovery figures per-carbon pool
#' Written and run based on a current version of 01_carbonFigures. Code is copied here for redundancy.
#' 
#' 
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

for (i in unique(delta_carbon$c_pool)) {

  ggplot(delta_carbon |>
           filter(c_pool == i),
         aes(location, carbon,
             fill = c_pool)) +
  geom_col(colour = "#1B7F5A") +
  geom_hline(yintercept = 0) +
    labs(
      x = "Location<br><span style='font-size:9pt;'>Decreasing site-averaged annual heat-moisture index (AHM) \u2192</span>",
      y = "Carbon stock change (Mg ha<sup>-1</sup> yr<sup>-1</sup>)",
      tag = paste(i)) +
    theme_MTPemm(base_size = 12) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
      axis.title = ggtext::element_markdown()
    ) + 
    facet_grid(~ treatment)

  ggsave(paste0(i, "_recovery.jpeg"),
         path = "/Users/declantaylor/Documents/Work/MotherTree/MTP_CoreSites/figures/carbon/recovery_by_pool")
}
