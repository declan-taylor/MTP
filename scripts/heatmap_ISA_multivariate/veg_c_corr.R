library(corrplot)

# 0. Master recovery calculation-------------------------------------------------
#' These are the basic dfs from the figures 
veg_recovery <- 
  group_calcs |>
  ungroup() |>
  bind_rows(total_calcs |>
              mutate(vegGroup = "TOTAL")) %>%
  filter(meas_seq != 0, vegGroup != "GERMINANT", treatment != "control") |>
  left_join(veg |>
              mutate(yyyy = as.numeric(substr(date, 1, 4))) |>
              distinct(NFI_id, meas_seq, yyyy),
            by = c("NFI_id", "meas_seq"),
            relationship = "many-to-many") |>
  add_row(location = factor("NAR"), treatment = factor("seed tree"), retention = 0.1, NFI_id = 2502002, meas_seq = factor("1"), year = factor("1yr post"),
          vegGroup = factor(c("TOTAL", "BRYOID", "SHRUB", "HERB", "TREE")), total_pct = 0, richness = 0, shannon = 0, yyyy = 2019) |>
  rename(pct = total_pct) |>
  pivot_wider(names_from = vegGroup,
              values_from = c(shannon, richness, pct),
              names_glue = "{vegGroup}_{.value}",
              id_cols = c(location, treatment, retention, NFI_id, meas_seq, year, yyyy)) %>%
  replace(is.na(.), 0) |>  # All NAs are true 0s. This is what requires the pivoting, to expose missing 0s.
  reframe(
    across(c(yyyy:TOTAL_pct),
           ~ .[meas_seq == 2] - .[meas_seq == 1]),
    .by = c(location, treatment, NFI_id)) |>
  
  # annualize the carbon deltas
  mutate(across(HERB_shannon:TOTAL_pct,
                ~ . / yyyy)) |>
  select(-c(yyyy)) |>
  left_join(climateNFI %>%
              select(NFI_id, AHM),
            by = c("NFI_id")) |>
  mutate(location = fct_reorder(location, AHM, .desc = TRUE)) |>
  arrange(location, treatment)


carbon_recovery <- carbon |>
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
    liveTree = sum_or_na(liveTree_lrg, liveTree_sm),
    dead_trees   = sum_or_na(stump, deadTree_sm, deadTree_lrg),
    above_total = sum_or_na(deadTree_sm, deadTree_lrg, stump, liveTree_lrg, liveTree_sm, herb, shrub_sm, shrub_lrg, bryoid),
    below_total = sum_or_na(liveRoot_lrg, liveRoot_sm, stumpRoot, soil_min_15, ff, cwd, swd, fwd),
    totalC = sum_or_na(deadTree_sm, deadTree_lrg, stump, liveTree_lrg, liveTree_sm, herb, shrub_sm, shrub_lrg, bryoid, liveRoot_lrg, liveRoot_sm, stumpRoot, soil_min_15, ff, cwd, swd, fwd),
    .by = c(location, treatment, rep, NFI_id, year, meas_seq)
  ) |>
  
  # Add year
  left_join(
    veg |> mutate(yyyy = as.numeric(substr(date, 1, 4))) |> distinct(NFI_id, meas_seq, yyyy),
    by = c("NFI_id", "meas_seq")) |>
  
  # Paste in a value for the missing 2502002 in veg.  
  mutate(yyyy = case_when(NFI_id == 2502002 & meas_seq == 1 ~ 2019, .default = yyyy)) |>
  
  # Extract pre-logging data
  filter(meas_seq != 0, treatment != "control") |>
  ungroup() |>
  summarise(
    across(roots:yyyy, ~ .[meas_seq == 2] - .[meas_seq == 1]),
    .by = c(location, rep, treatment, NFI_id, AHM)
  ) |>
  mutate(across(roots:totalC, ~ . / yyyy),
         across(roots:totalC, ~replace_na(., 0))
  ) |>
  select(-yyyy)



# 0.1 Master data calculation -------------------------------------------------

master_raw <- left_join(
  group_calcs |>
    ungroup() |>
    bind_rows(total_calcs |>
                mutate(vegGroup = "TOTAL")) %>%
    filter(meas_seq != 0, vegGroup != "GERMINANT", treatment != "control") |>
    pivot_wider(names_from = vegGroup,
                values_from = c(total_pct, richness, shannon),
                names_glue = "{vegGroup}_{.value}",
                id_cols = c(location, treatment, retention, NFI_id, meas_seq, year)),
  carbon |>
    summarise(
      retention = retention, canopy = canopy, AHM = AHM,
      roots      = sum_or_na(liveRoot_lrg, liveRoot_sm, stumpRoot),
      soil_min   = soil_min_15,
      ff         = ff,
      cwd        = cwd,
      sfwd       = sum_or_na(swd, fwd),
      C_bryoid     = bryoid,
      C_herb       = herb,
      C_shrub      = sum_or_na(shrub_lrg, shrub_sm),
      liveTree_lrg = liveTree_lrg,
      liveTree_sm  = liveTree_sm,
      liveTree = sum_or_na(liveTree_lrg, liveTree_sm),
      dead_trees   = sum_or_na(stump, deadTree_sm, deadTree_lrg),
      C_above_total = sum_or_na(deadTree_sm, deadTree_lrg, stump, liveTree_lrg, liveTree_sm, herb, shrub_sm, shrub_lrg, bryoid),
      C_below_total = sum_or_na(liveRoot_lrg, liveRoot_sm, stumpRoot, soil_min_15, ff, cwd, swd, fwd),
      totalC = sum_or_na(deadTree_sm, deadTree_lrg, stump, liveTree_lrg, liveTree_sm, herb, shrub_sm, shrub_lrg, bryoid, liveRoot_lrg, liveRoot_sm, stumpRoot, soil_min_15, ff, cwd, swd, fwd),
      .by = c(location, treatment, rep, NFI_id, year, meas_seq)
    ) |>
    filter(meas_seq != 0, treatment != "control"),
  by = c("location", "treatment", "retention", "NFI_id", "meas_seq", "year")) |>
    mutate(NFI_seq = paste0(NFI_id, "_", meas_seq))

# General correlation ----


gen_cor <- 
  left_join(
    veg_recovery, carbon_recovery,
    by = c("location", "treatment", "NFI_id", "AHM")
  ) %>%
  select(-c(location, treatment, AHM, rep)) |>
  column_to_rownames("NFI_id")


# Trees   ---------------------------------------------------------
## H3 ----
#' The magnitude of aboveground carbon recovery will increase with the diversity 
#' and richness of the overstory trees.

tree_cor <- 
  left_join(
    veg_recovery, carbon_recovery,
    by = c("location", "treatment", "NFI_id", "AHM")
  ) %>%
  select(c(NFI_id,
           `Tree diversity` = TREE_shannon, 
           `Tree richness` = TREE_richness, 
           `Tree pct-cover` = TREE_pct, 
           `Live tree C` = liveTree,
           `Dead tree C` = dead_trees,
           `Total aboveground C` = above_total)) |>
  column_to_rownames("NFI_id")


tree_cor_raw <- master_raw %>%
  drop_na() |>
  select(c(NFI_seq,
           `Tree diversity` = TREE_shannon, 
           `Tree richness` = TREE_richness, 
           `Tree pct-cover` = TREE_total_pct, 
           `Live tree C` = liveTree,
           `Dead tree C` = dead_trees,
           `Total aboveground C` = C_above_total)) |>
  column_to_rownames("NFI_seq")


cor_stat <- cor.mtest(tree_cor_raw, method = "spearman", conf.level = 0.95)

corrplot(cor(tree_cor_raw, method = "spearman"),
         p.mat = cor_stat$p, 
         method = 'circle', 
         type = 'lower', 
         #addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=45,
         insig='blank',
         #order = 'AOE', 
         diag = FALSE)$corrPos -> p1

text(p1$x, p1$y, round(p1$corr, 2))


# Forest floor  ----------------------------------------------------
## H4 ----
#' Understory plants and ff:
#' The magnitude of belowground (forest floor) carbon recovery will increase 
#' with diversity, richness and abundance of the understory plant community.

ff_cor <- 
  left_join(
  veg_recovery, carbon_recovery,
  by = c("location", "treatment", "NFI_id", "AHM")
) %>%
  select(c(NFI_id,
           `Shrub diversity` = SHRUB_shannon, 
           `Herb diversity` = HERB_shannon, 
           `Bryoid diversity` = BRYOID_shannon,
           `Shrub richness` = SHRUB_richness, 
           `Herb richness` = HERB_richness, 
           `Bryoid richness` = BRYOID_richness,
           `Shrub pct-cover` = SHRUB_pct, 
           `Herb pct-cover` = HERB_pct, 
           `Bryoid pct-cover` = BRYOID_pct,
           `Forest floor carbon` = ff,
           `Belowground C` = below_total)) |>
  column_to_rownames("NFI_id")

cor_stat <- cor.mtest(ff_cor, method = "spearman", conf.level = 0.95)

corrplot(cor(ff_cor, method = "spearman"),
         p.mat = cor_stat$p, 
         method = 'circle', 
         type = 'lower', 
         #addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=45,
         insig='blank',
         #order = 'AOE', 
         diag = FALSE)$corrPos -> p1

text(p1$x, p1$y, round(p1$corr, 2))


## H4 Raw data-----

ff_cor_raw <- master_raw %>%
  drop_na() %>%
  select(`Shrub diversity` = SHRUB_shannon, 
         `Herb diversity` = HERB_shannon, 
         `Bryoid diversity` = BRYOID_shannon,
         `Shrub richness` = SHRUB_richness, 
         `Herb richness` = HERB_richness, 
         `Bryoid richness` = BRYOID_richness,
         `Shrub pct-cover` = SHRUB_total_pct, 
         `Herb pct-cover` = HERB_total_pct, 
         `Bryoid pct-cover` = BRYOID_total_pct,
         `Forest floor carbon` = ff,
         `Belowground C` = C_below_total,
         NFI_seq) |>
  column_to_rownames("NFI_seq")

cor_stat <- cor.mtest(ff_cor_raw, method = "spearman", conf.level = 0.95)

corrplot(cor(ff_cor_raw, method = "spearman"),
         p.mat = cor_stat$p, 
         method = 'circle', 
         type = 'lower', 
         #addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=45,
         insig='blank',
         #order = 'AOE', 
         diag = FALSE)$corrPos -> p1

text(p1$x, p1$y, round(p1$corr, 2))


## H6 ----
#' Individual species and ff:
#' Woody (tree or shrub) species will contribute more to forest floor carbon 
#' recovery than herbaceous or moss species.

ff_cor <- 
  left_join(
    veg_recovery, carbon_recovery,
    by = c("location", "treatment", "NFI_id", "AHM")
  ) %>%
  select(c(NFI_id,
           `Tree pct-cover` = TREE_pct, 
           `Shrub pct-cover` = SHRUB_pct, 
           `Herb pct-cover` = HERB_pct, 
           `Bryoid pct-cover` = BRYOID_pct,
          `CWD carbon` = cwd, 
          `S+F WD carbon` = sfwd, 
          `Forest floor carbon` = ff)) |>
  column_to_rownames("NFI_id")

cor_stat <- cor.mtest(ff_cor, method = "spearman", conf.level = 0.95)

corrplot(cor(ff_cor, method = "spearman"),
         p.mat = cor_stat$p, 
         method = 'circle', 
         type = 'lower', 
         #addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=45,
         insig='blank',
         #order = 'AOE', 
         diag = FALSE)$corrPos -> p1

text(p1$x, p1$y, round(p1$corr, 2))






# Totals   -----------------------------------------------------------
## H5 ----
#' The magnitude of total ecosystem carbon recovery will increase with diversity 
#' and richness of the total plant community.

total_cor <- 
  left_join(
    veg_recovery, carbon_recovery,
    by = c("location", "treatment", "NFI_id", "AHM")
  ) %>%
  select(c(NFI_id,
           `Diversity` = TOTAL_shannon, 
           `Richness` = TOTAL_richness, 
           `Plant abundance` = TOTAL_pct,
           `Total aboveground C` = above_total,
           `Total belowground C` = below_total,
           `Total ecosystem C` = totalC)) |>
  column_to_rownames("NFI_id")


total_cor_raw <- master_raw %>%
  drop_na() |>
  select(c(NFI_seq,
           `Diversity` = TOTAL_shannon, 
           `Richness` = TOTAL_richness, 
           `Plant abundance` = TOTAL_total_pct,
           `Total aboveground C` = C_above_total,
           `Total belowground C` = C_below_total,
           `Total ecosystem C` = totalC)) |>
  column_to_rownames("NFI_seq")


cor_stat <- cor.mtest(total_cor_raw, method = "spearman", conf.level = 0.95)

corrplot(cor(total_cor_raw, method = "spearman"),
         p.mat = cor_stat$p, 
         method = 'circle', 
         type = 'lower', 
         #addCoef.col = "black", # Add coefficient of correlation
         tl.col="black", tl.srt=45,
         insig='blank',
         #order = 'AOE', 
         diag = FALSE)$corrPos -> p1

text(p1$x, p1$y, round(p1$corr, 2))
