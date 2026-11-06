#' Code to create the models (glmmTMB) and examine their outputs (emmeans).
#' Full model statement (all are based off):
#'    total ~ year * treatment * scale(AHM) + scale(pre_total) + (1|location/rep/NFI_id)
  
# 1. Setup ---------------------------------------------------------------------

# library(gt) # Not reqiured unless building model tables
library(glmmTMB)
library(DHARMa)
library(emmeans)

##  1.1 Load and prep data ----
# Separate the pre-treatment values to their own-columns.

source(here("scripts/analysis/03_carbonData.R"))

C <- left_join(
  
  # Post-logging data
  filter(groupedC, meas_seq != 0),
  
  # Pre-logging data
  groupedC |>
    filter(meas_seq == 0) |>
    rename_with(~ paste0("pre_", .x), roots:total) |> # Add a "pre-" prefix to each of the response variables
    select(-c(meas_seq, year, canopy)), # Drop redundant ID columns
  by = c("location", "rep", "treatment", "retention", "NFI_id", "AHM")
  ) |>
  ungroup() |>
  dplyr::filter(treatment != "control") # remove control as model frames will be incomplete

# rm(group_calcs, shannon, richness, pre_logging, total_calcs, veg_long, NAR.2502002, climateNFI) # none really needed

#  ——————————————---------------------------------------------------------------
# 2. Carbon tables  -----------------------------------------------------------

# Setup to build tables (below)
modTotalTable <- function(tabl, C_pool){  
  tabl |>
    # change treatment names
    mutate(treatment = gsub(" ", "_", treatment),
           year = gsub("pre-logging", "pre", year),
           year = gsub("1yr post", "1yr", year),
           year = gsub("3yr post", "3yr", year)) |>
    
    # wider so treatments are horizontal
    pivot_wider(names_from = c(year, treatment),
                values_from = C,
                id_cols = c(location)) |>
    
    # name the carbon pool
    mutate(c_pool = C_pool) |>
    select(c_pool, location, pre_clearcut, `1yr_clearcut`, `3yr_clearcut`, 
           pre_seed_tree, `1yr_seed_tree`, `3yr_seed_tree`, 
           `pre_30%_retention`, `1yr_30%_retention`, `3yr_30%_retention`, 
           `pre_60%_retention`, `1yr_60%_retention`, `3yr_60%_retention`, 
           pre_control, `3yr_control`) |>
    arrange(c_pool, location) |> 
    gt(rowname_col = NA)
}

modCompTable <- function(tabl){  
  tabl |>
    # change treatment names
    mutate(treatment = gsub(" ", "_", treatment),
           year = gsub("pre-logging", "pre", year),
           year = gsub("1yr post", "1yr", year),
           year = gsub("3yr post", "3yr", year)) |>
    
    # wider so treatments are horizontal
    pivot_wider(names_from = c(year, treatment),
                values_from = C,
                id_cols = c(location, c_pool)) |>
    
    select(c_pool, location, pre_clearcut, `1yr_clearcut`, `3yr_clearcut`, 
           pre_seed_tree, `1yr_seed_tree`, `3yr_seed_tree`, 
           `pre_30%_retention`, `1yr_30%_retention`, `3yr_30%_retention`, 
           `pre_60%_retention`, `1yr_60%_retention`, `3yr_60%_retention`, 
           pre_control, `3yr_control`) |>
    arrange(c_pool, location) |> 
    gt(rowname_col = NA)
}

## 2.1 total table ----

totalC_table <- 
  
  # Make the dataframe
  carbon |>
  
  # sum C reservoirs and average across replicates
  summarise(C = mean(
    rowSums(across(liveRoot_lrg:deadTree_sm), na.rm = TRUE)),
    .by = c(location, treatment, year, meas_seq)) |>
  modTotalTable("Total C")

gtsave(totalC_table, "totalC_table.html", path = "./tables")

## 2.2 above ground and component tables ----

above_table <- 
  carbon |>
  summarise(C = mean(
    rowSums(across(cwd:deadTree_sm), na.rm = TRUE)),
    .by = c(location, treatment, year, meas_seq)) |>
  modTotalTable("Aboveground")

gtsave(above_table, "aboveground_table.html", path = "./tables")

# I have finished creating a table of deltas, but have yet to bring them into the main table.
#aboveComp_table <- 
 View( carbon |>
  # sum C reservoirs and average across replicates
  summarise(
    cwd        = mean(cwd, na.rm = TRUE),
    sm_debris  = mean(sum_or_na(swd, fwd)),
    understory = mean(sum_or_na(bryoid, herb, shrub_lrg, shrub_sm)),
    live_trees = mean(sum_or_na(liveTree_lrg, liveTree_sm)),
    dead_trees = mean(sum_or_na(stump, deadTree_sm, deadTree_lrg)),
    .by = c(location, treatment, year, yyyy)
  ) |>
    left_join(carbon |>
                
                # Add years
                left_join(veg |>
                            mutate(yyyy = as.numeric(substr(date, 1, 4))) |>
                            distinct(NFI_id, meas_seq, yyyy),
                          by = c("NFI_id", "meas_seq")) |>
                # Paste in a value for the missing 2502002 in veg.  
                mutate(yyyy = case_when(NFI_id == 2502002 & meas_seq == 1 ~ 2019,
                                        .default = yyyy)) |>
                # Pull out the pre-logging data
                filter(year != "pre-logging" & treatment != "control") |>
                filter(NFI_id != 2504001) |>
                
                # sum C reservoirs and average across replicates
                summarise(
                  cwd        = mean(cwd, na.rm = TRUE),
                  sm_debris  = mean(sum_or_na(swd, fwd)),
                  understory = mean(sum_or_na(bryoid, herb, shrub_lrg, shrub_sm)),
                  live_trees = mean(sum_or_na(liveTree_lrg, liveTree_sm)),
                  dead_trees = mean(sum_or_na(stump, deadTree_sm, deadTree_lrg)),
                  .by = c(location, treatment, year, meas_seq, yyyy)) |>
                
                ungroup() |>
                
                # subtract 3 (or 4)y-after by 1y-post.
                summarise(
                  across(yyyy:dead_trees,
                         ~ .[meas_seq == 2] - .[meas_seq == 1]),
                  .by = c(location, treatment))|>
                
                # annualize the carbon deltas
                mutate(across(cwd:dead_trees,
                              ~ . / yyyy)) |>
                select(-c(yyyy)) |> 
                rename_with(~ paste0("delta_", .x), cwd:dead_trees)
                ) |>
  pivot_longer(
    cols = c(cwd:dead_trees),
    names_to = "c_pool",
    values_to = "C"
  ) |>
    mutate(treatment = gsub(" ", "_", treatment),
           year = gsub("pre-logging", "pre", year),
           year = gsub("1yr post", "1yr", year),
           year = gsub("3yr post", "3yr", year)) |>
    
    # wider so treatments are horizontal
    pivot_wider(names_from = c(year, yyyy, treatment),
                values_from = C,
                id_cols = c(location, c_pool)) |>
    
    select(c_pool, location, pre_clearcut, `1yr_clearcut`, `3yr_clearcut`, 
           pre_seed_tree, `1yr_seed_tree`, `3yr_seed_tree`, 
           `pre_30%_retention`, `1yr_30%_retention`, `3yr_30%_retention`, 
           `pre_60%_retention`, `1yr_60%_retention`, `3yr_60%_retention`, 
           pre_control, `3yr_control`) |>
    arrange(c_pool, location))
  #modCompTable()

gtsave(aboveComp_table, "aboveground_components_table.html", path = "./tables")

## 2.3 below ground and component tables ----

below_table <- 
  carbon |>
  summarise(C = mean(
    rowSums(across(liveRoot_lrg:ff), na.rm = TRUE)),
    .by = c(location, treatment, year, meas_seq)) |>
  modTotalTable("Belowground")

gtsave(below_table, "belowground_table.html", path = "./tables")


belowComp_table <- 
  carbon |>
  # sum C reservoirs and average across replicates
  summarise(
    roots = mean(rowSums(across(c(liveRoot_lrg, liveRoot_sm, stumpRoot)), na.rm = TRUE)),
    soil_min = mean(soil_min_15), na.rm = TRUE)),
    ff = mean(ff, na.rm = TRUE),
    .by = c(location, treatment, year)
  ) |>
  pivot_longer(
    cols = c(roots:ff),
    names_to = "c_pool",
    values_to = "C"
  ) |>
  modCompTable()

gtsave(belowComp_table, "belowground_components_table.html", path = "./tables")


#  ——————————————————-----------------------------------------------------------
# 3. Tri-interaction carbon models ---------------------------------------------

## 3.1 Total Carbon -------------------------------------------------------------

### 3.1.1 visualization ----
boxplot(C$total) # some outliers, one particularly high, but real, matches across years.

hist(C$total, breaks=30) # strong right skew
summary(C$total) # no 0s! min = 18.6

explore_variables(C, "total", c("AHM","canopy", "retention", "pre_total", "roots", "ff", "dead_trees", "understory", "debris"))
# Lowers with AHM, increases with retention slightly, no discernible canopy trend.

ggplot(aes(x = AHM,
           y = total,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # similar AHM/C slope between years.

car::vif(lm(total ~ scale(AHM) * treatment + pre_total, data = C), type = 'predictor') # nothing > 2.1

### 3.1.2 candidate models -----------------------------------------------------

# Gamma, pretty good shape match?
m.Gam <- glmmTMB(total ~ year * treatment * scale(AHM) + scale(pre_total) + 
                   (1|location),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

# log-normalized gaussian to address right-skew 
m.logN <- glmmTMB(total ~  year * treatment * scale(AHM) + scale(pre_total) +
                    (1 | location),
                  data = C,
                  family = lognormal(link = "log"),
                  REML = FALSE)
# non-log normalized for comparison
m.N <- glmmTMB(total ~  year * treatment * scale(AHM) + scale(pre_total) +
                 (1 | location/rep/NFI_id),
               data = C,
               family = gaussian(),
               REML = FALSE)

# Tweedie, just spinning it's wheels / timing out.
# m.twee <- glmmTMB(total ~  year * treatment * scale(AHM) + scale(pre_total) + 
#                    (1 | location/rep/NFI_id),
#                  family = tweedie(),
#                  data = C,
#                  REML = FALSE)

### 3.1.3 validation ----
# m.logN, m.N, m.Gam, m.twee

performance::check_collinearity(m.logN, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # logN looks the best, the other two are outlier-affected.

sim.Gam <- simulateResiduals(m.Gam.split)
sim.N <- simulateResiduals(m.N)
sim.logN <- simulateResiduals(m.logN)
sim.twee <- simulateResiduals(m.twee)

plot(sim.Gam) # mGam the best

performance::check_singularity(m.Gam) # gotta drop rep, fixes problem
testCategorical(sim.logN, catPred = m.logN$frame$treatment) # logN fails
testDispersion(sim.logN) # 
testOutliers(sim.Gam) # Gam & logN are the best

# Go with gamma, also lowest AIC

total <- glmmTMB(total ~ year * treatment * scale(AHM) + scale(pre_total) + 
                   (1|location/NFI_id),
                 family = Gamma(link="log"),
                 data = C)

### 3.1.4 total carbon analysis ----

summary(total) # dropping rep, that variation is absorbed into NFI_id

emtrends(total, pairwise ~ treatment | year, var = "AHM")


emmip(total, treatment ~ AHM | year,
      cov.reduce = range) # whether seed tree or 30

pairs(emmeans(total, ~ year * treatment * AHM), 
      simple = "year")

emmeans(total.shannon ~ year * treatment,
        type = "response")

emmeans(total.shannon, pairwise ~ treatment * year,
        type = "response")


## 3.2 Aboveground total  -------------------------------------------------------------

### 3.2.1 visualization ----
boxplot(C$above_total) # some outliers, one particularly high, but real.
hist(C$above_total, breaks=30) # very right skewed, big outlier
summary(C$above_total) #no-zeroes

explore_variables(C, "above_total", c("AHM","canopy", "retention", "pre_above_total", "live_trees", "ff", "dead_trees", "understory", "debris"))
# Likely in large part driven by the live trees.

ggplot(aes(x = AHM,
           y = above_total,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # meas_seqs have different signs of slopes!

performance::check_collinearity(lm(above_total ~ scale(AHM) * treatment + pre_above_total, data = C), type = 'predictor') # nothing > 2.

### 3.2.2 candidate models -----------------------------------------------------
 
m.Gam <- glmmTMB(above_total ~ year * treatment * scale(AHM) + scale(pre_above_total) + (1|location/rep/NFI_id),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

# Log normal (gaussian w log-link)
C$above_total_shift <- C$above_total + 0.001

m.logN <- glmmTMB(above_total ~ year * treatment * scale(AHM) + scale(pre_above_total) + (1|location/rep/NFI_id),
                  family = gaussian(link="log"),
                  data = C,
                  REML = FALSE)

# Log N but different and probably better
m.logN.2 <- glmmTMB(above_total ~ year * treatment * scale(AHM) + scale(pre_above_total) + (1|location/rep/NFI_id),
                  family = lognormal(),
                  data = C,
                  REML = FALSE)


# Tweedie
m.twee <- glmmTMB(above_total ~ year * treatment * scale(AHM) + scale(pre_above_total) + (1 | location),
                  family = tweedie(link="log"),
                  data = C,
                  REML = FALSE) # not converging with the meas_seq interaction term

### 3.2.3 validation ----
#m.twee, m.logN, m.Gam

performance::check_collinearity(m.twee, interaction = FALSE)

hist(resid(m.Gam), breaks = 30, main = "Residual Distribution", col = "lightblue") # Gam is most centred

sim.Gam <- simulateResiduals(m.Gam)
sim.logN <- simulateResiduals(m.logN)
sim.logN.2 <- simulateResiduals(m.logN.2)

plot(sim.Gam) # logN2 better than logN; Gam best

testCategorical(sim.Gam, catPred = m.Gam$frame$treatment) # significant levene test but residual qqplot looks great. ignoring.
tapply(residuals(sim.Gam, type = "response"), m.Gam$frame$treatment, sd) 

testDispersion(sim.Gam)
testOutliers(sim.Gam)

# Gam also wins AIC

above.total <-  glmmTMB(above_total ~ year * treatment * scale(AHM) + scale(pre_above_total) + (1|location:rep) + (1 | location:rep:NFI_id),
                        family = Gamma(link="log"),
                        data = C,
                        REML = FALSE)

summary(above.total)
# reducing random effect structure to location:rep as all the variance is captured there.

### 3.2.4 above_total analysis ----

# Marginal means averaged over distribution of AHM
print(emmeans(above.total, ~ year * treatment,
                   type = "response"))

print(pairs(emmeans(above.total, ~ treatment,
                         type = "response")))


## 3.3 Live Trees  -------------------------------------------------------------

### 3.3.1 visualization ----
boxplot(C$live_trees) 
hist(C$live_trees, breaks=30) # very zero inflated
ggplot(C, aes(x = live_trees)) + 
  geom_density() + 
  theme_classic() # response variable is slightly left skewed & bimodal

summary(C$live_trees) # includes lots of 0s

explore_variables(C, "live_trees", c("AHM","canopy", "retention", "pre_live_trees", "roots", "ff", "dead_trees", "understory", "debris"))
# Neutral about canopy cover, totally whacked out by dead trees
# Raises some flags about outliers in dead trees and roots.

ggplot(aes(x = AHM,
           y = live_trees,
           colour = treatment,
           group = treatment),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # AHM slopes variable by year, treatment

# Colinearity
# If you have categorical predictions, you will get generalized VIFs (GVIFs).
performance::check_collinearity(lm(live_trees ~ scale(AHM) * treatment + pre_live_trees, data = C), type = 'predictor') # nothing >= 5.

### 3.3.2 candidate models -----------------------------------------------------
# live trees model. distr: zi-gamma, inv gaussian, tweedie, skew normal? 

m.ziG <- glmmTMB(live_trees ~ year * treatment * scale(AHM) + scale(pre_live_trees) + (1|location/rep/NFI_id),
                 data = C,
                 family = ziGamma(link = "inverse"),
                 ziformula = ~ 1,
                 REML = FALSE) # Error in fitTMB(TMBStruc) : negative log-likelihood is NaN at starting parameter values

m.twee <- glmmTMB(live_trees ~ year * treatment * scale(AHM) + scale(pre_live_trees) + (1|location/rep/NFI_id),
                  family = tweedie(link="log"),
                  dispformula = ~ treatment,
                  data = C,
                  REML = FALSE)

# Could add any positive value for log transformation of live_trees, some suggest
# half of minimum positive value.
min(C$live_trees[C$live_trees > 0], na.rm = TRUE) # 0.001081104
# 0.001081104 / 2 = 0.000540552

m.logN <- glmmTMB(live_trees ~ year * treatment * scale(AHM) + scale(pre_live_trees) + (1|location/rep/NFI_id),
                  family = lognormal(),
                  ziformula = ~ 1,
                  data = C, REML = FALSE) # convergence issues

### 3.3.3 validation ----

performance::check_collinearity(m.twee, interaction = TRUE)

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee lookin way more normal

sim.twee <- simulateResiduals(m.twee) # combined adjusted quantile significant; dispersion is ALMOST significant, esp at the low end. Dispformla fixes this.
sim.logN <- simulateResiduals(m.logN) # far worse

plot(sim.twee)

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # homog of var significant at 60%. Adding disp formula.
tapply(residuals(sim.twee, type = "response"), m.twee$frame$treatment, sd) #heteroskedasticity is fairly large.
# emtrends are robust to the dispformula vs log(AHM) modelling decision.
plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`) # fine when no dispformula; bad when disp formula applied.
plotResiduals(sim.twee, m.twee$frame$`scale(pre_debris)`) # good
plotResiduals(sim.twee, m.twee$frame$`year`) # good

testDispersion(sim.twee) # underdispersed
testOutliers(sim.twee)


live.trees <- glmmTMB(live_trees ~ year * treatment * scale(AHM) + scale(pre_live_trees) + (1|location:rep) + (1 | location:rep:NFI_id),
                      #dispformula = ~ treatment, # REQUIRED
                      family = tweedie(link="log"),
                      data = C)

### 3.3.4 model analysis ----

summary(live.trees) # retatining full random effect structure.

# AHM 
emmip(live.trees, year ~ AHM | treatment, cov.reduce = range) # virtually no difference between years, noticible differences between treatments
emtrends(live.trees, ~ treatment, var = "AHM")


## 3.4 Dead Trees -------------------------------------------------------------

### 3.4.1 visualization ----
boxplot(C$dead_trees) # The MK outlier is totally flattening the boxplot

hist(C$dead_trees, breaks=30) # extremely zero inflated with a monster outlier
summary(C$dead_trees) #   Zeros included

explore_variables(C, "dead_trees", c("AHM","canopy", "retention", "pre_dead_trees", "roots", "ff", "live_trees", "understory", "debris"))
# The outlier is totally dominating every other relationship. Though not necessarily the trend lines

ggplot(aes(x = AHM,
           y = dead_trees,
           colour = treatment,
           group = treatment),
       data = filter(C, 
                     #treatment == "30% retention", 
                     NFI_id != 2504001)) +
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) +
  scale_colour_viridis_d(option = "cividis")
# meas_seq split: year 2 decreases slightly, year 1 increases slightly. 
# meas_seq == 1 increases with AHM when outlier is removed, decreases when it is not.
# without outlier, 30 and 60 increase with AHM, seed tree and clearcut decrease.

car::vif(lm(dead_trees ~ scale(AHM) * treatment + pre_dead_trees, data = C), type = 'predictor') # nothing > 2.1

### 3.4.2 candidate models -----------------------------------------------------

m.ziG <- glmmTMB(dead_trees ~ year * treatment * scale(AHM) + scale(pre_dead_trees) + (1|location/rep/NFI_id),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.logN <- glmmTMB(dead_trees ~ year * treatment * scale(AHM) + scale(pre_dead_trees) + (1|location/rep/NFI_id),
                  data = C,
                  family = lognormal(link = "log"),
                  ziformula = ~ 1,
                  REML = FALSE)

m.twee <- glmmTMB(dead_trees ~ year * treatment * scale(AHM) + scale(pre_dead_trees) + (1|location/rep/NFI_id),
                  family = tweedie(link = "log"),
                  dispformula = ~ treatment,
                  data = C,
                  REML = FALSE)

### 3.4.3 validation ----
# m.logN, m.ziG, m.twee

# linear residuals examination:
hist(resid(m.ziG), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee is underdispersed, logN right skewed.

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)
sim.logN <- simulateResiduals(m.logN)

plot(sim.twee) # ziG and logN

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # twee: w/in group deviations significant| logN: fails both | ziG: homog of variance
tapply(residuals(sim.twee, type = "response"), m.twee$frame$treatment, sd) #heteroskedasticity is fairly large.

testDispersion(sim.logN) # all bad but fine
testOutliers(sim.ziG) # twee perfect, ziG good

dead.trees <- glmmTMB(dead_trees ~ year * treatment * scale(AHM) + scale(pre_dead_trees) + (1|location:rep:NFI_id),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C)

# Go with ziG, it is the best, comparable AIC with twee.

### 3.4.4 EMMs ----
summary(dead.trees) # variance is captured in the finest scale of random effects.

print(emmeans(dead.trees, ~ year * treatment,
                   type = "response"))

print(pairs(emmeans(dead.trees, ~ treatment,
                         type = "response")))



## 3.5 Understory --------------------------------------------------------------

### 3.5.1 visualization ----
boxplot(C$understory) 
hist(C$understory, breaks=30)
summary(C$understory) # zeros present (5)

explore_variables(C, "understory", c("AHM","canopy", "retention", "pre_understory", "roots", "ff", "live_trees", "dead_trees", "debris"))
# Lowers with canopy cover slightly, roots, debris.

ggplot(aes(x = AHM,
           y = understory,
           colour = treatment,
           group = treatment),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # carbon incrases with aridity in year 1, in 60 and 30

car::vif(lm(understory ~ scale(AHM) * treatment + pre_understory, data = C), type = 'predictor') # nothing > 1.1

### 3.5.2 candidate models -----------------------------------------------------

m.ziG <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) + (1|location/rep/NFI_id),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) + (1|location/rep/NFI_id),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)

m.logN <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) + (1|location/rep/NFI_id),
                  family = lognormal(),
                  ziformula = ~ 1,
                  data = C,
                  REML = FALSE)

### 3.5.3 validation ----
# m.twee, m.ziG, m.logN

performance::check_collinearity(m.twee, interaction = TRUE) # reasonable for interaction terms

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee looks better than ziG

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)
sim.logN <- simulateResiduals(m.logN)

plot(sim.twee) # logN best qqplot, twee best quantile deviations

testCategorical(sim.logN, catPred = m.logN$frame$treatment)
testDispersion(sim.logN) # twee the best, ziG the worst
testOutliers(sim.ziG) #ziG the best

plotResiduals(sim.ziG, C$AHM) # ziG is the best here
plotResiduals(sim.ziG, fitted(m.ziG)) #twee looks better
# issues on both residual examinations for the logN model.
# splines on AHM don't meaningfully fix the problem. coefficients appear robust.
# twee best AIC.

understory <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) + (1|location/rep/NFI_id),
                  family = tweedie(link = "log"),
                  data = C)


### 3.5.4 EMMs ----

summary(understory)

print(emmeans(understory, ~ year * treatment,
                   type = "response"))

print(pairs(emmeans(understory, ~ treatment,
                         type = "response")))


## 3.6 Debris --------------------------------------------------------------

### 3.6.1 visualization ----
boxplot(C$debris) 

hist(C$debris, breaks=30) # big tail / right skewed
summary(C$debris) # no zeros!!!

explore_variables(C, "debris", c("AHM","canopy", "retention", "pre_debris", "roots", "ff", "live_trees", "dead_trees", "understory"))
# Increases with canopy cover slightly and decreases with ahm slightly. little discernable.

ggplot(aes(x = AHM,
           y = debris,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # all treatments decrease with AHM, especially in 1y-post.

car::vif(lm(debris ~ scale(AHM) * treatment + pre_debris, data = C), type = 'predictor') # nothing > 1.1

### 3.6.2 candidate models -----------------------------------------------------

m.Gam <- glmmTMB(debris ~ year * treatment * scale(AHM) + scale(pre_debris) + (1|location/rep/NFI_id),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

m.logN <- glmmTMB(debris ~ year * treatment * scale(AHM) + scale(pre_debris) + (1|location/rep/NFI_id),
                  family = lognormal(link = "log"),
                  data = C,
                  REML = FALSE)

### 3.6.3 validation ----
# m.logN, m.Gam

performance::check_collinearity(m.logN, interaction = TRUE)

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # Gam looks great

sim.Gam <- simulateResiduals(m.Gam) # passes KS but quantile deviations are worse. lower AIC
sim.logN <- simulateResiduals(m.logN) # fails KS but better quantile deviations

plot(sim.Gam)

testCategorical(sim.Gam, catPred = m.Gam$frame$treatment)
testDispersion(sim.logN)
testOutliers(sim.Gam)

plotResiduals(sim.Gam, m.Gam$frame$`year`)
plotResiduals(sim.logN, m.logN$frame$`scale(AHM)`) #combined adjusted quantile test significant for both.
plotResiduals(sim.Gam, m.Gam$frame$`scale(pre_debris)`) #Gam is better but still has lower-quantile 

debris <- glmmTMB(debris ~ year * treatment * scale(AHM) + scale(pre_debris) + (1|location/rep/NFI_id),
                  family = Gamma(link="log"),
                  data = C)

### 3.6.4 marginal means ----
summary(debris) # Variance in all levels of random effects.

print(emmeans(debris, ~ year * treatment,
                   type = "response"))

print(pairs(emmeans(debris, ~ treatment,
                         type = "response")))



## 3.7 Belowground Total -------------------------------------------------------

### 3.7.1 visualization ----
boxplot(C$below_total) 
hist(C$below_total, breaks=30) # moderately right skewed
summary(C$below_total) # no zeros!!!

ggplot(aes(x = AHM,
           y = below_total,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # noticeable decrease with AHM

car::vif(lm(below_total ~ scale(AHM) * treatment + pre_below_total, data = C), type = 'predictor') # nothing > 1.1

hist(log(C$below_total), breaks=30)
shapiro.test(log(C$below_total)) # almost not-normal

### 3.7.2 candidate models -----------------------------------------------------

m.Gam <- glmmTMB(below_total ~ year * treatment * scale(AHM) + scale(pre_below_total) + (1|location/rep/NFI_id),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

m.N <- glmmTMB(below_total ~ year * treatment * scale(AHM) + scale(pre_below_total) + (1|location/rep/NFI_id),
               family = gaussian(link = "identity"),
               data = C, 
               REML = FALSE) # non-convergence.

m.logN <- glmmTMB(below_total ~ year * treatment * scale(AHM) + scale(pre_below_total) + (1|location/rep/NFI_id),
                  family = lognormal(link = "log"),
                  data = C,
                  REML = FALSE)

m.twee <- glmmTMB(below_total~ year * treatment * scale(AHM) + scale(pre_below_total) + (1|location/rep/NFI_id),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)

### 3.7.3 validation ----
# m.logN, m.Gam, m.twee

performance::check_collinearity(m.twee, interaction = FALSE)
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee looks worst

sim.logN <- simulateResiduals(m.logN) 
sim.Gam <- simulateResiduals(m.Gam)
sim.twee <- simulateResiduals(m.twee) 

plot(sim.Gam) # All are satisfactory, gamma has biggest p values and flattest DHARMa vs predicted residuals. LogN worst.

testCategorical(sim.Gam, catPred = m.Gam$frame$treatment) #logN worst
testDispersion(sim.twee) # mGam is maybe a bit better
testOutliers(sim.twee) # Gam handles outliers better

below.total <- glmmTMB(below_total ~ year * treatment * scale(AHM) + scale(pre_below_total) + (1|location/rep:NFI_id),
                       family = Gamma(link="log"),
                       data = C) # comparable AIC to twee

### 3.7.4 below_total marginal means ----

summary(below.total)

print(emmeans(below.total, ~ year * treatment,
                   type = "response"))

print(pairs(emmeans(below.total, ~ treatment,
                         type = "response")))


## 3.8 Roots -------------------------------------------------------

### 3.8.1 visualization ----
boxplot(C$roots) 
hist(C$roots, breaks=30) # right skew and upper outliers
summary(C$roots) # zeros

ggplot(aes(x = AHM,
           y = roots,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # noticeable decrease with AHM, both yr.

### 3.8.2 candidate models -----------------------------------------------------
#compatible is tweedie and ziGamma due to presence of zeros

m.ziG <- glmmTMB(roots ~ year * treatment * scale(AHM) + scale(pre_roots) + (1|location/rep/NFI_id),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(roots ~ year * treatment * scale(AHM) + scale(pre_roots) + (1|location/rep/NFI_id),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE) # much lower AIC

### 3.8.3 validation ----
# m.ziG, m.twee

performance::check_collinearity(m.ziG, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # similar

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee) # clear winner

plot(sim.twee) # Twee better

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # both significant Levene test, not major
testDispersion(sim.twee)
testOutliers(sim.twee) 

tapply(residuals(sim.twee, type = "response"), m.twee$frame$treatment, sd) # max / min SD = 1.46...heteroskedasticity is sig in Levene Test

roots <- glmmTMB(roots ~ year * treatment * scale(AHM) + scale(pre_roots) + (1|location/rep:NFI_id),
                 family = tweedie(link = "log"),
                 data = C)

### 3.8.4 roots carbon analysis ----

summary(roots)

print(emmeans(roots, ~ year * treatment,
                   type = "response"))

print(pairs(emmeans(roots, ~ treatment,
                         type = "response")))


## 3.9 Forest Floor -------------------------------------------------------

### 3.9.1 visualization ----
boxplot(C$ff) 

hist(C$ff, breaks=30) # moderate right skew and upper outliers
summary(C$ff) # a single zero

explore_variables(C, "ff", c("AHM","canopy", "retention", "pre_ff", "below_total", "roots", "soil_min", "live_trees", "total"))
# Very correlated with live_tree carbon, total. Levels off with total below C. Negative with AHM, U-shaped retention relationship.

ggplot(aes(x = AHM,
           y = ff,
           colour = treatment,
           group = treatment),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) + # noticeable decerase with AHM, yr 3.
  scale_colour_viridis_d(option = "cividis") # control declines massivley with AHM

car::vif(lm(ff ~ scale(AHM) * treatment + pre_ff, data = C), type = 'predictor') 

### 3.9.2 candidate models -----------------------------------------------------
# good candidate for a small modifier due to the singular zero

m.ziG <- glmmTMB(ff ~ year * treatment * scale(AHM) + scale(pre_ff) + (1|location/rep/NFI_id),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(ff ~ year * treatment * scale(AHM) + scale(pre_ff) + (1|location/rep/NFI_id),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)


m.Gam <- glmmTMB((ff + 0.001) ~ year * treatment * scale(AHM) + scale(pre_ff) + (1|location/rep/NFI_id),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)


m.logN <- glmmTMB((ff + 0.001) ~ year * treatment * scale(AHM) + scale(pre_ff) + (1|location/rep/NFI_id),
                  family = lognormal(),
                  data = C,
                  REML = FALSE)



### 3.9.3 validation ----
# m.ziG, m.twee, m.Gam, m.logN

performance::check_collinearity(m.twee, interaction = FALSE)

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # ziG and twee look the best.

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)
sim.Gam <- simulateResiduals(m.Gam)
sim.logN <- simulateResiduals(m.logN) # by far the worst

plot(sim.ziG)

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # all are good
testDispersion(sim.Gam) # Gam has the lowest pvalue
testOutliers(sim.Gam) 

# Selecting tweedie because it makes the most conceptual sense. ziG, twee, same AIC

ff <- glmmTMB(ff ~ year * treatment * scale(AHM) + scale(pre_ff) + (1|location/rep:NFI_id),
              family = tweedie(link = "log"),
              data = C)

### 3.9.4 ff marg means ----

summary(ff)

print(emmeans(ff, ~ year * treatment,
                   type = "response"))

print(pairs(emmeans(ff, ~ treatment,
                         type = "response")))
  
## 3.10 Mineral soil ------------------------------------------------------------

### 3.10.1 visualization ----
boxplot(C$soil_min) 

hist(C$soil_min, breaks=30) # right skew and upper outliers...log normal or gamma?
summary(C$soil_min) # no zeros!

explore_variables(C, "soil_min", c("AHM","canopy", "retention", "pre_soil_min", "below_total", "roots", "ff", "live_trees", "total"))
# Virtually no correlation with forest floor. Or anything except below_total really.

ggplot(aes(x = AHM,
           y = soil_min,
           colour = treatment,
           group = treatment),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) + # decrease with AHM; year 2 more than 1; 30% has the least soil_min/AHM slope. clearcut the most.
  scale_colour_viridis_d(option = "cividis") 

car::vif(lm(soil_min ~ scale(AHM) * treatment + pre_soil_min, data = C), type = 'predictor') 

### 3.10.2 candidate models -----------------------------------------------------

# lognormal, gamma, tweedie

m.Gam <- glmmTMB(soil_min ~ year * treatment * scale(AHM) + scale(pre_soil_min) + (1|location/rep),
                 family = Gamma(link = "log"),
                 data = C,
                 REML = FALSE)

m.logN <- glmmTMB(soil_min ~ year * treatment * scale(AHM) + scale(pre_soil_min) + (1|location/rep/NFI_id),
                  family = lognormal(),
                  data = C,
                  REML = FALSE)

m.twee <- glmmTMB(soil_min ~ year * treatment * scale(AHM) + scale(pre_soil_min) + (1|location/rep),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE) # twee struggling to converge

### 3.10.3 validation ----
# m.Gam, m.logN

performance::check_collinearity(m.Gam, interaction = FALSE)

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # Gam looks more balanced?

sim.Gam <- simulateResiduals(m.Gam) # "best", but failing dispersion test and 0.75 quantile deviations.
sim.logN <- simulateResiduals(m.logN)
sim.twee <- simulateResiduals(m.twee)

plot(sim.Gam) # gam better than logN. Twee slightly flatter,

testCategorical(sim.Gam, catPred = m.Gam$frame$treatment) # Both great
testCategorical(simulateResiduals(soil.min), catPred = soil.min$frame$year) # Gam homogeneity of variance significant. LogN worse.
testDispersion(sim.Gam) # Gam fails (p = 0.008)
testOutliers(sim.Gam)  # Gam good

plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`) # bad; adding a dispersion formula for AHM improves
plotResiduals(sim.Gam, m.Gam$frame$`scale(pre_below_total)`) # upper is slightly off

soil.min <- glmmTMB(soil_min ~ year * treatment * scale(AHM) + scale(pre_soil_min) + (1|location/rep),
                   family = Gamma(link="log"),
                   #dispformula = ~ year,
                   data = C)

plot(simulateResiduals(soil.min)) # dispformula = ~ year is the only parameter to fix issues.

### 3.10.4 soil.min marg means ----

summary(soil.min)

print(emmeans(soil.min, ~ year * treatment,
                   type = "response"))

print(pairs(emmeans(soil.min, ~ treatment,
                         type = "response")))


## 3.11 Herbs and shrubs ----

### 3.5.1 visualization ----
boxplot(C$understory) 
hist(C$understory, breaks=30)
summary(C$understory) # zeros present (5)

explore_variables(C, "understory", c("AHM","canopy", "retention", "pre_understory", "roots", "ff", "live_trees", "dead_trees", "debris"))
# Lowers with canopy cover slightly, roots, debris.

ggplot(aes(x = AHM,
           y = understory,
           colour = treatment,
           group = treatment),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # carbon incrases with aridity in year 1, in 60 and 30

car::vif(lm(understory ~ scale(AHM) * treatment + pre_understory, data = C), type = 'predictor') # nothing > 1.1

### 3.5.2 candidate models -----------------------------------------------------

m.ziG <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) + (1|location/rep/NFI_id),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) + (1|location/rep/NFI_id),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)

m.logN <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) + (1|location/rep/NFI_id),
                  family = lognormal(),
                  ziformula = ~ 1,
                  data = C,
                  REML = FALSE)

### 3.5.3 validation ----
# m.twee, m.ziG, m.logN

performance::check_collinearity(m.twee, interaction = TRUE) # reasonable for interaction terms

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee looks better than ziG

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)
sim.logN <- simulateResiduals(m.logN)

plot(sim.ziG) # logN best qqplot, twee best quantile deviations

testCategorical(sim.logN, catPred = m.logN$frame$treatment)
testDispersion(sim.logN) # twee the best, ziG the worst
testOutliers(sim.ziG) #ziG the best

plotResiduals(sim.ziG, C$AHM) # ziG is the best here
plotResiduals(sim.ziG, fitted(m.ziG)) #twee looks better
# issues on both residual examinations for the logN model.
# splines on AHM don't meaningfully fix the problem. coefficients appear robust.
# twee best AIC.

understory <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) + (1|location/rep/NFI_id),
                      family = tweedie(link = "log"),
                      data = C)


### 3.5.4 EMMs ----

summary(understory)

print(emmeans(understory, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(understory, ~ treatment,
                    type = "response")))




#  ——————————————————-----------------------------------------------------------
# 4. Model output tables -------------------------------------------------------

sjPlot::tab_model(total, above.total, below.total)
sjPlot::tab_model(above.total, live.trees, dead.trees, understory, debris)
sjPlot::tab_model(below.total, roots, ff, soil.min)



#  ——————————————————-----------------------------------------------------------
# 5. Analysis zone -------------------------------------------------------------

#' A note on recovery interactions:
#' The interacting effect of treatment and year on carbon: "The magnitude of 
#' aboveground, belowground, and total ecosystem carbon recovery will 
#' increase with tree retention."
#' 
#' Our model had year * treatment.
#' 
#' (1) Treatment narrative: looking at differences between treatments, we can look 
#' if that changed between years. I.e. did small patch >* clearcut change given time?
#'
#' (2) Recovery narrative: looking at the difference between years, as modulated by
#' treatment. I.e. did C_yr3 >* C_yr1 change given the harvest level?

source("./scripts/format_emmeans_table.R")

## 5.1 treatment --------------------------------------------------------------

emmeans(totalC, pairwise ~ treatment, type = "response")  # beware of interactions!

emmeans(above.total, pairwise ~ treatment, type = "response")  

emmeans(below.total, pairwise ~ treatment, type = "response") 

## 5.2 year ----

emmeans(totalC, revpairwise ~ year, type = "response") # small, not significant

emmeans(above.total, revpairwise ~ year, type = "response") # significant LOSS of c

emmeans(below.total, revpairwise ~ year, type = "response") # very significant gain of C

## 5.3 year * treatment ---------------------------------------------------------

# Recovery by treatment: no sig diffs between years at any trt level.
emmeans(totalC, pairwise ~ year | treatment, type = "response", mode = "latent") 
emmip(totalC, treatment ~ year, type = "response")

emmeans(above.total, revpairwise ~ year | treatment, type = "response") 
emmip(above.total, treatment ~ year, type = "response")


emmeans(below.total, revpairwise ~ year | treatment, type = "response") 
emmip(below.total, treatment ~ year, type = "response") # huge increase of carbon in every treatment, 60 gained / overtook seed tree


emmeans(live.trees, revpairwise ~ year | treatment, type = "response") 
emmeans(dead.trees, revpairwise ~ year | treatment, type = "response") 
emmeans(debris, revpairwise ~ year | treatment, type = "response") 
emmip(ff, ~ year | treatment, type = "response") 

emmeans(roots, revpairwise ~ year | treatment, type = "response") 
emmeans(ff, revpairwise ~ year | treatment, type = "response") 
emmeans(soil.min, revpairwise ~ year | treatment, type = "response") 


format_emmeans_table(emmeans(ff, revpairwise ~ year | treatment, type = "response") , 
                     response_name = "Forest floor carbon", response_unit = "Mg ha⁻¹", output = "gt")

## 5.4 ahm --------------------------------------------------------------

emtrends(totalC, ~ 1, var = "AHM", type = "response", cov.reduce = range) 
# coefficient = -0.01625 | ahm.trend = 0.00112

emtrends(above.total, ~ 1, var = "AHM", type = "response", cov.reduce = range) 
# coefficient = -0.077222 | ahm.trend = 0.0207

emtrends(below.total, ~ 1, var = "AHM", type = "response", cov.reduce = range) 
# coefficient = -0.14201 | ahm.trend = -0.0184 

## 5.5 year * ahm --------------------------------------------------------------

emtrends(totalC, pairwise ~ year, var = "AHM") # no significant difference
emmip(totalC, year ~ AHM, cov.reduce = range)
# AHM by recovery: the recovery from year 1 to 3 does not significantly change 
# the effect of humidity on carbon. Both are very slight. OR, no significant 
# difference in AHM's effect on carbon between years.

emmip(above.total, year ~ AHM, cov.reduce = range, type = "response")
emtrends(above.total, revpairwise ~ year, var = "AHM") # significant increase in AHM.trend yr 1 to 3

emmip(below.total, year ~ AHM, cov.reduce = range, type = "response")
emtrends(below.total, revpairwise ~ year, var = "AHM") 


## 5.6 treatment * ahm  --------------------------------------------------------
#' Look at the trends first at each treatment and then investigate the pairwise 
#' contrasts between levels, if relevant.

emmip(totalC, treatment ~ AHM, cov.reduce = range) # sm patch and clearcut very different. 
# sm patch and seed tree have more carbon than the other depending on AHM 
emtrends(totalC, pairwise ~ treatment, var = "AHM")


emmip(above.total, treatment ~ AHM, cov.reduce = range) # all positive except clearcut, small patch and seed tree are steeper
emtrends(above.total, pairwise ~ treatment, var = "AHM") # no trends are significantly different from each other


emmip(below.total, treatment ~ AHM, cov.reduce = range) 
emtrends(below.total, pairwise ~ treatment, var = "AHM")

## 5.7 year * treatment * AHM --------------------------------------------------

#### total ----
# Recovery by AHM varied by treatment: even splitting the trend per-treatment,
# there are no significant differences between years.
emtrends(totalC, pairwise ~ year | treatment, var = "AHM",
         type = "resopnse")
emmip(totalC, year ~ AHM | treatment, cov.reduce = range)
emmip(totalC, treatment ~ AHM | year, cov.reduce = range)


emmip(above.total, year ~ AHM | treatment, cov.reduce = range)
emmip(above.total, treatment ~ AHM | year, cov.reduce = range)
emtrends(above.total, revpairwise ~ year | treatment, var = "AHM")


emmip(below.total, year ~ AHM | treatment, cov.reduce = range)
emmip(below.total, treatment ~ AHM | year, cov.reduce = range)
emtrends(below.total, revpairwise ~ year | treatment, var = "AHM")



emtrends(ff, revpairwise ~ year | treatment, var = "AHM")
emmip(ff, year ~ AHM | treatment, cov.reduce = range)




