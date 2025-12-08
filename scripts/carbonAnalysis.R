# CARBON DATA ANALYSIS -----------------------------------------------------------
#' @Description: The code and notes involved in analyzing the carbon data. If 
#' you haven't already, open the sidebar to navigate this script. It is 
#' reasonably laid out, but very long.
#' One notable difference from the vegetation data is that I left the carbon data
#' in long form, so each model involves an initial filtering step on the 
#' dataframe before variables are selected.
#' 
#' 
#' PRAGMATIC WORKFLOW
#' 1. There is a well defined idea in the literature that if a candidate model has an AIC that is at least two smaller than another, it is a clear winner and should be used. *What about AICc???*
#' 2. If there is not a clear winner, but top contenders are nested, and LRT may be able to decide a winner from the candidates.
#' 3. If an LRT is not viable, and AIC are super similar, you just gotta pick.

#' @Author Declan Taylor
#' @Date 02 April 2024


# 1. Load packages -------------------------------------------------------------

library(gt)
library(glmmTMB)
library(DHARMa)
library(emmeans)

## 1.1 Load function  ----
## From Zuur 2016 to make a plot for examining covariates
explore_variables <- function(data, response_var_as_string, var_list){
  library(lattice)
  
  Z <- as.vector(as.matrix(data[, var_list]))
  
  MyNames <- names(data[, var_list])
  
  Y10 <- rep(data[[response_var_as_string]],
             length(MyNames)) #Setup the data in vector format for the xyplot
  
  ID10 <- rep(MyNames, each = length(data[[response_var_as_string]]))
  
  xyplot(Y10 ~ Z | ID10, col = 1,
         strip = function(bg='white',...) strip.default(bg='white',...),
         scales = list(alternating = T,
                       x = list(relation = "free"),
                       y = list(relation = "same")),
         xlab = "Covariates, RF rep 4 removed",
         par.strip.text = list(cex = 0.8),
         ylab = paste(response_var_as_string),
         panel=function(x, y, subscripts,...){
           panel.grid(h =- 1, v = 2)
           panel.points(x, y, col = 1, pch = 16)
           panel.loess(x, y, span = 0.7, col=1, lwd=2)
         })
}

## 1.2 Load data ----
source("./scripts/carbonData.R")

# rm(group_calcs, shannon, richness, pre_logging, total_calcs, veg_long, NAR.2502002, climateNFI) # none really needed

#  ——————————————---------------------------------------------------------------
# 2. Carbon tables  -----------------------------------------------------------

# Setup to build tables (below)
modTotalTable <- function(tabl, C_pool){  
  tabl %>%
  # change treatment names
  mutate(treatment = gsub(" ", "_", treatment),
         year = gsub("pre-logging", "pre", year),
         year = gsub("1yr post", "1yr", year),
         year = gsub("3yr post", "3yr", year)) %>%
  
  # wider so treatments are horizontal
  pivot_wider(names_from = c(year, treatment),
              values_from = C,
              id_cols = c(location)) %>%
  
  # name the carbon pool
  mutate(c_pool = C_pool) %>%
  select(c_pool, location, pre_clearcut, `1yr_clearcut`, `3yr_clearcut`, 
         pre_seed_tree, `1yr_seed_tree`, `3yr_seed_tree`, 
         `pre_30%_retention`, `1yr_30%_retention`, `3yr_30%_retention`, 
         `pre_60%_retention`, `1yr_60%_retention`, `3yr_60%_retention`, 
         pre_control, `3yr_control`) %>%
  arrange(c_pool, location) %>% 
  gt(rowname_col = NA)
}

modCompTable <- function(tabl){  
  tabl %>%
    # change treatment names
    mutate(treatment = gsub(" ", "_", treatment),
           year = gsub("pre-logging", "pre", year),
           year = gsub("1yr post", "1yr", year),
           year = gsub("3yr post", "3yr", year)) %>%
    
    # wider so treatments are horizontal
    pivot_wider(names_from = c(year, treatment),
                values_from = C,
                id_cols = c(location, c_pool)) %>%
 
    select(c_pool, location, pre_clearcut, `1yr_clearcut`, `3yr_clearcut`, 
           pre_seed_tree, `1yr_seed_tree`, `3yr_seed_tree`, 
           `pre_30%_retention`, `1yr_30%_retention`, `3yr_30%_retention`, 
           `pre_60%_retention`, `1yr_60%_retention`, `3yr_60%_retention`, 
           pre_control, `3yr_control`) %>%
    arrange(c_pool, location) %>% 
    gt(rowname_col = NA)
}

## 2.1 total table ----

totalC_table <- 

# Make the dataframe
  carbon %>%
  
  # sum C reservoirs and average across replicates
  summarise(C = mean(
    rowSums(across(liveRoot_lrg:deadTree_sm), na.rm = TRUE)),
            .by = c(location, treatment, year, meas_seq)) %>%
  modTotalTable("Total C")
  
gtsave(totalC_table, "totalC_table.html", path = "./tables")

## 2.2 above ground and component tables ----

above_table <- 
  carbon %>%
  summarise(C = mean(
  rowSums(across(cwd:deadTree_sm), na.rm = TRUE)),
  .by = c(location, treatment, year, meas_seq)) %>%
  modTotalTable("Aboveground")

gtsave(above_table, "aboveground_table.html", path = "./tables")


aboveComp_table <- 
  carbon %>%
    # sum C reservoirs and average across replicates
    summarise(
      cwd        = mean(cwd, na.rm = TRUE),
      sm_debris  = mean(rowSums(across(c(swd, fwd)), na.rm = TRUE)),
      understory = mean(rowSums(across(c(bryoid, herb, shrub_lrg, shrub_sm)), na.rm = TRUE)),
      live_trees = mean(rowSums(across(c(liveTree_lrg, liveTree_sm)), na.rm = TRUE)),
      dead_trees = mean(rowSums(across(c(stump, deadTree_sm, deadTree_lrg)), na.rm = TRUE)),
      .by = c(location, treatment, year)
    ) %>%
    pivot_longer(
      cols = c(cwd:dead_trees),
      names_to = "c_pool",
      values_to = "C"
    ) %>%
    modCompTable()
  
gtsave(aboveComp_table, "aboveground_components_table.html", path = "./tables")
  
## 2.3 below ground and component tables ----

below_table <- 
  carbon %>%
  summarise(C = mean(
    rowSums(across(liveRoot_lrg:ff), na.rm = TRUE)),
    .by = c(location, treatment, year, meas_seq)) %>%
  modTotalTable("Belowground")

gtsave(below_table, "belowground_table.html", path = "./tables")


belowComp_table <- 
  carbon %>%
  # sum C reservoirs and average across replicates
  summarise(
    roots = mean(rowSums(across(c(liveRoot_lrg, liveRoot_sm, stumpRoot)), na.rm = TRUE)),
    soil_min = mean(rowSums(across(c(soil_min_15, soil_min_35, soil_min_55)), na.rm = TRUE)),
    ff = mean(ff, na.rm = TRUE),
    .by = c(location, treatment, year)
  ) %>%
  pivot_longer(
    cols = c(roots:ff),
    names_to = "c_pool",
    values_to = "C"
  ) %>%
  modCompTable()

gtsave(belowComp_table, "belowground_components_table.html", path = "./tables")
#  ——————————————---------------------------------------------------------------
# 3. Base C models by pool  -----------------------------------------------------------

## Prep data for models ----
# Separate the pre-treatment values to their own-columns.

  C <- left_join(
    
    # Post-logging data
    filter(groupedC, meas_seq != 0),
    
    # Pre-logging data
    groupedC %>%
      filter(meas_seq == 0) %>%
      rename_with(~ paste0("pre_", .x), roots:total) %>% # Add a "pre-" prefix to each of the response variables
      select(-c(meas_seq, year, canopy)), # Drop redundant ID columns
    by = c("location", "rep", "treatment", "retention", "NFI_id", "AHM")
  )

## Candidate reduced models  ----------------------------------------------------

#' Full model is Y ∼ A + B + A × B + C + D where A = AHM, B = harvest method or percent crown closure, 
#' A × B = an interaction between individual effects of treatment and aridity, 
#' C = time since harvest, and D = pre-harvest response measurement.
#' 
#' Not considering A or be for removal, but A x B, C, and/or D are all candidates.

candidate_models_table <- function(model, interaction_term, pre_term, meas_term, return_models = FALSE) {
    # ---- fixed-effect detection
    tt <- attr(terms(model), "term.labels")
    
    term_map <- c(
      interaction = interaction_term,
      pre         = pre_term,
      meas        = meas_term)
    
    present <- term_map[term_map %in% tt]
    
    # ---- all combinations of drops
    term_sets <- unlist(
      lapply(0:length(present), function(k) {
        combn(present, k, simplify = FALSE)
      }),
      recursive = FALSE)
    
    # ---- name helper
    name_from_terms <- function(terms) {
      if (length(terms) == 0) return("full")
      keys <- names(term_map)[match(terms, term_map)]
      paste(c("drop", keys), collapse = ".")
    }
    
    # ---- model update helper
    drop_terms <- function(model, drops) {
      if (length(drops) == 0) return(model)
      update(model, as.formula(paste(". ~ . -", paste(drops, collapse = " - "))))}
    
    # ---- fit all models
    model_list <- lapply(term_sets, function(drops) drop_terms(model, drops))
    names(model_list) <- sapply(term_sets, name_from_terms)
    
    # ---- compute K (# parameters)
    K_vals <- sapply(model_list, function(m) attr(logLik(m), "df"))
    
    # ---- AIC & AICc
    AIC_vals <- sapply(model_list, AIC)
    
    n <- nrow(model.frame(model))   # sample size
    AICc_vals <- AIC_vals + (2 * K_vals * (K_vals + 1)) / (n - K_vals - 1)
    
    # ---- deltas from lowestAIC model
    deltaAIC <- AIC_vals - min(AIC_vals)
    deltaAICc <- AICc_vals - min(AICc_vals)
    
    # ---- Akaike weights (use AICc)
    rel_lik <- exp(-0.5 * deltaAICc)
    weights <- rel_lik / sum(rel_lik)
    
    # ---- Evidence ratios vs best model (AICc-weighted)
    best <- which.min(deltaAICc)
    ER <- weights[best] / weights
    
    # ---- tibble output
    AIC_table <- dplyr::tibble(
      model = names(model_list),
      K = K_vals,
      AIC = AIC_vals,
      AICc = AICc_vals,
      deltaAIC = deltaAIC,
      deltaAICc = deltaAICc,
      weight = weights,
      evidence_ratio = ER
    ) %>%
      dplyr::arrange(AICc)
    
    if (return_models) {
      return(list(
        table = AIC_table,
        models = model_list))} else {
      return(AIC_table)}
  }
  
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
              se = FALSE) # more carbon year 2 than 1, decreases with AHM.

car::vif(lm(total ~ scale(AHM) * treatment + pre_total, data = C), type = 'predictor') # nothing > 2.1

### 3.1.2 candidate models -----------------------------------------------------

# Gamma, pretty good shape match?
m.Gam <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq + 
                 (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

# log-normalized gaussian to address right-skew 
m.logN <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq +
                  (1 | location/rep),
                  data = C,
                  family = lognormal(link = "log"),
                  REML = FALSE)
# non-log normalized for comparison
m.N <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq +
                    (1 | location/rep),
                  data = C,
                  family = gaussian(),
                  REML = FALSE)

# Tweedie, just spinning it's wheels / timing out.
m.twee <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq + 
                  (1 | location/rep),
                  family = tweedie(),
                  data = C,
                  REML = FALSE)

### 3.1.3 validation ----
# m.logN, m.N, m.Gam

performance::check_collinearity(m.logN, interaction = FALSE)

# linear residuals examination:
hist(resid(m.Gam), breaks = 30, main = "Residual Distribution", col = "lightblue") # logN looks the best, the other two are outlier-affected.

sim.Gam <- simulateResiduals(m.Gam)
sim.N <- simulateResiduals(m.N)
sim.logN <- simulateResiduals(m.logN)

plot(sim.Gam) # mGam the best

testCategorical(sim.logN, catPred = m.logN$frame$treatment) #all pass
testDispersion(m.logN) # std normal is worst
testOutliers(sim.logN) # Gam & logN are the best

# Go with gamma as it better suits glmm philosophy.

### 3.1.4 model reduction ----

attr(terms(m.Gam), "term.labels")
#View(
candidate_models_table(m.Gam,
                       "scale(AHM):treatment", "scale(pre_total)", "meas_seq") #drop_interaction is best as long as sensitivity checks are done.
#)
total <- glmmTMB(total ~ scale(AHM) + treatment + scale(pre_total) + meas_seq + 
                   (1|location/rep),
                 family = Gamma(link="log"),
                 data = C)
summary(total)

### 3.1.5 total carbon analysis ----

# Marginal means averaged over distribution of AHM
total.emm <- emmeans(total, ~ treatment)
pairs(total.emm)

pwpp(total.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)


## 3.2 Aboveground total  -------------------------------------------------------------

### 3.2.1 visualization ----
boxplot(C$above_total) # some outliers, one particularly high, but real.

hist(C$above_total, breaks=30) # very right skewed. data's whack.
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
              se = FALSE)

performance::check_collinearity(lm(above_total ~ scale(AHM) * treatment + pre_above_total, data = C), type = 'predictor') # nothing > 2.

### 3.2.2 candidate models -----------------------------------------------------

m.Gam <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) + 
                       meas_seq + (1|location/rep),
                 family = Gamma(link="log"),
                 dispformula = ~ treatment,
                 data = C,
                 REML = FALSE)

# Log normal (gaussian w log-link)
C$above_total_shift <- C$above_total + 0.001

m.logN <- glmmTMB(above_total_shift ~ scale(AHM) * treatment + scale(pre_above_total) +
                                    meas_seq + (1 | location/rep),
                  family = gaussian(link="log"),
                  data = C,
                  REML = FALSE)

# Tweedie
m.twee <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) 
                           + meas_seq + (1 | location/rep),
                           family = tweedie(link="log"),
                  dispformula = ~ treatment,
                           data = C,
                           REML = FALSE)

### 3.2.3 validation ----
#m.twee, m.logN, m.Gam

performance::check_collinearity(m.twee, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee has very thin tails

sim.twee <- simulateResiduals(m.twee)
sim.Gam <- simulateResiduals(m.Gam)
sim.logN <- simulateResiduals(m.logN)

plot(sim.twee) # tweedie is best of the three

testCategorical(sim.twee, catPred = m.twee$frame$treatment) #logN fails
testDispersion(sim.Gam) # logN best, ziG worst
testOutliers(sim.twee)

### 3.2.4 model reduction ----

attr(terms(m.Gam), "term.labels")

View(
  candidate_models_table(m.Gam,
                         "scale(AHM):treatment", "scale(pre_above_total)", "meas_seq")
  ) #full and drop.meas are indistinguishable.

above.total <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) 
                       #+ meas_seq 
                       + (1 | location/rep),
                       family = Gamma(link="log"),
                       dispformula = ~ treatment,
                       data = C)

anova(above.total, m.Gam, test = "LRT") # p-value = 0.1689; no support for meas_seq.

summary(above.total)

### 3.2.5 above_total analysis ----

# Marginal means averaged over distribution of AHM
above.total.emm <- emmeans(above.total, ~ treatment)
pairs(above.total.emm)

pwpm(above.total.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)



## 3.3 Live Trees  -------------------------------------------------------------

### 3.3.1 visualization ----
boxplot(C$live_trees) # 4 highest-C readings are beyond the whiskers; fit within range of what the MK data should be.

hist(C$live_trees, breaks=30) # very zero inflated
ggplot(C, aes(x = live_trees)) + 
  geom_density() + 
  theme_classic() # response variable is slightly left skewed & bimodal
shapiro.test(C$live_trees) # p = 2.3e-15
summary(C$live_trees) # mean = 41.8
qqnorm(C$live_trees)
qqline(C$live_trees) # Totally whack.

explore_variables(C, "live_trees", c("AHM","canopy", "retention", "pre_live_trees", "roots", "ff", "dead_trees", "understory", "debris"))
# Neutral about canopy cover, totally whacked out by dead trees
# Raises some flags about outliers in dead trees and roots.

ggplot(aes(x = AHM,
           y = live_trees,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE)

# Colinearity
# If you have categorical predictions, you will get generalized VIFs (GVIFs).
performance::check_collinearity(lm(live_trees ~ scale(AHM) * treatment + pre_live_trees, data = C), type = 'predictor') # nothing >= 5.

### 3.3.2 candidate models -----------------------------------------------------

# live trees model. distr: zi-gamma, inv gaussian, tweedie, skew normal, 
m.ziG <- glmmTMB(live_trees ~ scale(AHM) * treatment + pre_live_trees + meas_seq + (1|location/rep),
                         data = C,
                         family = ziGamma(link = "inverse"),
                         ziformula = ~ treatment,
                         REML = FALSE)

m.twee <- glmmTMB(live_trees ~ scale(AHM) * treatment + scale(pre_live_trees) 
                           + meas_seq + (1 | location/rep),
                            family = tweedie(link="log"),
                            data = C,
                           REML = FALSE)

# Could add any positive value for log transformation of live_trees, some suggest
# half of minimum positive value.
min(C$live_trees[C$live_trees > 0], na.rm = TRUE) # 0.001081104
# 0.001081104 / 2 = 0.000540552

m.lmer <- lme4::lmer(log(C$live_trees + 0.000540552) ~ scale(AHM) * treatment + scale(pre_live_trees) 
                              + meas_seq + (1 | location),
                              data = C, REML = FALSE)

rm(m.ziG, m.lmer)

candidate_models_table(m.twee, return_models = TRUE) # drop meas_seq?

drop.measSeq <- update(m.twee, . ~ . - meas_seq)

### 3.3.3 validation ----

performance::check_collinearity(m.twee, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue")

sim <- simulateResiduals(m.twee)
plot(sim)

testCategorical(sim, catPred = m.twee$frame$treatment)
testDispersion(sim) # underdispersed
testOutliers(sim)

### 3.3.4 model reduction ----

attr(terms(m.twee), "term.labels")

View(
  candidate_models_table(m.twee,
                         "scale(AHM):treatment", "scale(pre_above_total)", "meas_seq")
)

live.trees <- glmmTMB(live_trees ~ scale(AHM) * treatment * meas_seq + scale(pre_live_trees) + (1 | location/rep),
                           family = tweedie(link="log"),
                           data = C)

summary(live.trees)

### 3.3.5 live_trees analysis ----

# Marginal means averaged over distribution of AHM
live.trees.emm <- emmeans(live.trees, ~ treatment)
pairs(live.trees.emm)

pwpm(live.trees.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)




## 3.4 Dead Trees -------------------------------------------------------------

### 3.4.1 visualization ----
boxplot(C$dead_trees) # The MK outlier is totally flattening the boxplot but is real

hist(C$dead_trees, breaks=80) # extremely zero inflated with a monster outlier
summary(C$dead_trees) #   Min.  0.0000 1st Qu.   0.1733 Median     0.6664 Mean  7.0793 3rd Qu.   3.2283  Max. 468.9519

#### 3.4.1.1 Without outlier ----
C_test <- filter(C, NFI_id != 2504001)

hist(C_test$dead_trees, breaks = 80)

explore_variables(C, "dead_trees", c("AHM","canopy", "retention", "pre_dead_trees", "roots", "ff", "live_trees", "understory", "debris"))
# The outlier is totally dominating every other relationship. Though not necessarily the trend lines

ggplot(aes(x = AHM,
           y = dead_trees,
           colour = treatment,
           group = treatment),
       data = C_test)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) +
  scale_colour_viridis_d(option = "cividis")
    # meas_seq split: year 2 decreases slightly, year 1 increases slightly. 
    # side from MK the big dead trees seem to be at intermediate AHM.
    # treatment slopes are very different from each other.
    # totally flat when you don't separate by year or treatment.

car::vif(lm(dead_trees ~ scale(AHM) * treatment + pre_dead_trees, data = C), type = 'predictor') # nothing > 2.1

### 3.4.2 candidate models -----------------------------------------------------

m.ziG <- glmmTMB(dead_trees ~ year * scale(AHM) * treatment + scale(pre_dead_trees) + (1|location/rep),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.logN <- glmmTMB(dead_trees ~ year * scale(AHM) * treatment + scale(pre_dead_trees) + (1|location/rep),
                  data = C,
                  family = lognormal(link = "log"),
                  ziformula = ~ 1,
                  REML = FALSE)

m.twee <- glmmTMB(dead_trees ~ year * scale(AHM) * treatment + scale(pre_dead_trees) + (1|location/rep),
                  family = tweedie(),
                  data = C,
                  REML = FALSE)

### 3.4.3 validation ----
# m.logN, m.ziG, m.twee

# linear residuals examination:
hist(resid(m.ziG), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee is underdispersed, logN right skewed.

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)
sim.logN <- simulateResiduals(m.logN)

plot(sim.logN) # ziG and logN

testCategorical(sim.ziG, catPred = m.ziG$frame$treatment) # twee: w/in group deviations significant| logN: fails both | ziG: passes both
testDispersion(sim.logN) # all bad but fine
testOutliers(sim.ziG) # twee perfect, ziG good

# Go with ziG, it is the best

### 3.4.4 model reduction ----

attr(terms(m.twee), "term.labels")

View(
  candidate_models_table(m.twee,
                         "scale(AHM):treatment", "scale(pre_dead_trees)", "meas_seq")
) #drop_interaction is best as long as sensitivity checks are done.

dead.trees <- glmmTMB(dead_trees ~ scale(AHM) * treatment + scale(pre_dead_trees) + meas_seq + 
                        (1 | location/rep),
                      family = tweedie(),
                      data = C)

summary(dead.trees)
plot_interaction(dead.trees)

### 3.4.5 try with dropped outlier -----

C_test <- filter(C, NFI_id != 2504001)

#m.twee <- glmmTMB(dead_trees ~ scale(AHM) * treatment + scale(pre_dead_trees) + meas_seq + 
#                    (1 | location/rep),
#                  family = tweedie(),
#                  data = C_test,
#                  REML = FALSE)

sim.twee <- simulateResiduals(m.twee)
plot(sim.twee) # mGam the best
# Seems that leaving the outlier in actually improves model fit. Model looks robust to outlier.

### 3.4.6 dead_trees carbon analysis ----

# Marginal means averaged over distribution of AHM
dead.trees.emm <- emmeans(dead.trees, ~ treatment)
pairs(dead.trees.emm)

pwpm(dead.trees.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)


## 3.5 Understory --------------------------------------------------------------

### 3.5.1 visualization ----
boxplot(C$understory) # The MK outlier is totally flattening the boxplot but is real

hist(C$understory, breaks=30) # extremely zero inflated with a monster outlier
summary(C$understory)

explore_variables(C, "understory", c("AHM","canopy", "retention", "pre_understory", "roots", "ff", "live_trees", "dead_trees", "debris"))
# Lowers with canopy cover slightly, roots, debris.

ggplot(aes(x = AHM,
           y = understory,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # more carbon year 2 than 1, year 1 increases with aridity

car::vif(lm(understory ~ scale(AHM) * treatment + pre_understory, data = C), type = 'predictor') # nothing > 1.1

### 3.5.2 candidate models -----------------------------------------------------

m.ziG <- glmmTMB(understory ~ scale(AHM) * treatment + scale(pre_understory) + meas_seq + 
                   (1|location/rep),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(understory ~ scale(AHM) * treatment + scale(pre_understory) + meas_seq + 
                    (1 | location/rep),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)

m.logN <- glmmTMB(log(understory + 0.0000001) ~ scale(AHM) * treatment + scale(pre_understory) + meas_seq + 
                    (1 | location/rep),
                  family = gaussian(),
                  data = C,
                  REML = FALSE)

### 3.5.3 validation ----
# m.twee, m.ziG

performance::check_collinearity(m.ziG, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee looks better than ziG

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)
sim.logN <- simulateResiduals(m.logN)

plot(sim.twee) # twee does better on dispersion test but similar to zi.G; logN is absolute garbage.

testCategorical(sim.twee, catPred = m.twee$frame$treatment)
testDispersion(sim.twee) # twee is better, esp for outlier
testOutliers(sim.twee) # ziG has none; twee has one on the high end.

# What is up with the quantile deviations?
plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`)
plotResiduals(sim.twee, m.twee$frame$`scale(pre_understory)`)
plotResiduals(sim.twee, m.twee$frame$meas_seq)
plotResiduals(sim.twee, m.twee$frame$treatment)

#' There is a polynomial shape in the continuous vars not being captured. 
#' Will choose twee to keep all the data in one component (no ZI) and play with transformations.

m.twee.2 <- glmmTMB(understory ~ scale(sqrt(AHM)) * treatment + scale(log(pre_understory)) + meas_seq + 
                    (1 | location/rep),
                    family = tweedie(link = "log"),
                    #dispformula = ~ treatment, 
                    data = C) # disp formula doesn't really do anything for ~1, for treatment, or for AHM / pre_understory. 
                              # splines help considerably but I don't want to do GAMs

sim.twee.2 <- simulateResiduals(m.twee.2)

plotResiduals(simulateResiduals(m.twee.2))
plotResiduals(simulateResiduals(m.twee.2), m.twee.2$frame$`scale(sqrt(AHM))`) # Sqrt most improves mean structure
plotResiduals(simulateResiduals(m.twee.2), m.twee.2$frame$`scale(log(pre_understory))`) # log most effectively improves the mean structure

### 3.5.4 model reduction --- NO SPLINES ----

attr(terms(m.twee.2), "term.labels")

View(
  candidate_models_table(m.twee.2,
                         "scale(sqrt(AHM)):treatment", "scale(log(pre_understory))", "meas_seq")
) # dropping interaction is best as long as sensitivity checks are done.

understory <- glmmTMB(understory ~ scale(sqrt(AHM)) + treatment + scale(log(pre_understory)) + meas_seq + 
                    (1 | location/rep),
                    family = tweedie(link = "log"),
                    data = C)

summary(understory)

### 3.5.5 understory carbon analysis ----
# TO DO: DECIDE WHETHER WE'RE USING THE SPLINE MODEL OR NOT! BEOFRE ANY ANALYSIS IS DONE!
# Marginal means averaged over distribution of AHM
understory.emm <- emmeans(understory, ~ treatment)
pairs(understory.emm)

pwpm(understory.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)

eff_size(understory.emm)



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
              se = FALSE) # noticeable decerase with AHM, especially in 1y-post.

car::vif(lm(debris ~ scale(AHM) * treatment + pre_debris, data = C), type = 'predictor') # nothing > 1.1

### 3.6.2 candidate models -----------------------------------------------------

m.Gam <- glmmTMB(debris ~ scale(AHM) * treatment + scale(pre_debris) + meas_seq + 
                   (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

hist(log(C$debris), breaks=30)
qqnorm(log(C$debris))
qqline(log(C$debris))
shapiro.test(log(C$debris)) # p-value = 0.5693
#if variance is even we could use gaussian(link = "log")?
#when tested, this is much worse than the lognormal() family

m.logN <- glmmTMB(debris ~ scale(AHM) * treatment + scale(pre_debris) + meas_seq + 
                    (1 | location/rep),
                  family = lognormal(link = "log"),
                  data = C,
                  REML = FALSE)

m.twee <- glmmTMB(debris ~ scale(AHM) * treatment + scale(pre_debris) + meas_seq + 
                    (1 | location/rep),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE) # NOPE

### 3.6.3 validation ----
# m.logN, m.Gam

performance::check_collinearity(m.Gam, interaction = FALSE)

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # Gam looks great

sim.Gam <- simulateResiduals(m.Gam) # passes KS but quantile deviations are worse.
sim.logN <- simulateResiduals(m.logN) # fails KS but better quantile deviations

plot(sim.Gam)

testCategorical(sim.logN, catPred = m.logN$frame$treatment)
testDispersion(sim.Gam) # logN is maybe a bit better
testOutliers(sim.logN)

plotResiduals(sim.Gam, m.Gam$frame$`scale(AHM)`) #combined adjusted quantile test significant for both.
plotResiduals(sim.Gam, m.Gam$frame$`scale(pre_debris)`) #Gam is better but still has lower-quantile 

### 3.6.4 Refit m.Gam with a quadratic term ----

m.Gam.2 <- glmmTMB(debris ~ scale((AHM)^2) * treatment + scale(pre_debris) + meas_seq + 
                     (1|location/rep),
                   family = Gamma(link="log"),
                   data = C,
                   REML = FALSE)

sim.Gam.2 <- simulateResiduals(m.Gam.2)
plot(sim.Gam.2)
plotResiduals(sim.Gam.2, m.Gam.2$frame$`scale(AHM)`)

### 3.6.5 model reduction and REML-fit ----

candidate_models_table(m.Gam.2, "scale((AHM)^2):treatment", "scale(pre_debris)", "meas_seq") # dropping interaction is best as long as sensitivity checks are done.

debris <- update(m.Gam.2, . ~ . - scale((AHM)^2):treatment)

anova(m.Gam.2, debris) # significant; support for retaining the interaction term.

debris <- glmmTMB(debris ~ scale((AHM)^2) * treatment + scale(pre_debris) + meas_seq + 
                    (1|location/rep),
                  family = Gamma(link="log"),
                  data = C)

summary(debris)

### 3.6.6 debris carbon analysis ----

# Marginal means averaged over distribution of AHM
debris.emm <- emmeans(debris, ~ treatment)
pairs(debris.emm)

pwpm(debris.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)

eff_size(shannon.tot.emm)


## 3.7 Belowground Total -------------------------------------------------------

### 3.7.1 visualization ----
boxplot(C$below_total) 

hist(C$below_total, breaks=30) # moderately right skewed
summary(C$below_total) # no zeros!!!

explore_variables(C, "below_total", c("AHM","canopy", "retention", "pre_below_total", "roots", "ff", "soil_min", "live_trees", "total"))
# Appears more correlated to live_trees, roots, soil_min than to ff. 
# Decreases big-time with AHM.
# increases moderately with retention and has a u-shaped curve with canopy.

ggplot(aes(x = AHM,
           y = below_total,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # noticeable decerase with AHM, especially in 1y-post.

car::vif(lm(below_total ~ scale(AHM) * treatment + pre_below_total, data = C), type = 'predictor') # nothing > 1.1

# Evaluating log-transformation and gaussian distributions
hist(log(C$below_total), breaks=30)
shapiro.test(log(C$below_total)) # p = 0.06775, no rejecting hypothesis that data is drawn from normal.

### 3.7.2 candidate models -----------------------------------------------------

m.Gam <- glmmTMB(below_total ~ scale(AHM) * treatment + scale(pre_below_total) + meas_seq + (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

m.logN <- glmmTMB(below_total ~ scale(AHM) * treatment + scale(pre_below_total) + meas_seq + (1 | location/rep),
                  family = lognormal(link = "log"),
                  data = C,
                  REML = FALSE) #lognormal() better than gaussian w log link.

m.twee <- glmmTMB(below_total ~ scale(AHM) * treatment + scale(pre_below_total) + meas_seq + (1 | location/rep),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)

### 3.7.3 validation ----
# m.logN, m.Gam, m.twee

performance::check_collinearity(m.twee, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # Gam looks cleaner/less outlier affected than logN

sim.logN <- simulateResiduals(m.logN) 
sim.Gam <- simulateResiduals(m.Gam)
sim.twee <- simulateResiduals(m.twee) 

plot(sim.twee) # All are satisfactory, gamma has biggest p values and flattest DHARMa vs predicted residuals. Ditching twee

testCategorical(sim.logN, catPred = m.logN$frame$treatment) 
testDispersion(sim.Gam) # logN is maybe a bit better
testOutliers(sim.Gam) # Gam handles outliers better

plotResiduals(sim.logN, m.logN$frame$`scale(AHM)`) #logN are significant.
plotResiduals(sim.logN, m.logN$frame$`scale(pre_below_total)`) # Gam and logN is significant <- fix Gam

### 3.7.4 Refit m.Gam with a sqrt term ----

m.Gam.2 <- glmmTMB(below_total ~ scale(sqrt(AHM)) * treatment + scale(pre_below_total) + meas_seq + 
                     (1|location/rep),
                   family = Gamma(link="log"),
                   data = C,
                   REML = FALSE)

sim.Gam <- simulateResiduals(m.Gam.2)
plotResiduals(sim.Gam, m.Gam.2$frame$`scale(pre_below_total)`)

### 3.7.5 model reduction and REML-fit ----

attr(terms(m.Gam.2), "term.labels")

View(
  candidate_models_table(m.Gam.2, "scale(sqrt(AHM)):treatment", "scale(pre_below_total)","meas_seq")
)

below.total <- glmmTMB(below_total ~ scale(sqrt(AHM)) + treatment + scale(pre_below_total) + meas_seq + 
                         (1|location/rep),
                       family = Gamma(link="log"),
                       data = C)

anova(m.Gam.2, below.total)

summary(below.total)

### 3.7.6 below_total carbon analysis ----

# Marginal means averaged over distribution of AHM
below_total.emm <- emmeans(below.total, ~ treatment)
pairs(below.total.emm)

pwpm(below.total.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)

eff_size(shannon.tot.emm)

## 3.8 Roots -------------------------------------------------------

### 3.8.1 visualization ----
boxplot(C$roots) 

hist(C$roots, breaks=30) # right skew and upper outliers
summary(C$roots) # zeros

explore_variables(C, "roots", c("AHM","canopy", "retention", "pre_roots", "below_total", "ff", "soil_min", "live_trees", "total"))
# Negative with AHM, fairly strong
# Positive contribution to below_total and total
# Positive correlation with pre_roots and live_trees
# root C incr with retention (and canopy) slightly.

ggplot(aes(x = AHM,
           y = roots,
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # noticeable decerase with AHM, both yr.

car::vif(lm(roots ~ scale(AHM) * treatment + pre_roots, data = C), type = 'predictor') 

# Evaluating log-transformation and gaussian distributions
hist(log(C$roots), breaks=30)
shapiro.test(log(C$roots)) # NA, hist is garbage. 

### 3.8.2 candidate models -----------------------------------------------------
#compatible is tweedie and ziGamma due to presence of zeros

m.ziG <- glmmTMB(roots ~ scale(AHM) * treatment + scale(pre_roots) + meas_seq + (1|location/rep),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(roots ~ scale(AHM) * treatment + scale(pre_roots) + meas_seq + (1 | location/rep),
                  family = tweedie(link = "log"),
                  dispformula = ~ treatment,
                  data = C,
                  REML = FALSE)

### 3.8.3 validation ----
# m.ziG, m.twee

performance::check_collinearity(m.ziG, interaction = FALSE)

# linear residuals examination:
hist(resid(m.ziG), breaks = 30, main = "Residual Distribution", col = "lightblue") # ziG looks a little less outlier-affected than logN

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee) # clear winner

plot(sim.twee) # All are satisfactory, gamma has biggest p values and flattest DHARMa vs predicted residuals. Ditching twee

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # significant test for homogeneity of variances, ziG actually does better.
testDispersion(sim.twee)
testOutliers(sim.twee) 

# Address the homog variance
tapply(residuals(sim.twee, type = "response"), m.twee$frame$treatment, sd) # fix by varying the model dispersion parameter by treatment.

### 3.8.4 model reduction and REML-fit ----

attr(terms(m.twee), "term.labels")

View(
  candidate_models_table(m.twee, "scale(AHM):treatment", "scale(pre_roots)", "meas_seq")
)

drop.interaction.meas <- update(m.twee, . ~ . - scale(AHM):treatment - meas_seq)
drop.ineraction <- update(m.twee, . ~ . - scale(AHM):treatment)

anova(drop.ineraction, drop.interaction.meas)

roots <- glmmTMB(roots ~ scale(AHM) + treatment + scale(pre_roots) + (1 | location/rep),
                 family = tweedie(link = "log"),
                 dispformula = ~ treatment,
                 data = C)

anova(m.Gam.2, roots)

summary(roots)

### 3.8.6 roots carbon analysis ----

# Marginal means averaged over distribution of AHM
roots.emm <- emmeans(roots, ~ treatment)
pairs(roots.emm)

pwpm(roots.emm)

# Marginal roots means by treatment at a *specific* AHM

roots.emm <- emmeans(
  roots,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)

eff_size(roots.emm)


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

# Evaluating log-transformation and gaussian distributions
hist(log(C$ff), breaks=30)
shapiro.test(log(C$ff)) # not normal!

### 3.9.2 candidate models -----------------------------------------------------
# good candidate for a small modifier due to the singular zero

m.ziG <- glmmTMB(ff ~ scale(AHM) * treatment + scale(pre_ff) + meas_seq + (1|location/rep),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(ff ~ scale(AHM) * treatment + scale(pre_ff) + meas_seq + (1 | location/rep),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)


m.Gam <- glmmTMB((ff + 0.001) ~ scale(AHM) * treatment + scale(pre_ff) + meas_seq + (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)


m.logN <- glmmTMB((ff + 0.001) ~ scale(AHM) * treatment + scale(pre_ff) + meas_seq + (1|location/rep),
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

plot(sim.twee)


testCategorical(sim.Gam, catPred = m.Gam$frame$treatment) # all are good
testDispersion(sim.ziG) # Gam has the lowest pvalue
testOutliers(sim.Gam) 


plotResiduals(sim.Gam, m.Gam$frame$`scale(AHM)`) # twee is best
plotResiduals(sim.twee, m.twee$frame$`scale(pre_below_total)`) # all are good

# Selecting tweedie because it makes the most conceptual sense.

### 3.9.4 model reduction and REML-fit ----

attr(terms(m.twee), "term.labels")

View(
  candidate_models_table(m.twee, "scale(AHM):treatment", "scale(pre_ff)", "meas_seq")
)

anova(m.twee, ff) # good support for ditching interaction

ff <- glmmTMB(ff ~ scale(AHM) + treatment + scale(pre_ff) + meas_seq + (1 | location/rep),
                 family = tweedie(link = "log"),
                 data = C)

anova(m.Gam.2, ff)

summary(ff)


### test model without JP rep 1 & 2 controls (they don't make too much a difference on raw data with lm slopes)
C %>% filter(!(location == "JP" & treatment == "control" & rep %in% c(1, 2)))

### 3.9.6 ff carbon analysis ----

# Marginal means averaged over distribution of AHM
ff.emm <- emmeans(ff, ~ treatment)
pairs(ff.emm)

pwpm(ff.emm)

# Marginal ff means by treatment at a *specific* AHM

ff.emm <- emmeans(
  ff,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)

eff_size(ff.emm)






## 3.10 Mineral soil -----------------------------------------------------------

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

# Evaluating log-transformation and gaussian distributions
hist(log(C$soil_min), breaks=30)
shapiro.test(log(C$soil_min)) # fail to reject Null (p = 0.34); data "is" normal

# lognormal, gamma, tweedie

m.Gam <- glmmTMB(soil_min ~ scale(AHM) * treatment + scale(pre_soil_min) + meas_seq + (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

m.logN <- glmmTMB(soil_min ~ scale(AHM) * treatment + scale(pre_soil_min) + meas_seq + (1|location/rep),
                 family = lognormal(),
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(soil_min ~ scale(AHM) * treatment + scale(pre_soil_min) + meas_seq + (1 | location/rep),
                  family = tweedie(),
                  data = C,
                  REML = FALSE) # twee struggling to converge

### 3.10.3 validation ----
# m.Gam, m.logN

performance::check_collinearity(m.Gam, interaction = FALSE)

# linear residuals examination:
hist(resid(m.Gam), breaks = 30, main = "Residual Distribution", col = "lightblue") # Gam looks more balanced?

sim.Gam <- simulateResiduals(m.Gam) # "best", but failing dispersion test and 0.75 quantile deviations.
sim.logN <- simulateResiduals(m.logN)

plot(sim.Gam.2)

testCategorical(sim.Gam, catPred = m.Gam$frame$treatment) # Gam good
testDispersion(sim.Gam) # Gam fails
testOutliers(sim.Gam)  # Gam good

plotResiduals(sim.Gam, m.Gam$frame$`scale(AHM)`) # bad; adding a dispersion formula for AHM improves
plotResiduals(sim.Gam, m.Gam$frame$`scale(pre_below_total)`) # upper is slightly off

# Add a disp formula
m.Gam.2 <- glmmTMB(soil_min ~ scale(AHM) * treatment + scale(pre_soil_min) + meas_seq + (1|location/rep),
                 family = Gamma(link="log"),
                 dispformula = ~ scale(AHM),
                 data = C,
                 REML = FALSE)

sim.Gam.2 <- simulateResiduals(m.Gam.2) # still fails disp test but it's very close. will accept without further transformations.

### 3.10.4 model reduction and REML-fit ----

attr(terms(m.Gam.2), "term.labels")

candidate_models_table(m.Gam, "scale(AHM):treatment", "scale(pre_soil_min)", "meas_seq")
candidate_models_table(m.Gam.2, "scale(AHM):treatment", "scale(pre_soil_min)", "meas_seq")

anova(m.Gam.2, soil.min) # good support for ditching interaction

soil.min <- glmmTMB(soil_min ~ scale(AHM) + treatment + scale(pre_soil_min) + meas_seq + (1|location/rep),
                    family = Gamma(link="log"),
                    dispformula = ~ scale(AHM),
                    data = C,
                    REML = FALSE)

anova(m.Gam.2, soil.min)

summary(soil.min)

# 4. Base C models (by pool) output tables --------------------------------------------

sjPlot::tab_model(total, above.total, below.total, transform = "exp")
sjPlot::tab_model(above.total, live.trees, dead.trees, understory, debris, transform = "exp",
                  pred_labels = c(
                    "(Intercept)",
                    
                    # AHM terms across models
                    "AHM (scaled)",                     # models with scale(AHM)
                    "sqrt(AHM) (scaled)",               # understory model only
                    "AHM² (scaled)",                    # debris model only: scale((AHM)^2)
                    
                    # Treatment levels
                    "Seed tree",
                    "30% retention",
                    "60% retention",
                    "Control",
                    
                    # Pre-response covariates (each model has a different one)
                    "Pre above-total (scaled)",
                    "Pre live trees (scaled)",
                    "Pre dead trees (scaled)",
                    "Pre understory (log-transformed, scaled)",
                    "Pre debris (scaled)",
                    
                    # Measurement sequence
                    "Measurement sequence [2]",
                    
                    # Interactions with linear AHM (for first 4 models)
                    "AHM × seed tree",
                    "AHM × 30% retention",
                    "AHM × 60% retention",
                    "AHM × control",
                    
                    # Debris model interactions using AHM²
                    "AHM² × seed tree",
                    "AHM² × 30% retention",
                    "AHM² × 60% retention",
                    "AHM² × control"
                  )
)

sjPlot::tab_model(below.total, roots, forest.floor, soil.min, transform = "exp")


