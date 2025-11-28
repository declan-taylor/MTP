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

library(lattice)
library(gt)
library(glmmTMB)
library(performance)
library(DHARMa)
library(emmeans)

## 1.1 Load function  ----
## From Zuur 2016 to make a plot for examining covariates
explore_variables <- function(data, response_var_as_string, var_list){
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

#  ——————————————---------------------------------------------------------------
# 2. Carbon tables  -----------------------------------------------------------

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
# 3. Carbon models  -----------------------------------------------------------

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

  candidate_models_table <- function(model, return_models = FALSE) {
    # ---- fixed-effect detection
    tt <- attr(terms(model), "term.labels")
    term_map <- c(
      interaction = "scale(AHM):treatment",
      pre         = "scale(pre_live_trees)",
      meas        = "meas_seq"
    )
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
  
  #candidate_models_safe <- function(model, return_models = FALSE) {
    # ---- fixed-effect detection
    tt <- attr(terms(model), "term.labels")
    term_map <- c(
      interaction = "scale(AHM):treatment",
      pre         = "scale(pre_live_trees)",
      meas        = "meas_seq"
    )
    present <- term_map[term_map %in% tt]
    
    # ---- all combinations of drops
    term_sets <- unlist(
      lapply(0:length(present), function(k) {
        combn(present, k, simplify = FALSE)
      }),
      recursive = FALSE
    )
    
    # ---- name helper 
    name_from_terms <- function(terms) {
      if (length(terms) == 0) return("full")
      keys <- names(term_map)[match(terms, term_map)]
      paste(c("drop", keys), collapse = ".")
    }
    
    # ---- update helper 
    drop_terms <- function(model, drops) {
      if (length(drops) == 0) return(model)
      update(model, as.formula(paste(". ~ . -", paste(drops, collapse = " - "))))
    }
    
    # ---- fit all models with error handling 
    fit_one <- function(drops) {
      nm <- name_from_terms(drops)
      fit <- tryCatch(
        drop_terms(model, drops),
        error = function(e) return(NULL)
      )
      list(name = nm, fit = fit)
    }
    
    fits <- lapply(term_sets, fit_one)
    
    # ---- extract convergence info 
    model_names <- sapply(fits, `[[`, "name")
    model_list  <- lapply(fits, `[[`, "fit")
    
    # Identify non-converged or failed fits
    converged <- sapply(model_list, function(m) {
      if (is.null(m)) return(FALSE)
      ll <- tryCatch(logLik(m), error = function(e) NA)
      if (is.na(ll)) return(FALSE)
      TRUE
    })
    
    # ---- compute AIC, K, AICc only for converged models 
    safe_AIC <- function(m) if (!is.null(m)) AIC(m) else NA
    safe_K   <- function(m) if (!is.null(m)) attr(logLik(m), "df") else NA
    
    AIC_vals <- sapply(model_list, safe_AIC)
    K_vals   <- sapply(model_list, safe_K)
    
    n <- nrow(model.frame(model))
    AICc_vals <- AIC_vals + (2 * K_vals * (K_vals + 1)) / (n - K_vals - 1)
    
    # Replace invalid AICc with NA
    AICc_vals[!converged] <- NA
    
    # ---- deltaAICc, weights, evidence ratios only for converged 
    if (any(converged)) {
      deltaAICc <- AICc_vals - min(AICc_vals[converged])
      rel_lik   <- exp(-0.5 * deltaAICc)
      weights   <- rel_lik / sum(rel_lik, na.rm = TRUE)
      # evidence ratio: best model weight / weight_i
      best_idx  <- which.min(deltaAICc[converged])
      best_name <- names(which(converged))[best_idx]
      ER <- weights[model_names == best_name] / weights
    } else {
      deltaAICc <- rep(NA, length(model_list))
      weights   <- rep(NA, length(model_list))
      ER        <- rep(NA, length(model_list))
    }
    
    # Non-converged → NA everywhere but note in comment column
    status <- ifelse(converged, "ok", "nonconverged")
    
    # ---- assemble tibble 
    AIC_table <- dplyr::tibble(
      model = model_names,
      status = status,
      K = K_vals,
      AIC = AIC_vals,
      AICc = AICc_vals,
      deltaAICc = deltaAICc,
      weight = weights,
      evidence_ratio = ER
    ) %>%
      dplyr::arrange(AICc)
    
    if (return_models) {
      return(list(table = AIC_table, models = model_list))
    } else {
      return(AIC_table)
    }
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

check_model(m.logN)
performance::check_collinearity(m.logN, interaction = FALSE)

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # logN looks the best, the other two are outlier-affected.

sim.Gam <- simulateResiduals(m.Gam)
sim.N <- simulateResiduals(m.N)
sim.logN <- simulateResiduals(m.logN)

plot(sim.logN) # mGam the best

testCategorical(sim.logN, catPred = m.logN$frame$treatment) #all pass
testDispersion(m.logN) # std normal is worst
testOutliers(sim.logN) # Gam & logN are the best

# Go with gamma as it better suits glmm philosophy.

### 3.1.4 model reduction and REML-fit ----

View(candidate_models_table(m.Gam)) #drop_interaction is best as long as sensitivity checks are done.

total <- glmmTMB(total ~ scale(AHM) * treatment + scale(pre_total) + meas_seq + 
                   (1|location/rep),
                 family = Gamma(link="log"),
                 data = C)

summary(total)

### 3.1.5 total carbon analysis ----

# Marginal means averaged over distribution of AHM
above.total.emm <- emmeans(total, ~ treatment)
pairs(above.total.emm)

pwpm(above.total.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)


## 3.2 Aboveground total  -------------------------------------------------------------

### 3.2.1 visualization ----
boxplot(C$above_total) # some outliers, one particularly high, but real.

hist(C$above_total, breaks=30) # very zero inflated. data's whack.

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

# Gamma + ZI
m.ziG <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) + 
                       meas_seq + (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 ziformula = ~ 1,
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
                           data = C,
                           REML = FALSE)

### 3.2.3 validation ----
#m.twee, m.logN, m.ziG

check_model(m.twee)
performance::check_collinearity(m.twee, interaction = FALSE)

# linear residuals examination:
hist(resid(m.ziG), breaks = 30, main = "Residual Distribution", col = "lightblue")

sim.twee <- simulateResiduals(m.twee)
sim.ziG <- simulateResiduals(m.ziG)
sim.logN <- simulateResiduals(m.logN)

plot(sim.logN) # tweedie is best of the three

testCategorical(sim.twee, catPred = live.trees.twee$frame$treatment) #logN fails
testDispersion(sim.logN) # logN best, ziG worst
testOutliers(sim.logN)

### 3.2.4 model reduction and REML-fit ----

View(candidate_models_table(m.twee)) #full and drop.meas are indistinguishable.

above.total <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) 
                       + meas_seq + (1 | location/rep),
                       family = tweedie(link="log"),
                       data = C)

anova(m.twee, above.total, test = "LRT") # p-value = 0.07. Weak, non-significant support for meas_seq.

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

check_model(m.twee)
performance::check_collinearity(m.twee, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue")

sim <- simulateResiduals(m.twee)
plot(sim)

testCategorical(sim, catPred = m.twee$frame$treatment)
testDispersion(sim) # underdispersed
testOutliers(sim)

### 3.3.4 model REML-fit ----

live.trees <- glmmTMB(live_trees ~ scale(AHM) * treatment + scale(pre_live_trees) + (1 | location/rep),
                           family = tweedie(link="log"),
                           data = C,
                           REML = TRUE)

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
           colour = meas_seq,
           group = meas_seq),
       data = C)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # more carbon year 2 than 1, decreases with AHM.

car::vif(lm(dead_trees ~ scale(AHM) * treatment + pre_dead_trees, data = C), type = 'predictor') # nothing > 2.1

### 3.4.2 candidate models -----------------------------------------------------

# Gamma, pretty good shape match?
m.Gam <- glmmTMB(dead_trees ~ scale(AHM) * treatment + scale(pre_dead_trees) + meas_seq + 
                   (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

# log-normalized gaussian to address right-skew 
m.logN <- glmmTMB(dead_trees ~ scale(AHM) * treatment + scale(pre_dead_trees) + meas_seq +
                    (1 | location/rep),
                  data = C,
                  family = lognormal(link = "log"),
                  REML = FALSE)
# non-log normalized for comparison
m.N <- glmmTMB(dead_trees ~ scale(AHM) * treatment + scale(pre_dead_trees) + meas_seq +
                 (1 | location/rep),
               data = C,
               family = gaussian(),
               REML = FALSE)

# Tweedie, just spinning it's wheels / timing out.
m.twee <- glmmTMB(dead_trees ~ scale(AHM) * treatment + scale(pre_dead_trees) + meas_seq + 
                    (1 | location/rep),
                  family = tweedie(),
                  data = C,
                  REML = FALSE)

### 3.4.3 validation ----
# m.logN, m.N, m.Gam

check_model(m.logN)
performance::check_collinearity(m.logN, interaction = FALSE)

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # logN looks the best, the other two are outlier-affected.

sim.Gam <- simulateResiduals(m.Gam)
sim.N <- simulateResiduals(m.N)
sim.logN <- simulateResiduals(m.logN)

plot(sim.logN) # mGam the best

testCategorical(sim.logN, catPred = m.logN$frame$treatment) #all pass
testDispersion(m.logN) # std normal is worst
testOutliers(sim.logN) # Gam & logN are the best

# Go with gamma as it better suits glmm philosophy.

### 3.4.4 model reduction and REML-fit ----

View(candidate_models_table(m.Gam)) #drop_interaction is best as long as sensitivity checks are done.

dead_trees <- update(m.Gam, . ~ . - scale(AHM):treatment)

summary(dead_trees)

### 3.4.5 dead_trees carbon analysis ----

# Marginal means averaged over distribution of AHM
above.dead_trees.emm <- emmeans(dead_trees, ~ treatment)
pairs(above.dead_trees.emm)

pwpm(above.dead_trees.emm)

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
summary(C$understory) #   Min.  0.0000 1st Qu.   0.1733 Median     0.6664 Mean  7.0793 3rd Qu.   3.2283  Max. 468.9519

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
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee looks better than ziG

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)
sim.logN <- simulateResiduals(m.logN)

plot(sim.ziG) # twee does better on dispersion test but similar to zi.G; logN is absolute garbage.

testCategorical(sim.twee, catPred = m.logN$frame$treatment)
testDispersion(sim.ziG) # twee is a bit better
testOutliers(sim.ziG) # ziG has none; twee has one on the high end.

# What is up with the quantile deviations?
plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`)
plotResiduals(sim.twee, m.twee$frame$treatment)
plotResiduals(sim.twee, m.twee$frame$`scale(pre_understory)`)
plotResiduals(sim.twee, m.twee$frame$meas_seq)

# There is a polynomial shape in the continuous vars not being captured. 

### 3.5.4 model reduction and REML-fit ----

candidate_models_table(m.twee) #drop_interaction is best as long as sensitivity checks are done.

understory <- update(m.Gam, . ~ . - scale(AHM):treatment)

summary(understory)

### 3.5.5 understory carbon analysis ----

# Marginal means averaged over distribution of AHM
above.understory.emm <- emmeans(understory, ~ treatment)
pairs(above.understory.emm)

pwpm(above.understory.emm)

# Marginal live_tree means by treatment at a *specific* AHM

live.trees.emm <- emmeans(
  live.trees.twee,
  ~ treatment | AHM,
  at = list(AHM = c(20, 30, 40))
)


eff_size(shannon.tot.emm)


eff_size(shannon.tot.emm)