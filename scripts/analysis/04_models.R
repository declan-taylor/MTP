# FINAL MODELS ----------------------------------------------------------------
#' @description Batch-loads all final carbon and vegetation models into the
#'   global environment. Models are sourced from vegAnalysis.R and
#'   carbonAnalysis.R. Test/candidate models (m.Gam, m.ziG, etc.)
#'   are excluded, only descriptively-named final models are retained here.
#'
#' @Author Declan Taylor

# 1. Setup --------------------------------------------------------------------

library(glmmTMB)
library(DHARMa)
library(emmeans)
library(here)

## 1.1 Load data ----
source("./scripts/analysis/02_vegData.R") 
source("./scripts/analysis/03_carbonData.R") 

## 1.2 Prep carbon data ----
C <- left_join(
  filter(groupedC, meas_seq != 0, treatment != "control"),
  groupedC |>
    filter(meas_seq == 0) |>
    rename_with(~ paste0("pre_", .x), roots:total) |>
    select(-c(meas_seq, year, canopy)),
  by = c("location", "rep", "treatment", "retention", "NFI_id", "AHM")
)

## 1.3 Prep vegetation data ----
shannon  <- dplyr::filter(shannon,  treatment != "control")
richness <- dplyr::filter(richness, treatment != "control")
pctCov   <- dplyr::filter(pctCov,   treatment != "control")


# 2. Carbon models ------------------------------------------------------------

## 2.1 Total carbon ----
totalC <- glmmTMB(total ~ year * treatment * scale(AHM) + scale(pre_total) +
                   (1|location/NFI_id),
                 family = Gamma(link = "log"),
                 data = C)

## 2.2 Aboveground total ----
above.total <- glmmTMB(above_total ~ year * treatment * scale(AHM) + scale(pre_above_total) +
                         (1|location:rep) + (1|location:rep:NFI_id),
                       family = Gamma(link = "log"),
                       data = C)

## 2.3 Live trees ----
live.trees <- glmmTMB(live_trees ~ year * treatment * scale(AHM) + scale(pre_live_trees) +
                        (1|location:rep) + (1|location:rep:NFI_id),
                      family = tweedie(link = "log"),
                      data = C)

## 2.4 Dead trees ----
dead.trees <- glmmTMB(dead_trees ~ year * treatment * scale(AHM) + scale(pre_dead_trees) +
                        (1|location:rep:NFI_id),
                      family = ziGamma(link = "log"),
                      ziformula = ~ 1,
                      data = C)

## 2.5 Understory ----
understory <- glmmTMB(understory ~ year * treatment * scale(AHM) + scale(pre_understory) +
                        (1|location/rep/NFI_id),
                      family = tweedie(link = "log"),
                      data = C)

## 2.6 Debris ----
debris <- glmmTMB(debris ~ year * treatment * scale(AHM) + scale(pre_debris) +
                    (1|location/rep/NFI_id),
                  family = Gamma(link = "log"),
                  data = C)

## 2.7 Belowground total ----
below.total <- glmmTMB(below_total ~ year * treatment * scale(AHM) + scale(pre_below_total) +
                         (1|location/rep:NFI_id),
                       family = Gamma(link = "log"),
                       data = C)

## 2.8 Roots ----
roots <- glmmTMB(roots ~ year * treatment * scale(AHM) + scale(pre_roots) +
                   (1|location/rep:NFI_id),
                 family = tweedie(link = "log"),
                 data = C)

## 2.9 Forest floor ----
ff <- glmmTMB(ff ~ year * treatment * scale(AHM) + scale(pre_ff) +
                (1|location/rep:NFI_id),
              family = tweedie(link = "log"),
              data = C)

## 2.10 Mineral soil ----
soil.min <- glmmTMB(soil_min ~ year * treatment * scale(AHM) + scale(pre_soil_min) +
                      (1|location/rep),
                    family = Gamma(link = "log"),
                    data = C)


# 3. Shannon models -----------------------------------------------------------

## 3.1 Total shannon ----
total.shannon <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) +
                           (1|location/replicate/NFI_id),
                         family = lognormal(link = "log"),
                         ziformula = ~ 1,
                         data = shannon)

## 3.2 Tree shannon ----
tree.shannon <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + 
                          (1|location/replicate/NFI_id),
                        data = shannon,
                        family = tweedie(link = "log"),
                        ziformula = ~ 1)

## 3.3 Shrub shannon ----
shrub.shannon <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) +
                           (1|location/replicate/NFI_id),
                         family = tweedie(link = "log"),
                         ziformula = ~ 1,
                         data = shannon)

## 3.4 Herb shannon ----
herb.shannon <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) +
                          (1|location/replicate),
                        family = tweedie(link = "log"),
                        data = shannon)

## 3.5 Bryoid shannon ----
bryoid.shannon <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) +
                            (1|location/replicate),
                          family = tweedie(link = "log"),
                          data = shannon)

## 3.6 Understory shannon ----
understory.shannon <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + 
                                (1|location/replicate/NFI_id),
                         data = shannon,
                         family = skewnormal(link = "identity"))

# 4. Richness models ----------------------------------------------------------

## 4.1 Total richness ----
total.richness <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) +
                            (1|location/replicate/NFI_id),
                          family = gaussian(),
                          data = richness)

## 4.2 Tree richness ----
tree.richness <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) +
                           (1|location/replicate),
                         family = compois(link = "log"),
                         data = richness)

## 4.3 Shrub richness ----
shrub.richness <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) +
                            (1|location) + (1|location:replicate:NFI_id),
                          family = compois(link = "log"),
                          data = richness)

## 4.4 Herb richness ----
herb.richness <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) +
                           (1|location/replicate/NFI_id),
                         family = poisson(link = "log"),
                         data = richness)

## 4.5 Bryoid richness ----
bryoid.richness <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) +
                             (1|location/replicate/NFI_id),
                           family = nbinom1(link = "log"),
                           data = richness)


## 4.6 Understory richness
understory.richness <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + 
                                 (1|location:replicate/NFI_id),
                          data = richness,
                          family = gaussian())

# 5. Percent cover models -----------------------------------------------------

## 5.1 Total percent cover ----
total.pctCov <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) +
                          (1|location/replicate/NFI_id),
                        family = lognormal(link = "log"),
                        ziformula = ~ 1,
                        data = pctCov)

## 5.2 Tree percent cover ----
tree.pctCov <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) +
                         (1|location/replicate/NFI_id),
                       family = tweedie(link = "log"),
                       data = pctCov)

## 5.3 Shrub percent cover ----
shrub.pctCov <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) +
                          (1|location),
                        family = tweedie(link = "log"),
                        data = pctCov)

## 5.4 Herb percent cover ----
herb.pctCov <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) +
                         (1|location/replicate),
                       family = tweedie(link = "log"),
                       data = pctCov)

## 5.5 Bryoid percent cover ----
bryoid.pctCov <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) +
                           (1|location/replicate/NFI_id),
                         family = tweedie(link = "log"),
                         data = pctCov)

## 5.6 Understory percent cover
understory.pctCov <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + 
                          (1|location/replicate/NFI_id),
                        data = pctCov,
                        family = tweedie(link = "log"))

# -----------------------------------------------------------------------------
# End of script. 28 models loaded:
# totalC, above.total, live.trees, dead.trees, understory, debris, below.total, roots, ff, soil.min, total.shannon, tree.shannon, shrub.shannon, herb.shannon, bryoid.shannon, understory.shannon, total.richness, tree.richness, shrub.richness, herb.richness, bryoid.richness, understory.richness, total.pctCov, tree.pctCov, shrub.pctCov, herb.pctCov, bryoid.pctCov, understory.pctCov