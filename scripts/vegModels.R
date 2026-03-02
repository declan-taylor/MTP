# VEG DATA ANALYSIS -----------------------------------------------------------
#' @Description: The code and notes involved in analyzing the veg data. Because
#' of the odd data distributions, I worked through several models, each with a 
#' different distribution, all before validating and reducing the best fitting 
#' candidate. If you haven't alrady, open the sidebar to navigate this script. 
#' It is reasonably laid out, but very long.

#' @Author Declan Taylor
#' @Date 02 April 2024


# 1. Load packages -------------------------------------------------------------

library(lattice)
library(glmmTMB)
library(performance)
library(DHARMa)
library(emmeans)
library(gtsummary)

## 1.1 Load data ----

source("./scripts/carbonData.R")

shannon <- dplyr::filter(shannon, treatment != "control")
richness <- dplyr::filter(richness, treatment != "control")
pctCov <- dplyr::filter(pctCov, treatment != "control")

## 1.2 Object tracking (1/2) ----

before <- ls()

# 2. TOTAL  ------------------------------------------------------------------

total.shannon <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                         data = shannon,
                         family = lognormal(link = "log"),
                         ziformula = ~ 1)

total.richness <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                          data = richness,
                          family = gaussian())

total.pctCov <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                        data = pctCov,
                        family = lognormal(link = "log"),
                        ziformula = ~ 1) 

# 4. TREE --------------------------------------------------------------

tree.shannon <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                        data = shannon,
                        family = skewnormal(link = "identity"),
                        ziformula = ~ 1,
                        dispformula = ~ treatment)

tree.richness <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                         data = richness,
                         family = compois(link = "log"))

tree.pctCov <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                       data = pctCov,
                       family = tweedie(link = "log"))

# 5. SHRUBS ------------------------------------------------------------------

shrub.shannon <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                         data = shannon,
                         family = tweedie(link = "log"),
                         ziformula = ~ 1)

shrub.richness <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                          data = richness,
                          family = compois(link = "log"))

shrub.pctCov <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location),
                        data = pctCov,
                        family = tweedie(link = "log"))

# 6. HERBS -------------------------------------------------------------------

herb.shannon <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate),
                        data = shannon,
                        family = tweedie(link = "log"))

herb.richness <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                         data = richness,
                         family = poisson(link = "log"))

herb.pctCov <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate),
                       data = pctCov,
                       family = tweedie(link = "log"))

# 7. BRYOIDS -------------------------------------------------------------------


bryoid.shannon <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate),
                          data = shannon,
                          family = tweedie(link = "log"))

bryoid.richness <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                           data = richness,
                           family = nbinom1(link = "log"))

bryoid.pctCov <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                         data = pctCov,
                         family = tweedie(link = "log"))


# 8. Object tracking (2/2) -----------------------------------------------------
modelList <- setdiff(ls(pattern = "\\."), before)
rm(before)

# 9. Model tables --------------------------------------------------------------
#' See `reportChunks.R` for the code to produce model tables; they are rendered
#' inline in report itself so no code is here.


