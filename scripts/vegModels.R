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

## 1.1 Load data ----
source("./scripts/vegData.R")
# Drop RF replicate 4, since there are no pre-measurements at it.
shannon <- filter(shannon, 
                  !(location == "RF" & replicate == 4)) # Removing the site with incomplete prelogging measurements
richness <- filter(richness,
                   !(location =="RF" & replicate == 4))



# 2. TOTAL  ------------------------------------------------------------------

## 2.1 shannon ----

total.shannon <- glmmTMB(TOTAL ~ scale(AHM) + treatment + preTOTAL + meas_seq + (1|location/replicate),
                         data = shannon,
                         family = gaussian(),
                         REML = FALSE,
                         na.action = "na.fail")

summary(total.shannon)
car::Anova(total.shannon)

## 2.2 richness ----
# Long term we may want to explore a better, count specific distribution for this data. The model is SINGULAR.

total.richness <- glmmTMB(TOTAL ~ scale(AHM) * treatment + preTOTAL + meas_seq + (1|location/replicate),
                          data = richness,
                          family = gaussian(),
                          REML = FALSE,
                          na.action = "na.fail")

summary(total.richness)
car::Anova(total.richness)

## 2.3 model means ----

shannon.tot.emm <- emmeans(total.shannon, ~ treatment)
pairs(shannon.tot.emm)

# Significance matrix (p-values in upper triangle, differences in lower):
pwpm(shannon.tot.emm)

# Effect sizes, maybe lets not go this route.
eff_size(shannon.tot.emm)



# 3. BY vegGROUP --------------------------------------------------------------

vegGroup.shannon <- glmmTMB(shannon ~ relevel(vegGroup, ref = "TREE") + treatment + scale(AHM) + pre_shannon + meas_seq + (1|location/replicate),
                            data = veg_long,
                            family = tweedie(link = "log"), # compound Poisson–gamma distribution, a case of the Tweedie 
                            start=list(psi=qlogis(1.2 - 1)), 
                            map = list(psi=factor(NA)),
                            ziformula = ~ meas_seq + pre_shannon,
                            REML = FALSE,
                            na.action = "na.fail")

vegGroup.richness <- glmmTMB(richness ~ relevel(vegGroup, ref = "TREE") + treatment * scale(AHM) + pre_richness + meas_seq + (1|location/replicate),
                               data = veg_long,
                               family = nbinom1(link = "log"),
                               ziformula = ~ 1,
                               dispformula = ~ 1,
                               REML = FALSE,
                               na.action = "na.fail")


# 4. TREE --------------------------------------------------------------

tree.shannon <- glmmTMB(TREE ~ scale(AHM) * treatment + preTREE + (1|location/replicate), 
                             data = shannon,
                             family = tweedie(link = "log"),
                             start=list(psi=qlogis(1.3 - 1)), 
                             map = list(psi=factor(NA)),
                             ziformula = ~ treatment,
                             na.action = "na.fail")

tree.richness <- glmmTMB(TREE ~ scale(AHM) + treatment + meas_seq + preTREE + (1|location/replicate),
                         data = richness,
                         family = compois(link = "log"),
                         REML = FALSE,
                         na.action = "na.fail")

# 5. SHRUBS ------------------------------------------------------------------

shrub.shannon <- glmmTMB(SHRUB ~ scale(AHM) * treatment + preSHRUB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = tweedie(link = "log"),
                              #start=list(psi=qlogis(1.3 - 1)), 
                              #map = list(psi=factor(NA)),
                              ziformula = ~ 1,
                              na.action = "na.fail")

shrub.richness <- glmmTMB(SHRUB ~ scale(AHM) * treatment + preSHRUB + meas_seq + (1|location/replicate),
                          data = richness,
                          family = compois(link = "log"),
                          REML = FALSE,
                          na.action = "na.fail")


# 6. HERBS -------------------------------------------------------------------

herb.shannon <- glmmTMB(HERB ~ scale(AHM) + treatment + preHERB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = skewnormal(link = "identity"),
                              #ziformula = ~ 1,
                              na.action = "na.fail")

herb.richness <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate),
                            data = richness,
                            family = nbinom2(link = "log"),
                            REML = FALSE,
                            na.action = "na.fail")


# 7. BRYOIDS -------------------------------------------------------------------


bryoid.shannon <- glmmTMB(BRYOID ~ scale(AHM) + treatment + preBRYOID + meas_seq + (1|location/replicate), 
                                data = shannon,
                                family = skewnormal(link = "identity"),
                                na.action = "na.fail")

bryoid.richness <- glmmTMB(BRYOID ~ scale(AHM) + treatment + preBRYOID + meas_seq + (1|location/replicate),
                              data = richness,
                              family = nbinom1(link = "log"),
                              ziformula = ~ 1,
                              REML = FALSE,
                              na.action = "na.fail")
