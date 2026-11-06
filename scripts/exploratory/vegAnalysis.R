# VEG DATA ANALYSIS -----------------------------------------------------------
#' @Description: The code and notes involved in analyzing the veg data. Because
#' of the odd data distributions, I worked through several models, each with a 
#' different distribution, all before validating and reducing the best fitting 
#' candidate. If you haven't already, open the sidebar to navigate this script. 
#' It is reasonably laid out, but very long.

#' @Author Declan Taylor
#' @Date 02 April 2024


# 1. Load packages and data -------------------------------------------------------------

library(lattice)
library(glmmTMB)
library(DHARMa)
#' 06 Nov 2026: updated R and packages.
#' This is DHARMa 0.5.0. For overview type '?DHARMa'. For recent changes, type news(package = 'DHARMa') 
#' Note that the default setting in simulateResiduals was changed to conditional simulations since version 0.5.0. 
#' This is likely to change residual calculations for all hierarchical (in particular random effect) models. 
#' If you want to switch back to the old package version defaults, please use the argument simulateREs = "user-specified" in simulateResiduals(). 
#' For more details, see ?simulateREsiduals.
library(emmeans)

source(here("scripts/analysis/03_carbonData.R")) # carbon data calls veg data and 

shannon <- dplyr::filter(shannon, treatment != "control")
richness <- dplyr::filter(richness, treatment != "control")
pctCov <- dplyr::filter(pctCov, treatment != "control")

#  ——————————————---------------------------------------------------------------
# 2. Shannon models  -----------------------------------------------------------

## 2.1 TOTAL  ------------------------------------------------------------------

### 2.1.1 visualization ----
boxplot(shannon$TOTAL) # Three zero values; they are outliers in the boxplot. Not a big deal.

hist(shannon$TOTAL, breaks=30) # left skewed
ggplot(shannon, aes(x = TOTAL)) + 
  geom_density() + 
  theme_classic() # response variable is slightly left skewed & bimodal
shapiro.test(shannon$TOTAL) # p-value = 0.001713
summary(shannon$TOTAL) # mean = 1.896, includes 0s.
qqnorm(shannon$TOTAL)
qqline(shannon$TOTAL) # small left skew apparent on qqplot; treat as gaussian

explore_variables(shannon, "TOTAL", c("AHM","canopy", "retention", "preTOTAL", "BRYOID", "HERB", "SHRUB", "TREE", "GERMINANT"))

ggplot(aes(x = canopy,
           y = TOTAL,
           colour = meas_seq,
           group = meas_seq),
       data = shannon)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # negative trend with increasing canopy cover in year 2.

### 2.1.2 candidate models -----------------------------------------------------

m.Gaus <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                         data = shannon,
                         family = gaussian(),
                         REML = FALSE)

m.ziG <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                 data = shannon,
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 REML = FALSE)

m.logN <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                  data = shannon,
                  family = lognormal(link = "log"),
                  ziformula = ~ 1,
                  REML = FALSE)

m.twee <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                  data = shannon,
                  family = tweedie(link = "log"),
                  REML = FALSE)


### 2.1.3 validation ----
# m.Gaus, m.logN, m.ziG, m.twee

sim.Gaus <- simulateResiduals(m.Gaus)
sim.ziG <- simulateResiduals(m.ziG) # fails dispersion
sim.twee <- simulateResiduals(m.twee) # fails KS
sim.logN <- simulateResiduals(m.logN) 
# all fail the quantile deviations and combined adjusted quantile test.

plot(sim.Gaus) # heteroskedasticity looks okay
plot(sim.ziG) #nope
plot(sim.logN) # curved but at least not assuming normal data.
plot(m.twee) # no go. 

testCategorical(sim.logN, catPred = m.logN$frame$treatment) 
plotResiduals(sim.Gaus, m.Gaus$frame$`scale(preTOTAL)`) # gaus better on all cont predictors
testResiduals(sim.Gaus) # Gaus residuals looking good
plot(resid(m.Gaus) ~ fitted(m.Gaus), xlab = "Predicted values", ylab = "Normalized residuals")
hist(resid(m.Gaus), breaks = 20) # fairly normal!
shapiro.test(resid(m.Gaus)) # p-value = 0.1743


testDispersion(sim.Gaus) # Gaus slightly better
testOutliers(sim.Gaus) # Gaus good

total.shannon <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                         data = shannon,
                         family = gaussian(link = "identity"))

m0 <- glmmTMB(TOTAL ~ 1 + (1|location/replicate/NFI_id),
              data = shannon,
              family = gaussian(link = "identity"))

anova(m0, total.shannon, test = "LRT") # 4.502e-12 ***

summary(total.shannon)


## 2.2 UNDERSTORY ------------------------------------------------------------------
### 2.2.1 visualization ----

hist(shannon$UNDER, breaks=30) # moderatley left skewed
hist(log(shannon$UNDER), breaks=30) # skew worsens
ggplot(shannon, aes(x = UNDER)) + 
  geom_density() + 
  theme_classic()
range(shannon$UNDER) # [0, 3.46]

### 2.2.2 candidate models & validation ----
m.ziG <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                 data = shannon,
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 REML = FALSE)

m.logN <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                  data = shannon,
                  family = lognormal(link = "log"),
                  ziformula = ~ 1,
                  REML = FALSE)

m.twee <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                  data = shannon,
                  family = tweedie(link = "log"),
                  REML = FALSE)

m.skNrm <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                   data = shannon,
                   family = skewnormal(link = "identity"),
                   REML = FALSE) 
m.Gaus <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                  data = shannon,
                  family = gaussian(link = "identity"),
                  REML = FALSE)


sim.ziG <- simulateResiduals(m.ziG)
sim.logN <- simulateResiduals(m.logN)
sim.twee <- simulateResiduals(m.twee)
sim.skNrm <- simulateResiduals(m.skNrm)
sim.Gaus <- simulateResiduals(m.Gaus)

plot(sim.ziG) # dispersion fails
plot(sim.logN) #fairly good
plot(sim.twee) # KS and outlier fail
plot(sim.skNrm) # convergence issue: non-positive-definite Hessian matrix
plot(sim.Gaus) # a bit of deviation on qq but pretty good

plot(resid(m.Gaus) ~ fitted(m.Gaus), xlab = "Predicted values", ylab = "Normalized residuals")
hist(resid(m.Gaus), breaks = 20) # good; peak is a bit bimodal/spread
shapiro.test(resid(m.Gaus)) # p-value = 0.4161

testCategorical(sim.Gaus, catPred = m.Gaus$frame$treatment)
testDispersion(sim.Gaus)
testOutliers(sim.Gaus)  
plotResiduals(sim.Gaus, rank = TRUE)
plotResiduals(sim.Gaus, m.Gaus$frame$`scale(preUNDER)`) # small, reasonable quantile deviation


### 2.2.3 final model ----
under.shannon <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                                   data = shannon,
                                   family = gaussian(link = "identity"))

m0 <- glmmTMB(UNDER ~ 1 + (1|location/replicate/NFI_id),
              data = shannon,
              family = gaussian(link = "identity"))

anova(m0, under.shannon, test = "LRT") # p = 1.657e-08

summary(under.shannon)


## 2.3 TREES  ------------------------------------------------------------------
### 2.3.1 visualization ----
hist(shannon$TREE, breaks=20) # very right skewed. Zero inflated. Log normal, ziGamma, inverse gaussian?
hist(sqrt(shannon$TREE), breaks = 20) # potentially even worse.

plot(shannon$canopy, shannon$TREE, xlab = "Canopy", 
     ylab = "Shannon")
qqnorm(shannon$TREE)

explore_variables(shannon, "TREE", c("retention", "canopy", "AHM", "preTREE"))

ggplot(data=shannon, aes(scale(AHM), TREE))+geom_point()+geom_smooth()


### 2.3.2 candidate models----

m.twee <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                  data = shannon,
                   family = tweedie(link = "log"),
                    dispformula = ~ treatment,
                  ziformula = ~1,
                   na.action = "na.fail")

m.twee.2 <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                    data = shannon,
                  family = tweedie(link = "log"),
                  ziformula = ~1,
                  na.action = "na.fail")

m.skNrm <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                   data = shannon,
                              family = skewnormal(link = "identity"),
                              ziformula = ~ 1,
                              dispformula = ~ treatment,
                              na.action = "na.fail") #both ziformula and dispform required for convergence.

m.ziG <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(scale(preTREE)) + (1|location/replicate/NFI_id),
                 data = shannon,
                              family = ziGamma(link = "log"),
                              #ziformula = ~ treatment,
                              ziformula = ~ 1,
                              na.action = "na.fail") 


### 2.3.3 validation  ----

sim.twee <- simulateResiduals(m.twee)
sim.twee.2 <- simulateResiduals(m.twee.2)
sim.skNrm <- simulateResiduals(m.skNrm)
sim.ziG <- simulateResiduals(m.ziG)

plot(sim.twee) # quantiles crash towards upper pred end
plot(sim.twee.2) # better than twee w/dispformula
plot(sim.ziG) # significant dispersion
plot(sim.skNrm) # best quantile deviations

AIC(m.twee.2, m.skNrm)

testCategorical(m.skNrm, catPred = m.skNrm$frame$treatment) # skNrm significant Levene (breaks assumption) pre-dist, twee good 
testCategorical(sim.twee.2, catPred = m.twee.2$frame$year)
testDispersion(m.twee.2) # twee.2 impossible to read, skNrm passes
testOutliers(sim.twee.2)  # twee.2, Gam good

plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`) # skNrm MUCH better on AHM. dispformula doesn't help tweedie
plotResiduals(sim.twee, m.twee$frame$`scale(preTREE)`) # 

tree.shannon <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                  data = shannon,
                  family = tweedie(link = "log"),
                  ziformula = ~ 1)

m0 <- glmmTMB(TREE ~ 1 + (1|location/replicate),
              data = shannon,
              family = tweedie(link = "log"),
              ziformula = ~ 1) #won't converge with all REs.

anova(m0, tree.shannon, test = "LRT") # p = 3.084e-06 ***

summary(tree.shannon)

## 2.4 SHRUBS ------------------------------------------------------------------

### 2.4.1 visualization ----

hist(shannon$SHRUB, breaks=20)
hist(sqrt(shannon$SHRUB), breaks=20)
qqnorm((shannon$SHRUB)) # sqrt and log dont help.
qqline(shannon$SHRUB)

explore_variables(shannon, "SHRUB", c("retention", "canopy", "AHM", "preSHRUB"))

### 2.4.2 model ----

m.ziG <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                                data = shannon,
                               family = ziGamma(link = "log"),
                               ziformula = ~ 1)

m.twee <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                              data = shannon,
                              family = tweedie(link = "log"),
                              ziformula = ~ 1,
                              na.action = "na.fail")

m.skNrm <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                                data = shannon,
                               family = skewnormal(link = "identity"),
                               ziformula = ~ 1,
                               na.action = "na.fail") # not converging

### 2.4.3 verification----

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)

plot(sim.ziG) # worse quantiles, better deviation
plot(sim.twee) # significant deviation, bad dispersion / fails KS. Modelling constant zero inflation improves things.

testCategorical(sim.ziG, catPred = m.ziG$frame$year) #ziG worse
testDispersion(sim.twee)
testOutliers(sim.twee)  # Gam good
plotResiduals(sim.twee, rank = TRUE)
plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`) # bad; adding a dispersion formula for AHM worsens
plotResiduals(sim.twee, m.twee$frame$`scale(preSHRUB)`)

shrub.shannon <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                  data = shannon,
                  family = tweedie(link = "log"),
                  ziformula = ~ 1)

m0 <- glmmTMB(SHRUB ~ 1 + (1|location/replicate/NFI_id),
              family = tweedie(link = "log"),
              data = shannon)

anova(m0, shrub.shannon) # p = 2.618e-13 ***

summary(shrub.shannon)

## 2.5 HERBS -------------------------------------------------------------------

### 2.5.1 visualization ----
hist(shannon$HERB, breaks=20)
shapiro.test((shannon$HERB)) # p-value = 4.945e-05
qqnorm(shannon$HERB) # sqrt and log dont help.
qqline(shannon$HERB)
range(shannon$HERB)

ggplot(data = shannon %>% filter(HERB == 0),
       aes(treatment, HERB))+
  geom_bar() # most zeros occur in retention[0:0.3]

explore_variables(shannon, "HERB", c("retention", "canopy", "AHM", "preHERB"))

### 2.5.2 model ----
m.ziG <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                              data = shannon,
                              family = ziGamma(link = "log"), 
                              ziformula = ~ 1)

m.twee <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                              data = shannon,
                             family = tweedie(link = "log"),
                             na.action = "na.fail")

### 2.5.3 validation -----

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)

plot(sim.ziG) # hot garbage
plot(sim.twee) # significant deviation, bad dispersion / fails KS. Modelling constant zero inflation improves things.

# twee is good enough and the residuals in any one category are not particularly bad. Dispesion modelling does not improve the fit.

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # skNrm significant Levene (breaks assumption), twee good 
testCategorical(sim.twee, catPred = m.twee$frame$year)
testDispersion(sim.twee) # skNrm passes
testOutliers(sim.twee)  # Gam good
plotResiduals(sim.twee, rank = TRUE)
plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`) # bad; adding a dispersion formula for AHM worsens
plotResiduals(sim.twee, m.twee$frame$`scale(preHERB)`)

herb.shannon <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate),
                         data = shannon,
                         family = tweedie(link = "log"))

m0 <- glmmTMB(HERB ~ 1 + (1|location/replicate/NFI_id),
              family = tweedie(link = "log"),
              data = shannon)

anova(m0, herb.shannon) # p = 9.806e-11 ***

summary(herb.shannon) # need to drop NFI_id random effect, location on it's own still captures virtually 0 variation.


## 2.6 BRYOIDS -----------------------------------------------------------------

### 2.6.1 visualization ----

hist(shannon$BRYOID, breaks=20) # a ton of zeros
qqnorm((shannon$BRYOID))
qqline(shannon$BRYOID)

explore_variables(shannon, "BRYOID", c("retention", "canopy", "AHM", "preBRYOID"))


### 2.6.2 model ----

# ziGam is probably best but not a good fit, twee was tried but is garbage.

m.ziG <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                                data = shannon,
                                family = ziGamma(link = "log"), #0 inflated gamma
                                ziformula = ~ 1,
                                na.action = "na.fail")
m.twee <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                              data = shannon,
                               family = tweedie(link = "log"),
                            #   ziformula = ~ 1,
                               na.action = "na.fail") 
m.skNrm <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                   data = shannon,
                                family = skewnormal(link = "identity"),
                             #   ziformula = ~ 1, # BETTER WITHOUT ZERO INFLATION
                                na.action = "na.fail")

### 2.6.3 verification ----

sim.ziG <- simulateResiduals(m.ziG)
sim.skNrm <- simulateResiduals(m.skNrm)
sim.twee <- simulateResiduals(m.twee)

plot(sim.ziG) 
plot(sim.skNrm) 
plot(sim.twee) # dHARMA residuals show less of a skew though qqplot is maybe slightly less clean

bryoid.shannon <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate),
                          data = shannon,
                          family = tweedie(link = "log")) # NFI_id is capturing a liminal amount of variance

m0 <- glmmTMB(BRYOID ~ 1 + (1|location/replicate/NFI_id),
              family = tweedie(link = "log"),
              data = shannon)

anova(m0, bryoid.shannon) # p = 0.001199 **

#  ——————————————---------------------------------------------------------------

# 3. Richness models  -------------------------------------------------------------

# Enirely count data; it's appropriate to use poisson, binomial, and negative 
# binomial familites for this regression.

## 3.1 TOTAL  ------------------------------------------------------------------

### 3.1.1 visualization ----

boxplot(richness$TOTAL) # no outliers
hist(richness$TOTAL, breaks=30) # fairly normal
shapiro.test(richness$TOTAL) # p-value = 0.4552
qqnorm(richness$TOTAL)
qqline(richness$TOTAL) # small left skew apparent on qqplot; treat as gaussian

explore_variables(richness, "TOTAL", c("AHM","canopy", "retention", "preTOTAL", "BRYOID", "HERB", "SHRUB", "TREE", "GERMINANT"))
# Pretty linear relationships for all veg groups except Germinant.
# AHM peaks. Retention flat.

ggplot(aes(x = canopy,
           y = TOTAL,
           colour = meas_seq,
           group = meas_seq),
       data = richness)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # meas_seq has different slopes and intercepts.

### 3.1.2 validation ----

# total model, normal distribution

m.Gaus <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                          data = richness,
                          family = gaussian(),
                          REML = FALSE,
                          na.action = "na.fail")

total.richness.lmer <- lme4::lmer(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                                  data = richness)


sim.Gaus <- simulateResiduals(m.Gaus)

plot(sim.Gaus) # good to go

total.richness <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                  data = richness,
                  family = gaussian())

m0 <- glmmTMB(TOTAL ~ 1 + (1|location/replicate/NFI_id),
              data = richness)

anova(m0, total.richness, test = "LRT") # p < 2e-16


##3.2  TREE  -------------------------------------------------------------------

### 3.2.1 visualization ----

boxplot(richness$TREE)
range(richness$TREE) # [0,8]
hist(richness$TREE, breaks=30) 
qqnorm(richness$TREE)
qqline(richness$TREE)

explore_variables(richness, "TREE", c("AHM","canopy", "retention", "preTREE"))
# Canopy does a better job than retention?

ggplot(aes(x = canopy,
           y = TREE,
           colour = meas_seq,
           group = meas_seq),
       data = richness)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # meas_seq has different slopes and intercepts.

### 3.2.2 validation ----

m.coPo <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                  data = richness,
                         family = compois(link = "log"), # compois best
                         REML = FALSE,
                         na.action = "na.fail")

m.pois <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                  data = richness,
                  family = poisson(link = "log"), 
                  REML = FALSE,
                  na.action = "na.fail")

m.nbi <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                 data = richness,
                 family = nbinom2(link = "log"), # compois best
                 REML = FALSE,
                 na.action = "na.fail") # tried nbinom 1, 2, 12; none converge

sim.coPo <- simulateResiduals(m.coPo) #coPo much better
sim.pois <- simulateResiduals(m.pois)

plot(sim.coPo)


# linear residuals examination:
hist(resid(m.coPo), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim.coPo, form = m.coPo$frame$scale(preTREE))

testCategorical(sim.coPo, catPred = m.coPo$frame$year)
testDispersion(sim.coPo)
testOutliers(sim.coPo)

tree.richness <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                         data = richness,
                         family = compois(link = "log"))

### 3.2.3 final model----
summary(tree.richness)

car::Anova(tree.richness)

#' 60% has significantly higher richness; the difference between 60 and control
#' is also significant because control has relativley low richness.

## 3.3 SHRUB  ------------------------------------------------------------------

### 3.3.1 visualization ----

boxplot(richness$SHRUB)
hist(richness$SHRUB, breaks=30)
qqnorm(richness$SHRUB)
qqline(richness$SHRUB) 

explore_variables(richness, "SHRUB", c("AHM","canopy", "retention", "preSHRUB"))

ggplot(aes(x = canopy,
           y = SHRUB,
           colour = meas_seq,
           group = meas_seq),
       data = richness)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # meas_seq has different slopes and intercepts.

### 3.3.2 validation ----

m.coPo <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                          data = richness,
                          family = compois(link = "log"),
                          REML = FALSE,
                          na.action = "na.fail")

m.pois <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                  data = richness,
                  family = poisson(link = "log"), 
                  REML = FALSE,
                  na.action = "na.fail")

m.nbi <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                 data = richness,
                 family = nbinom12(link = "log"),
                 ziformula = ~ 1,
                 REML = FALSE,
                 na.action = "na.fail") # tried nbinom 1, 2, 12; none converge


### 3.3.3 model verification ----

sim.coPo <- simulateResiduals(m.coPo) #coPo much better
sim.pois <- simulateResiduals(m.pois)

plot(sim.coPo)
plot(sim.pois)

# linear residuals examination:
hist(resid(m.coPo), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim.coPo, form = m.coPo$frame$scale(preSHRUB)) # not many levels of preSHRUB

testDispersion(sim.coPo)
testOutliers(sim.coPo)
testCategorical(sim.coPo, catPred = m.coPo$frame$treatment)

qqnorm(resid(m.coPo))
qqline(resid(m.coPo), col = "red")
shapiro.test(resid(m.coPo)) # p-value = 0.7494

shrub.richness <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                           data = richness,
                           family = compois(link = "log"))

## 3.4 HERB  ------------------------------------------------------------------

### 3.4.1 visualization ----

boxplot(richness$HERB)
hist(richness$HERB, breaks=30) # maybe a bit zero inflated, but otherwise kinda normal
shapiro.test(richness$HERB) # p = 0.01
qqnorm(richness$HERB)
qqline(richness$HERB) 

range(richness$HERB) # [0,35]

explore_variables(richness, "HERB", c("AHM","canopy", "retention", "preHERB"))

ggplot(aes(x = canopy,
           y = HERB,
           colour = meas_seq,
           group = meas_seq),
       data = richness)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # meas_seq has different slopes and intercepts.

### 3.4.2 validation ----

m.pois <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                  data = richness,
                           family = poisson(link = "log"),
                           REML = FALSE,
                           na.action = "na.fail")
m.gP <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                data = richness,
                           family = genpois(link = "log"),
                           REML = FALSE,
                           na.action = "na.fail")
m.cP <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                data = richness,
                           family = compois(link = "log"),
                           REML = FALSE,
                           na.action = "na.fail")
m.n1 <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                data = richness,
                            family = nbinom1(link = "log"),
                            REML = FALSE,
                            na.action = "na.fail")


sim.pois <- simulateResiduals(m.pois) # better fit
sim.gP <- simulateResiduals(m.gP)
sim.cP <- simulateResiduals(m.cP)
sim.n1 <- simulateResiduals(m.n1)

plot(sim.pois)
plot(sim.gP)
plot(sim.cP)
plot(sim.n1)

hist(resid(m.pois), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim.pois, form = m.coPo$frame$`scale(AHM)`)

testDispersion(sim.pois)
testOutliers(sim.pois)
testCategorical(sim.pois, catPred = m.pois$frame$treatment)
# acceptable dharma diagnostics

### 3.4.3 final model----

herb.richness <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                  data = richness,
                  family = poisson(link = "log"))

## 3.5 BRYOID  ------------------------------------------------------------------

### 3.5.1 visualization ----

boxplot(richness$BRYOID) # outliers on the high end. highly zero inflated, potentially across treatments.
hist(richness$BRYOID, breaks=30) # maybe a bit zero inflated?
qqnorm(richness$BRYOID)
qqline(richness$BRYOID) 

explore_variables(richness, "BRYOID", c("AHM","canopy", "retention", "preBRYOID"))

ggplot(aes(x = canopy,
           y = BRYOID,
           colour = meas_seq,
           group = meas_seq),
       data = richness)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE) # meas_seq has same slopes and different intercepts.

### 3.5.2 validation ----

m.pois <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                             data = richness,
                             family = poisson(link = "log"),
                             #ziformula = ~ 1,
                             REML = FALSE,
                             na.action = "na.fail")
m.gP <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                             data = richness,
                             family = genpois(link = "log"),
                             #ziformula = ~ 1,
                             #dispformula = ~ scale(preBRYOID),
                             REML = FALSE,
                             na.action = "na.fail")
m.cP <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                data = richness,
                family = compois(link = "log"),
                REML = FALSE,
                na.action = "na.fail")
m.n1 <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                              data = richness,
                              family = nbinom1(link = "log"),
                              #ziformula = ~ 1,
                              REML = FALSE,
                              na.action = "na.fail")
m.n2 <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                              data = richness,
                              family = nbinom2(link = "log"),
                              #ziformula = ~ 1,
                              REML = FALSE,
                              na.action = "na.fail")

sim.pois <- simulateResiduals(m.pois) # better fit
sim.gP <- simulateResiduals(m.gP)
sim.cP <- simulateResiduals(m.cP)
sim.n1 <- simulateResiduals(m.n1)
sim.n2 <- simulateResiduals(m.n2)


plot(sim.pois)
plot(sim.gP) # great
plot(sim.cP) # great
plot(sim.n1) # great, selecting because it's common
plot(sim.n2) # fails KS

AIC(m.pois, m.gP, m.cP, m.n1) # pois has a much worse AIC

# linear residuals examination:

hist(resid(m.n1), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim.n1, form = m.n1$frame$scale(preBRYOID))

testCategorical(sim.n1, catPred = m.n1$frame$treatment)
testDispersion(sim.n1)
testOutliers(sim.n1)


### 3.5.3 final model----

bryoid.richness <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
           data = richness,
           family = nbinom1(link = "log"))


## 3.6 UNDERSTORY ------------------------------------------------------------------
### 3.6.1 visualization ----

hist(richness$UNDER, breaks=30) # very normal looking
hist(log(richness$UNDER), breaks = 30)
shapiro.test(richness$UNDER) # p-value = 0.3694
range(richness$UNDER) # [0, 53]

### 3.6.2 candidate models & validation ----

m.Gaus <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                  data = richness,
                  family = gaussian(),
                  REML = FALSE)

sim.Gaus <- simulateResiduals(m.Gaus) # looks awesome
plot(sim.Gaus)

testCategorical(sim.Gaus, catPred = m.Gaus$frame$treatment) #year, trt good
testDispersion(sim.Gaus)
testOutliers(sim.Gaus)  
plotResiduals(sim.Gaus, rank = TRUE)
plotResiduals(sim.Gaus, m.Gaus$frame$`scale(AHM)`)
plotResiduals(sim.Gaus, m.Gaus$frame$`scale(preUNDER)`) # upper residual is crazy but not significant


### 3.6.3 final model ----
under.richness <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location:replicate/NFI_id),
                          data = richness,
                          family = gaussian())

m0 <- glmmTMB(UNDER ~ 1 + (1|location/replicate/NFI_id),
              data = richness,
              family = gaussian())

anova(m0, under.richness, test = "LRT") # p < 2e-16

summary(under.richness)


#  ——————————————---------------------------------------------------------------
# 4. Percent Cover models  -----------------------------------------------------------

## 4.1 TOTAL  ------------------------------------------------------------------

### 4.1.1 visualization ----
boxplot(pctCov$TOTAL)

hist(pctCov$TOTAL, breaks=30) # right skewed
range(pctCov$TOTAL) # 0, 229

ggplot(pctCov, aes(x = TOTAL)) + 
  geom_density() + 
  theme_classic()

qqnorm(pctCov$TOTAL)
qqline(pctCov$TOTAL) # heavy left tail  

explore_variables(pctCov, "TOTAL", c("AHM", "retention", "preTOTAL", "BRYOID", "HERB", "SHRUB", "TREE", "GERMINANT"))

### 4.1.2 candidate models -----------------------------------------------------

m.Gaus <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = gaussian(link="identity"),
                  REML = FALSE)


m.ziG <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                 data = pctCov,
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 REML = FALSE)

m.logN <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = lognormal(link = "log"),
                  ziformula = ~ 1,
                  REML = FALSE)

m.twee <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = tweedie(link = "log"),
                  ziformula = ~ 1,
                  REML = FALSE) # non-convergence


### 4.1.3 validation ----
# m.Gaus, m.logN, m.ziG, m.twee

sim.Gaus <- simulateResiduals(m.Gaus)
sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee) #nope
sim.logN <- simulateResiduals(m.logN) 
# all fail the quantile deviations and combined adjusted quantile test.

plot(sim.Gaus)
plot(sim.ziG) # much worse
plot(sim.logN) # looks the best

testCategorical(sim.logN, catPred = m.logN$frame$treatment) # categoricals are good
tapply(residuals(sim.Gaus, type = "response"), m.Gaus$frame$treatment, sd) #heteroskedasticity is fairly large.

plot(resid(m.Gaus) ~ fitted(m.Gaus), xlab = "Predicted values", ylab = "Normalized residuals") # pretty heteroscedastic
hist(resid(m.Gaus), breaks = 20) # looks somewhat normal albeit left tailed
shapiro.test(resid(m.Gaus))#  p-value = 0.01317

testDispersion(sim.Gaus) # Gaus good
testOutliers(sim.Gaus) # Gaus good
performance::check_singularity(m.Gaus) # No singularity fit
testCategorical(sim.Gaus, catPred = m.Gaus$frame$treatment) # Gaus passes

testDispersion(sim.logN) # skewed
testOutliers(sim.logN) # good
performance::check_singularity(m.logN) # No singularity fit
testCategorical(sim.logN, catPred = m.logN$frame$treatment) # logN passes


total.pctCov <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                         data = pctCov,
                        family = lognormal(link = "log"),
                        ziformula = ~ 1) 

m0 <- glmmTMB(TOTAL ~ 1 + (1|location/replicate),
              data = pctCov,
              family = lognormal(link = "log"),
              ziformula = ~ 1) #non-convergence required dropping NFI_id random effect.

anova(m0, total.pctCov, test = "LRT") # 6.207e-16 ***

## 4.2 UNDERSTORY ------------------------------------------------------------------
### 4.2.1 visualization ----

hist(pctCov$UNDER, breaks=30) # right skewed
hist(log(pctCov$UNDER), breaks=30) # overpowers skew
range(pctCov$UNDER) # [0, 164.7]

### 4.2.2 candidate models & validation ----
m.ziG <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                 data = pctCov,
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 REML = FALSE)

m.logN <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = lognormal(link = "log"),
                  ziformula = ~ 1,
                  REML = FALSE)

m.twee <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = tweedie(link = "log"),
                  REML = FALSE)

m.skNrm <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                   data = pctCov,
                   family = skewnormal(link = "identity"),
                   ziformula = ~ 1,
                   REML = FALSE) # nope


sim.ziG <- simulateResiduals(m.ziG)
sim.logN <- simulateResiduals(m.logN)
sim.twee <- simulateResiduals(m.twee)

plot(sim.ziG) #rediduals aren't great
plot(sim.logN) # super good
plot(sim.twee) # residuals almost as good

AIC(m.logN, m.twee)

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # both significant levene on `year`
testDispersion(sim.twee)
testOutliers(sim.twee)  
plotResiduals(sim.twee, rank = TRUE)
plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`) #
plotResiduals(sim.twee, m.twee$frame$`scale(preUNDER)`) #

# going with tweedie because zero-inflation is not an issue (only 1 plot).

### 4.2.3 final model ----
under.pctCov <- glmmTMB(UNDER ~ year * treatment * scale(AHM) + scale(preUNDER) + (1|location/replicate/NFI_id),
                        data = pctCov,
                        family = tweedie(link = "log"),
                        REML = FALSE)

m0 <- glmmTMB(UNDER ~ 1 + (1|location/replicate/NFI_id),
              data = pctCov,
              family = tweedie(link = "log"),
              REML = FALSE)

anova(m0, under.pctCov, test = "LRT") # p = 8.3 e-6

summary(under.pctCov)


## 4.3 TREES  ------------------------------------------------------------------
### 4.3.1 visualization ----
hist(pctCov$TREE, breaks=20) # very right skewed. Zero inflated. Log normal, ziGamma, inverse gaussian?
hist(sqrt(pctCov$TREE), breaks = 20)

plot(pctCov$canopy, pctCov$TREE, xlab = "Canopy", 
     ylab = "Percent Cover")
qqnorm(pctCov$TREE)

explore_variables(pctCov, "TREE", c("retention", "canopy", "AHM", "preTREE"))

ggplot(data=pctCov, aes(scale(AHM), TREE))+geom_point()+geom_smooth()


### 4.3.2 candidate models----

m.twee <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = tweedie(link = "log"),
                  #dispformula = ~ treatment,
                  na.action = "na.fail")

m.twee.2 <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                    data = pctCov,
                    family = tweedie(link = "log"),
                   # ziformula = ~ 1,
                    na.action = "na.fail")

m.skNrm <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                   data = pctCov,
                   family = skewnormal(link = "identity"),
                   ziformula = ~ 1,
                   #dispformula = ~ treatment,
                   na.action = "na.fail") 

m.ziG <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                 data = pctCov,
                 family = ziGamma(link = "log"), 
                 #ziformula = ~ treatment,
                 ziformula = ~ 1,
                 na.action = "na.fail") 


### 4.3.3 validation  ----

sim.twee <- simulateResiduals(m.twee)
sim.twee.2 <- simulateResiduals(m.twee.2)
sim.skNrm <- simulateResiduals(m.skNrm)
sim.ziG <- simulateResiduals(m.ziG)

plot(sim.twee) # quantiles crash towards upper pred end
plot(sim.ziG) # significant dispersion
plot(sim.skNrm) # best quantile deviations

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # skNrm significant Levene (breaks assumption), twee good 
testCategorical(sim.twee, catPred = m.twee$frame$year)
testDispersion(sim.twee) # skNrm passes
testOutliers(sim.twee)  # Gam good

plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`) # bad; adding a dispersion formula for AHM worsens
plotResiduals(sim.twee, m.twee$frame$`scale(preTREE)`) # 

tree.pctCov <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                        data = pctCov,
                        family = tweedie(link = "log"))

m0 <- glmmTMB(TREE ~ 1 + (1|location/replicate/NFI_id),
              data = pctCov,
              family = tweedie(link = "log"))

anova(m0, tree.pctCov, test = "LRT") 

summary(tree.pctCov)


## 4.4 SHRUBS ------------------------------------------------------------------

### 4.4.1 visualization ----

hist(pctCov$SHRUB, breaks=20)
hist(sqrt(pctCov$SHRUB), breaks=20)
qqnorm((pctCov$SHRUB)) 
qqline(pctCov$SHRUB)

explore_variables(pctCov, "SHRUB", c("retention", "canopy", "AHM", "preSHRUB"))

### 4.4.2 model ----

m.ziG <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                 data = pctCov,
                 family = ziGamma(link = "log"), 
                 ziformula = ~ 1)

m.twee <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = tweedie(link = "log"),
                  #ziformula = ~ 1,
                  #dispformula = ~ scale(preSHRUB),
                  na.action = "na.fail")

m.skNrm <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location/replicate/NFI_id),
                   data = pctCov,
                   family = skewnormal(link = "identity"),
                   ziformula = ~ 1,
                   na.action = "na.fail") # optimizer invalid space

### 4.4.3 verification----

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee)

plot(sim.ziG) # worse quantiles, better deviation
plot(sim.twee) # bang-on

shrub.pctCov <- glmmTMB(SHRUB ~ year * treatment * scale(AHM) + scale(preSHRUB) + (1|location),
                         data = pctCov,
                         family = tweedie(link = "log")) # location is the only random effect that explains variation

m0 <- glmmTMB(SHRUB ~ 1 + (1|location/replicate/NFI_id),
              family = tweedie(link = "log"),
              data = pctCov)

anova(m0, shrub.pctCov)

summary(shrub.pctCov)


## 4.5 HERBS -------------------------------------------------------------------

### 4.5.1 visualization ----
hist(pctCov$HERB, breaks=20)
qqnorm(pctCov$HERB) 
qqline(pctCov$HERB)
range(pctCov$HERB)

explore_variables(pctCov, "HERB", c("retention", "canopy", "AHM", "preHERB"))

### 4.5.2 model ----
m.ziG <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                 data = pctCov,
                 family = ziGamma(link = "log"), 
                 ziformula = ~ 1)

m.twee <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = tweedie(link = "log"),
                  na.action = "na.fail")

m.skNrm <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate/NFI_id),
                   data = pctCov,
                   family = skewnormal(link = "identity"),
                   ziformula = ~ 1,
                   na.action = "na.fail") #optimizer issue

### 4.5.3 validation -----

sim.ziG <- simulateResiduals(m.ziG) # not great at all
sim.skNrm <- simulateResiduals(m.skNrm)
sim.twee <- simulateResiduals(m.twee) # great

plot(sim.ziG) # not great at all
plot(sim.twee) # great
plot(sim.skNrm) # not great either

herb.pctCov <- glmmTMB(HERB ~ year * treatment * scale(AHM) + scale(preHERB) + (1|location/replicate),
                        data = pctCov,
                        family = tweedie(link = "log"))

m0 <- glmmTMB(HERB ~ 1 + (1|location/replicate),
              family = tweedie(link = "log"),
              data = pctCov) # null model not converging with all random effects

anova(m0, herb.pctCov)

summary(herb.pctCov) # dropping NFI_id random effect

## 4.6 BRYOIDS -----------------------------------------------------------------

### 4.6.1 visualization ----

hist(pctCov$BRYOID, breaks=20) #mega zeros
qqnorm((pctCov$BRYOID))
qqline(pctCov$BRYOID)

explore_variables(pctCov, "BRYOID", c("retention", "canopy", "AHM", "preBRYOID"))


### 4.6.2 model ----

# ziGam is probably best but not a good fit, twee was tried but is garbage.

m.ziG <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                 data = pctCov,
                 family = ziGamma(link = "log"), 
                 ziformula = ~ 1,
                 na.action = "na.fail")
m.twee <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                  data = pctCov,
                  family = tweedie(link = "log"),
    #              ziformula = ~ 1,
                  na.action = "na.fail") 
m.skNrm <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                   data = pctCov,
                   family = skewnormal(link = "identity"),
                   ziformula = ~ 1, 
                   na.action = "na.fail") # some invalid param space

### 4.6.3 validation ----

sim.ziG <- simulateResiduals(m.ziG)
sim.skNrm <- simulateResiduals(m.skNrm)
sim.twee <- simulateResiduals(m.twee)

plot(sim.ziG) 
plot(sim.skNrm) 
plot(sim.twee) # bestest model fit

bryoid.pctCov <- glmmTMB(BRYOID ~ year * treatment * scale(AHM) + scale(preBRYOID) + (1|location/replicate/NFI_id),
                          data = pctCov,
                         family = tweedie(link = "log")) # NFI_id is capturing a liminal amount of variance

m0 <- glmmTMB(BRYOID ~ 1 + (1|location/replicate/NFI_id),
              family = tweedie(link = "log"),
              data = pctCov)

anova(m0, bryoid.pctCov)


#  ——————————————---------------------------------------------------------------
# 5. Veg data tables  -----------------------------------------------------------

# These tables are built from intermediate data frames that are normally deleted
# in the course of setting up the analysis; group_cals and total_cals can be 
# found in vegData.R

# sub richness for shannon, total_cals for group_calcs.
library(gt)
library(gtsummary)

group_veg_table <- function(response = c("shannon", "richness", "total_pct")){
  group_calcs |>
    
    # Manually add the full-zero plot (NFI 2502002)
    add_row(location = factor("NAR"), treatment = factor("seed tree"), retention = 0.1, 
            NFI_id = 2502002, meas_seq = factor("1"), year = factor("1yr post"),
            total_pct = 0, richness = 0, shannon = 0) |>
    
    filter(vegGroup != "GERMINANT") |>
    
    # Add AHM and arrange locations by AHM
    left_join(climateNFI %>%
                select(NFI_id, AHM),
              by = c("NFI_id")) |>
    
    # Summarise over the replicates within a location
    summarise(response = mean({{ response }}, na.rm = TRUE), 
    # summarise(response = mean(richness, na.rm = TRUE), 
              AHM = mean(AHM, na.rm = TRUE),
              .by = c(location, treatment, meas_seq, vegGroup)) |>
    
    arrange(treatment, meas_seq, desc(AHM)) |>
    select(location, treatment, meas_seq, vegGroup, response) |>
    
    pivot_wider(names_from = c(meas_seq, treatment),
                values_from = response,
                id_cols = c(vegGroup, location)) %>%
    replace(is.na(.), 0) |>
    arrange(vegGroup) |>
    gt(rowname_col = NA)
}

total_veg_table <- function(response = c("shannon", "richness", "total_pct")){
  total_calcs |>
    
    # Manually add the full-zero plot (NFI 2502002)
    add_row(location = factor("NAR"), treatment = factor("seed tree"), retention = 0.1, 
            NFI_id = 2502002, meas_seq = factor("1"), year = factor("1yr post"),
            total_pct = 0, richness = 0, shannon = 0) |>
    
    # Add AHM and arrange locations by AHM
    left_join(climateNFI %>%
                select(NFI_id, treatment, AHM),
              by = c("NFI_id", "treatment")) |>
    
    # Summarise over the replicates within a location
    summarise(response = mean({{ response }}, na.rm = TRUE),
              AHM = mean(AHM, na.rm = TRUE),
              .by = c(location, treatment, meas_seq)) |>
    
    arrange(treatment, meas_seq, desc(AHM)) |>
    select(location, treatment, meas_seq, response) |>
    
    pivot_wider(names_from = c(meas_seq, treatment),
                values_from = response,
                id_cols = c(location)) %>%
    replace(is.na(.), 0) |>
    gt(rowname_col = NA)
}

gtsave(total_veg_table(richness), "richness_total_table.html", path = here("tables"))
gtsave(group_veg_table(richness), "richness_grouped_table.html", path = here("tables"))
gtsave(total_veg_table(shannon), "shannon_total_table.html", path = here("tables"))
gtsave(group_veg_table(shannon), "shannon_grouped_table.html", path = here("tables"))
gtsave(total_veg_table(total_pct), "pctCov_total_table.html", path = here("tables"))
gtsave(group_veg_table(total_pct), "pctCov_grouped_table.html", path = here("tables"))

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

## 5.1 treatment --------------------------------------------------------------

emmeans(total.shannon, pairwise ~ treatment, type = "response", adjust = "bonferroni")  # beware of interactions!
emmeans(total.richness, pairwise ~ treatment, type = "response", adjust = "bonferroni") 

## 5.2 year ----

emmeans(total.shannon, revpairwise ~ year, type = "response", adjust = "bonferroni") # significant gain
emmeans(total.richness, revpairwise ~ year, type = "response", adjust = "bonferroni") # huge gain

## 5.3 year * treatment ---------------------------------------------------------

# Recovery by treatment: no sig diffs between years at any trt level.
emmeans(total.shannon, revpairwise ~ year | treatment, type = "response", adjust = "bonferroni") 
emmip(total.shannon, treatment ~ year, type = "response")

emmip(total.richness, treatment ~ year, type = "response", adjust = "bonferroni")
emmeans(total.richness, revpairwise ~ year | treatment, type = "response", adjust = "bonferroni") 

emmeans(under.shannon, revpairwise ~ year | treatment, type = "response", adjust = "bonferroni") 
emmip(under.shannon, treatment ~ year, type = "response", adjust = "bonferroni")

emmip(under.richness, treatment ~ year, type = "response", adjust = "bonferroni")
emmeans(under.richness, revpairwise ~ year | treatment, type = "response", adjust = "bonferroni") 
# Investigating treatment differences in understory richness:
emmeans(under.richness, pairwise ~ treatment | year, type = "response", adjust = "bonferroni") 
emmeans(under.richness, pairwise ~ treatment, type = "response", adjust = "bonferroni") 

format_emmeans_table(emmeans(soil.min, pairwise ~ year | treatment, adjust = "bonferroni"),
                     response_name = "", response_unit = "", output = "gt")


emmeans(soil.min, pairwise ~ year | treatment,
                type = "response")
        

emmip(under.pctCov, treatment ~ year, type = "response", adjust = "bonferroni")
emmeans(under.pctCov, revpairwise ~ year | treatment, type = "response", adjust = "bonferroni") 

## 5.4 ahm --------------------------------------------------------------

emtrends(total.shannon, ~ 1, var = "AHM", type = "response", cov.reduce = range, adjust = "bonferroni") 
# coefficient = 0.115720 | ahm.trend = -0.000613

emtrends(total.richness, ~ 1, var = "AHM", type = "response", cov.reduce = range, adjust = "bonferroni") 
# coefficient = 4.4530 | ahm.trend = 0.0845


## 5.5 year * ahm --------------------------------------------------------------

emtrends(total.shannon, pairwise ~ year, var = "AHM", adjust = "bonferroni") # no significant difference
emmip(total.shannon, year ~ AHM, cov.reduce = range, adjust = "bonferroni")
# AHM totally different between years though neither is that strong. slopes are significantly different from each other.

emmip(total.richness, year ~ AHM, cov.reduce = range, adjust = "bonferroni")
emtrends(total.richness, pairwise ~ year, var = "AHM", adjust = "bonferroni") 


## 5.6 treatment * ahm  --------------------------------------------------------
#' Look at the trends first at each treatment and then investigate the pairwise 
#' contrasts between levels, if relevant.

emmip(total.shannon, treatment ~ AHM, cov.reduce = range, adjust = "bonferroni") 
emtrends(total.shannon, pairwise ~ treatment, var = "AHM", adjust = "bonferroni")

emmip(total.richness, treatment ~ AHM, cov.reduce = range, adjust = "bonferroni") 
emtrends(total.richness, pairwise ~ treatment, var = "AHM", adjust = "bonferroni")


## 5.7 year * treatment * AHM --------------------------------------------------

emtrends(total.shannon, pairwise ~ year | treatment, var = "AHM", adjust = "bonferroni")
emmip(total.shannon, year ~ AHM | treatment, cov.reduce = range, adjust = "bonferroni")
emmip(total.shannon, treatment ~ AHM | year, cov.reduce = range, adjust = "bonferroni")

emmip(total.richness, year ~ AHM | treatment, cov.reduce = range, adjust = "bonferroni")
emmip(total.richness, treatment ~ AHM | year, cov.reduce = range, adjust = "bonferroni")
emtrends(total.richness, pairwise ~ year | treatment, var = "AHM", adjust = "bonferroni")

emmip(under.pctCov, year ~ AHM | treatment, cov.reduce = range, adjust = "bonferroni")
emmip(under.pctCov, treatment ~ AHM | year, cov.reduce = range, adjust = "bonferroni")
emtrends(under.pctCov, pairwise ~ year | treatment, var = "AHM", adjust = "bonferroni")


#  ——————————————---------------------------------------------------------------
# 5. Clean up ------------------------------------------------------------------

# The models that are kept all appear again in a separate, cleaner script. 
# This script is just to show my work, so you can safely clear the global 
# environment and proceed to "<script name here>".

rm(list = ls())
