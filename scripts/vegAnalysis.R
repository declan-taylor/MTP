# VEG DATA ANALYSIS -----------------------------------------------------------
#' @Description: The code and notes involved in analyzing the veg data. Because
#' of the odd data distributions, I worked through several models, each with a 
#' different distribution, all before validating and reducing the best fitting 
#' candidate. If you haven't already, open the sidebar to navigate this script. 
#' It is reasonably laid out, but very long.

#' @Author Declan Taylor
#' @Date 02 April 2024


# 1. Load packages -------------------------------------------------------------

library(lattice)
library(glmmTMB)
library(DHARMa)
library(emmeans)

## 1.1 Load functions  ----
## Function from Zuur 2016 to make a plot for examining covariates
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
# total model, normal distribution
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

testDispersion(sim.Gaus) # Gaus slightly better
testOutliers(sim.Gaus) # Gaus good

total.shannon <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                         data = shannon,
                         family = lognormal(link = "log"),
                         ziformula = ~ 1)

m0 <- glmmTMB(TOTAL ~ 1 + (1|location/replicate/NFI_id),
              data = shannon,
              family = lognormal(link = "log"),
              ziformula = ~ 1) 

anova(m0, total.shannon, test = "LRT") # 9.922e-09 ***

summary(total.shannon)
  
### 2.1.4 total shannon analysis ----

summary(total.shannon) # variance is captured in the finest scale of random effects.

print(emmeans(total.shannon, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(total.shannon, ~ treatment,
                    type = "response")))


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
                  ziformula = ~ 1,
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
plot(sim.ziG) # significant dispersion
plot(sim.skNrm) # best quantile deviations

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # skNrm significant Levene (breaks assumption), twee good 
testCategorical(sim.twee, catPred = m.twee$frame$year)
testDispersion(sim.twee) # skNrm passes
testOutliers(sim.twee)  # Gam good

plotResiduals(sim.twee, m.twee$frame$`scale(AHM)`) # skNrm MUCH better on AHM. dispformula doesn't help tweedie
plotResiduals(sim.twee, m.twee$frame$`scale(preTREE)`) # 

tree.shannon <- glmmTMB(TREE ~ year * treatment * scale(AHM) + scale(preTREE) + (1|location/replicate/NFI_id),
                  data = shannon,
                  family = skewnormal(link = "identity"),
                  ziformula = ~ 1,
                  dispformula = ~ treatment)

m0 <- glmmTMB(TREE ~ 1 + (1|location/replicate),
              data = shannon,
              family = skewnormal(link = "identity"),
              ziformula = ~ 1) #won't converge with all REs.

anova(m0, tree.shannon, test = "LRT") # p = 3.072e-11

summary(tree.shannon)


### 2.3.4 tree analysis ----

print(emmeans(tree.shannon, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(tree.shannon, ~ treatment,
                    type = "response")))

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

### 2.4.4 shrub analysis ----

print(emmeans(shrub.shannon, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(shrub.shannon, ~ treatment,
                    type = "response")))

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

### 2.5.4 herb analysis ----

print(emmeans(herb.shannon, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(herb.shannon, ~ treatment,
                    type = "response")))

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

### 2.6.4 bryoid analysis ----

summary(bryoid.shannon)

print(emmeans(bryoid.shannon, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(bryoid.shannon, ~ treatment,
                    type = "response")))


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

### 3.1.3 richness analysis ------

print(emmeans(total.shannon, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(total.shannon, ~ treatment,
                    type = "response")))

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

### 3.2.4 tree analysis ----

pairs(emmeans(tree.richness, ~ treatment))

print(emmeans(tree.richness, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(tree.richness, ~ treatment,
                    type = "response")))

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

### 3.3.4 shrub model analysis ----

print(emmeans(shrub.richness, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(shrub.richness, ~ treatment,
                    type = "response")))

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

### 3.4.4 herb analysis ----

summary(herb.richness)

car::Anova(herb.richness)

print(emmeans(herb.richness, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(herb.richness, ~ treatment,
                    type = "response")))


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


### 3.5.4 bryoid analysis ----

summary(bryoid.richness)

print(emmeans(bryoid.richness, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(bryoid.richness, ~ treatment,
                    type = "response")))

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

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee) #nope
sim.logN <- simulateResiduals(m.logN) 
# all fail the quantile deviations and combined adjusted quantile test.

plot(sim.ziG) # much worse
plot(sim.logN) # looks amazing
plot(m.twee) # no go. 

testCategorical(sim.logN, catPred = m.logN$frame$treatment) # categoricals are good
tapply(residuals(sim.Gaus, type = "response"), m.Gaus$frame$treatment, sd) #heteroskedasticity is fairly large.

testDispersion(sim.Gaus) # Gaus good
testOutliers(sim.Gaus) # Gaus good
performance::check_singularity(m.Gaus) # No singularity fit
testCategorical(sim.Gaus, catPred = m.Gaus$frame$treatment) # logN fails

total.pctCov <- glmmTMB(TOTAL ~ year * treatment * scale(AHM) + scale(preTOTAL) + (1|location/replicate/NFI_id),
                         data = pctCov,
                        family = lognormal(link = "log"),
                        ziformula = ~ 1) 

m0 <- glmmTMB(TOTAL ~ 1 + (1|location/replicate/NFI_id),
              data = pctCov,
              family = lognormal(link = "log")) 

anova(m0, total.pctCov, test = "LRT") 

### 4.1.4 total pctCov analysis ----

summary(total.pctCov)

print(emmeans(total.pctCov, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(total.pctCov, ~ treatment,
                    type = "response")))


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

### 4.3.4 tree analysis ----

print(emmeans(tree.pctCov, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(tree.pctCov, ~ treatment,
                    type = "response")))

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

### 4.4.4 shrub analysis ----

print(emmeans(shrub.pctCov, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(shrub.pctCov, ~ treatment,
                    type = "response")))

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

### 4.5.4 herb analysis ----

print(emmeans(herb.pctCov, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(herb.pctCov, ~ treatment,
                    type = "response")))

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

### 4.6.4 bryoid analysis ----

anova(m0, bryoid.pctCov)

print(emmeans(bryoid.pctCov, ~ year * treatment,
              type = "response"))

print(pairs(emmeans(bryoid.pctCov, ~ treatment,
                    type = "response")))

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

gtsave(total_veg_table(richness), "richness_total_table.html", path = "./tables")
gtsave(group_veg_table(richness), "richness_grouped_table.html", path = "./tables")
gtsave(total_veg_table(shannon), "shannon_total_table.html", path = "./tables")
gtsave(group_veg_table(shannon), "shannon_grouped_table.html", path = "./tables")
gtsave(total_veg_table(total_pct), "pctCov_total_table.html", path = "./tables")
gtsave(group_veg_table(total_pct), "pctCov_grouped_table.html", path = "./tables")

#  ——————————————---------------------------------------------------------------

# 5. Interaction exploration ---------------------------------------------------

## 5.1 Total ----

## 5.2 Trees ----

## 5.3 Shrubs and herbs ------------
#' Shrubs have a negative aridity effect that gets increasingly positive with 
#' retention. The sign actually flips in complete retention so dryer sites are 
#' predicted to have higher shannon and richness.

### 5.3.1 shrub interaction plot ----

# pulling `plot_interaction()` from vegModelPlots.R
plot_interaction(shrub.shannon) + ylab("Linear predictor") + theme(legend.position = "none") + plot_interaction(shrub.richness) + theme(axis.title.y = element_blank())

### 5.3.2 emtrends ----

emtrends(shrub.shannon, pairwise ~ treatment, var = "AHM")
emtrends(shrub.richness, pairwise ~ treatment, var = "AHM")



#  ——————————————---------------------------------------------------------------




# 5. Clean up ------------------------------------------------------------------

# The models that are kept all appear again in a separate, cleaner script. 
# This script is just to show my work, so you can safely clear the global 
# environment and proceed to "<script name here>".

rm(list = ls())
