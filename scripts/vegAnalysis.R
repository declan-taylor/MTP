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
source("./scripts/vegData.R")
# Drop RF replicate 4, since there are no pre-measurements at it.
shannon <- filter(shannon, 
                  !(location == "RF" & replicate == 4)) # Removing the site with incomplete prelogging measurements
richness <- filter(richness,
                   !(location =="RF" & replicate == 4))

#  ——————————————---------------------------------------------------------------
# 2. Shannon models  -----------------------------------------------------------

## 2.1 TOTAL  ------------------------------------------------------------------

### 2.1.1 visualization ----
boxplot(shannon$TOTAL) # Three zero values; they are outliers in the boxplot. Not a big deal.

hist(shannon$TOTAL, breaks=30) # fairly normal
ggplot(shannon, aes(x = TOTAL)) + 
  geom_density() + 
  theme_classic() # response variable is slightly left skewed & bimodal
shapiro.test(shannon$TOTAL) # p = 0.03472
summary(shannon$TOTAL) # mean = 1.901
qqnorm(shannon$TOTAL)
qqline(shannon$TOTAL) # small left skew apparent on qqplot; treat as gaussian

explore_variables(shannon, "TOTAL", c("AHM","canopy", "retention", "preTOTAL", "BRYOID", "HERB", "SHRUB", "TREE", "GERMINANT"))
# From this figure we can see that RF replicate 4 has no pre-logging data, so we
# are going to drop it from the model. Also, it's good to see correlation between 
# the various vegGroup components and the total shannon.

ggplot(aes(x = canopy,
           y = TOTAL,
           colour = meas_seq,
           group = meas_seq),
           data = shannon)+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE)

# Colinearity
# If you have categorical predictions, you will get generalized VIFs (GVIFs).
car::vif(lm(TOTAL ~ scale(AHM) * treatment + preTOTAL, data = shannon)) # nothing >= 5.

### 2.1.2 candidate models -----------------------------------------------------
# total model, normal distribution
total.shannon <- glmmTMB(TOTAL ~ scale(AHM) + treatment + preTOTAL + meas_seq + (1|location/replicate),
                                  data = shannon,
                                  family = gaussian(),
                         REML = FALSE,
                         na.action = "na.fail")
# tested this model with lme4 and the results were the same.

# try adding interaction term
total.shannon.2 <- glmmTMB(TOTAL ~ scale(AHM) * treatment + preTOTAL + meas_seq + (1|location/replicate),
                           data = shannon,
                           family = gaussian(),
                           REML = FALSE,
                           na.action = "na.fail")


### 2.1.3 validation ----

check_model(total.shannon)
check_model(total.shannon.2) # worse linearity

anova(total.shannon.2, total.shannon, test = "Chisq") # p-value = 0.7279, AIC of total.shannon is much lower.

# linear residuals examination:
hist(resid(total.shannon), breaks = 30, main = "Residual Distribution", col = "lightblue")
hist(resid(total.shannon.2), breaks = 30, main = "Residual Distribution", col = "lightblue")

sim <- simulateResiduals(total.shannon)
sim.2 <- simulateResiduals(total.shannon.2)
plot(sim)
plot(sim.2)

plotResiduals(sim, form = shannon$preTOTAL)

testCategorical(sim, catPred = shannon$AHM)
testCategorical(sim.2, catPred = shannon$treatment)

testDispersion(sim)
testOutliers(sim)

# Q-Q plot
qqnorm(resid(total.shannon))
qqline(resid(total.shannon), col = "red")
shapiro.test(resid(total.shannon)) # p = 0.1. Residuals are normal
check_model(total.shannon) 


### 2.1.4 model selection ----
# Models appear heteroscedastic. total.shannon has by far the lowest AIC. 
compare_performance(total.shannon, total.shannon.2, total.shannon.3, total.shannon.4) # Keep total.shannon or .2.

MuMIn::dredge(total.shannon) # Full model looking good, second best, includes AHM, insignificant difference to AIC.
MuMIn::dredge(total.shannon.2) # Interaction term indicates lower AICc (299 vs 292). 

summary(total.shannon.2) # AHM/treatment interactions are insignificant (p > 0.3).
rm(list = ls(pattern = "total.shannon."))


### 2.1.5 final model ----------------------------------------------------------

# Using total.shannon as the final model:

summary(total.shannon)

# Results table for stimates and standard error in the model.
broom.mixed::tidy(
  total.shannon, effects = "fixed") %>%  # conflict between broom and MuMIn??
  mutate(std_est = estimate / std.error) # Standardization: β / SE(β)

car::Anova(total.shannon)

shannon.tot.emm <- emmeans(total.shannon, ~ treatment)
pairs(shannon.tot.emm)

#' Significant pairwise comparisons: 30 with control, seed tree with control 
#' (both are higher). Control-clearcut is almost significant with clearcut 
#' having higher shannon

# Significance matrix (p-values in upper triangle, differences in lower):
pwpm(shannon.tot.emm)

# Effect sizes, maybe lets not go this route.
eff_size(shannon.tot.emm)

## 2.2 VEG GROUP --------------------------------------------------------------

### 2.2.1 visualization  ----
explore_variables(veg_long, "shannon", c("retention", "canopy", "AHM", "pre_shannon"))
hist(veg_long$shannon, breaks=20) # very right skewed. Zero inflated. Log normal, ziGamma, inverse gaussian?
hist(sqrt(veg_long$shannon), breaks = 20)
qqnorm(veg_long$shannon)

### 2.2.2 model and validation ----
vegGroup.shannon <- glmmTMB(shannon ~ relevel(vegGroup, ref = "TREE") + treatment * scale(AHM) + pre_shannon + meas_seq + (1|location/replicate),
                         data = veg_long,
                         family = tweedie(link = "log"), # compound Poisson–gamma distribution, a case of the Tweedie 
                         start=list(psi=qlogis(1.2 - 1)), 
                         map = list(psi=factor(NA)),
                         ziformula = ~ meas_seq + pre_shannon,
                         REML = FALSE,
                         na.action = "na.fail")

sim <- simulateResiduals(vegGroup.shannon)
plot(sim)
check_model(sim)
check_collinearity(vegGroup.shannon)

### 2.2.3 model selection ----
MuMIn::dredge(vegGroup.shannon) 

# Drop the interaction term improves AICc by 2.51
vegGroup.shannon.drop <- update(vegGroup.shannon, . ~ . - treatment:scale(AHM))

anova(vegGroup.shannon.drop, vegGroup.shannon, test = "LRT") # p-value = 0.2073
# AIC not much different but Chisq supports removal.
model_performance(vegGroup.shannon.drop)

MuMIn::dredge(vegGroup.shannon.drop) 

plot(simulateResiduals(vegGroup.shannon.drop))

### 2.2.4 final model ----
summary(vegGroup.shannon.drop)
car::Anova(vegGroup.shannon.drop)

r2(vegGroup.shannon.drop)

## 2.3 TREES  ------------------------------------------------------------------
### 2.3.1 visualization ----
hist(shannon$TREE, breaks=20) # very right skewed. Zero inflated. Log normal, ziGamma, inverse gaussian?
hist(sqrt(shannon$TREE), breaks = 20)
plot(shannon$canopy, shannon$TREE, xlab = "Canopy", 
     ylab = "Shannon")
qqnorm(shannon$TREE)

explore_variables(shannon, "TREE", c("retention", "canopy", "AHM", "preTREE"))

ggplot(data=shannon, aes(scale(AHM), TREE))+geom_point()+geom_smooth()


### 2.3.2 candidate models----

tree.shannon.twee <- glmmTMB(TREE ~ scale(AHM) * treatment + preTREE + meas_seq + (1|location/replicate), 
                        data = shannon,
                        family = tweedie(link = "log"),
                        start=list(psi=qlogis(1.3 - 1)), 
                        map = list(psi=factor(NA)),
                        ziformula = ~ treatment,
                        na.action = "na.fail")

check_collinearity(tree.shannon.twee)

tree.shannon.skNrm <- glmmTMB(TREE ~ scale(AHM) * treatment + preTREE + meas_seq + (1|location/replicate), 
                        data = shannon,
                        family = skewnormal(link = "identity"), #0 inflated gamma
                        ziformula = ~ treatment,
                        na.action = "na.fail") 

tree.shannon.ziGam <- glmmTMB(TREE ~ scale(AHM) * treatment + preTREE + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = ziGamma(link = "log"), #0 inflated gamma
                              ziformula = ~ treatment,
                              na.action = "na.fail") 


### 2.3.3 validation  ----
check_singularity(tree.shannon.ziGam)

compare_performance(tree.shannon.twee, tree.shannon.ziGam, tree.shannon.skNrm) #twee is SO MUCH BETTER

sim.twee <- simulateResiduals(tree.shannon.twee)
sim.ziGam <- simulateResiduals(tree.shannon.ziGam)
sim.skNrm <- simulateResiduals(tree.shannon.skNrm)

plot(sim.twee) # best PPC and lower AIC than ziGam
plot(sim.ziGam)
plot(sim.skNrm) # best quantile tests

check_model(sim.twee) # bad homoscedasticity 
check_model(sim.ziGam) # better homoscedasticity 
check_model(sim.skNrm) # fails the posterior check

### 2.3.4 selection  ----

MuMIn::dredge(tree.shannon.twee) 

# Dropping meas_seq shrinks AICc by < 2, so no clear winner is present. Investigate
# via LRT.

tree.shannon.step <- update(tree.shannon.twee, . ~ . - meas_seq)
anova(tree.shannon.step, tree.shannon.twee, test = "LRT") # p = 0.52

plot(simulateResiduals(tree.shannon.step))
check_model(tree.shannon.step)

### 2.3.5 final model ----
summary(tree.shannon.twee)
car::Anova(tree.shannon.twee)

shannon.tree.emm <- emmeans(tree.shannon.twee, ~ treatment)
pairs(shannon.tree.emm)

# Significance matrix (p-values in upper triangle, differences in lower):
pwpm(shannon.tree.emm)

# Effect sizes, maybe lets not go this route.
eff_size(shannon.tree.emm)

rm(tree.shannon.skNrm, tree.shannon.twee, tree.shannon.ziGam)




## 2.4 SHRUBS ------------------------------------------------------------------

### 2.4.1 visualization ----

hist(shannon$SHRUB, breaks=20)
hist(sqrt(shannon$SHRUB), breaks=20)
shapiro.test((shannon$SHRUB)) # p-value = 4.945e-05
qqnorm((shannon$SHRUB)) # sqrt and log dont help.

ggplot(data = shannon %>% filter(SHRUB == 0),
       aes(preSHRUB))+
  geom_bar() # fewer zeros in control but generally, they're spread across treatments

explore_variables(shannon, "SHRUB", c("retention", "canopy", "AHM", "preSHRUB"))

### 2.4.2 model ----

shrub.shannon.ziGam <- glmmTMB(SHRUB ~ scale(AHM) * treatment + preSHRUB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = ziGamma(link = "log"), #0 inflated gamma
                              ziformula = ~ 1)

shrub.shannon.twee <- glmmTMB(SHRUB ~ scale(AHM) * treatment + preSHRUB + meas_seq + (1|location/replicate), 
                             data = shannon,
                             family = tweedie(link = "log"),
                             #start=list(psi=qlogis(1.3 - 1)), 
                             #map = list(psi=factor(NA)),
                             ziformula = ~ 1,
                             na.action = "na.fail")

shrub.shannon.skNrm <- glmmTMB(SHRUB ~ scale(AHM) * treatment + preSHRUB + (1|location/replicate), 
                              data = shannon,
                              family = skewnormal(link = "identity"),
                              ziformula = ~ 1,
                              na.action = "na.fail") # not converging

### 2.4.3 verification----

compare_performance(shrub.shannon.ziGam, shrub.shannon.twee, shrub.shannon.skNrm) #twee is SO MUCH BETTER

sim.ziGam <- simulateResiduals(shrub.shannon.ziGam)
sim.twee <- simulateResiduals(shrub.shannon.twee)
sim.skNrm <- simulateResiduals(shrub.shannon.skNrm)

plot(sim.ziGam) 
plot(sim.twee)
plot(sim.skNrm) # winner

check_model(sim.ziGam)
check_model(sim.twee) # winner
check_model(sim.skNrm) # as good, but low r2.

MuMIn::dredge(shrub.shannon.twee) # nothing indicative to drop.

### 2.4.4 final model ----

summary(shrub.shannon.twee)

shannon.shrub.emm <- emmeans(shrub.shannon.twee, ~ treatment)
pairs(shannon.shrub.emm)


## 2.5 HERBS -------------------------------------------------------------------

### 2.5.1 visualization ----
hist(shannon$HERB, breaks=20)
hist(sqrt(shannon$HERB), breaks=20)
shapiro.test((shannon$HERB)) # p-value = 4.945e-05
qqnorm((shannon$HERB)) # sqrt and log dont help.

ggplot(data = shannon %>% filter(HERB == 0),
       aes(treatment, HERB))+
  geom_bar() # most zeros occur in retention[0:0.3]

explore_variables(shannon, "HERB", c("retention", "canopy", "AHM", "preHERB"))

### 2.5.2 model ----
herb.shannon.ziGam <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = ziGamma(link = "log"), #0 inflated gamma
                              ziformula = ~ treatment)

herb.shannon.twee <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate), 
                             data = shannon,
                             family = tweedie(link = "log"),
                             #start=list(psi=qlogis(1.3 - 1)), 
                             #map = list(psi=factor(NA)),
                             ziformula = ~ 1,
                             na.action = "na.fail")

herb.shannon.skNrm <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = skewnormal(link = "identity"),
                              #ziformula = ~ 1,
                              na.action = "na.fail")

### 2.5.3 verification----

compare_performance(herb.shannon.ziGam, herb.shannon.twee, herb.shannon.skNrm) #twee is SO MUCH BETTER

sim.ziGam <- simulateResiduals(herb.shannon.ziGam)
sim.twee <- simulateResiduals(herb.shannon.twee)
sim.skNrm <- simulateResiduals(herb.shannon.skNrm)

plot(sim.ziGam) 
plot(sim.twee)
plot(sim.skNrm) # winner

check_model(sim.twee)
check_model(sim.skNrm) # winner

MuMIn::dredge(herb.shannon.skNrm) # ΔAICc = 5.3 for dropping interaction term

herb.shannon.step <- update(herb.shannon.skNrm,
                            . ~ . - scale(AHM):treatment)

MuMIn::dredge(herb.shannon.step) # next candidate to drop would be treatment - will not.

sim <- simulateResiduals(herb.shannon.step)
plot(sim)

anova(herb.shannon.step, herb.shannon.skNrm, test = "LRT") # p-value = 0.4


### 2.5.4 final model ----

summary(herb.shannon.step)
car::Anova(herb.shannon.skNrm)

shannon.herb.emm <- emmeans(herb.shannon.skNrm, ~ treatment)
pairs(shannon.herb.emm)



### 2.5.5 herb model over time ------



## 2.6 BRYOIDS -----------------------------------------------------------------

### 2.6.1 visualization ----

hist(scale(shannon$preBRYOID), breaks=20) # a ton of zeros
qqnorm(sqrt(shannon$BRYOID))
explore_variables(shannon, "BRYOID", c("retention", "canopy", "AHM", "preBRYOID"))


### 2.6.2 model ----

# ziGam is probably best but not a good fit, twee was tried but is garbage.

bryoid.shannon.ziGam <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate), 
                                data = shannon,
                                family = ziGamma(link = "log"), #0 inflated gamma
                                ziformula = ~ 1,
                                na.action = "na.fail")  #tons of NA values
bryoid.shannon.twee <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate), 
                                data = shannon,
                                family = tweedie(link = "log"), #0 inflated gamma
                                ziformula = ~ 1,
                                na.action = "na.fail")  #tons of NA values
bryoid.shannon.skNrm <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate), 
                                data = shannon,
                                family = skewnormal(link = "identity"),
                                ziformula = ~ 1, # BETTER WITHOUT ZERO INFLATION
                                na.action = "na.fail")

### 2.6.3 verification ----

sim.ziGam <- simulateResiduals(bryoid.shannon.ziGam)
sim.skNrm <- simulateResiduals(bryoid.shannon.skNrm)
sim.twee <- simulateResiduals(bryoid.shannon.twee)

plot(sim.ziGam) #THAT'S A DUB (with ziFormula ~ treatment)
plot(sim.skNrm) # Even better!
plot(sim.twee)

check_model(sim.ziGam)
check_model(sim.skNrm) 

check_singularity(bryoid.shannon.ziGam) # ziGam is singular

compare_performance(bryoid.shannon.ziGam, bryoid.shannon.skNrm) # skNrm has lower AIC

### 2.6.4 selection ----

MuMIn::dredge(bryoid.shannon.skNrm) # Droping the interaction improves AIC by 6.4

bryoid.shannon.step <- update(bryoid.shannon.skNrm, . ~ . - treatment:scale(AHM))

MuMIn::dredge(bryoid.shannon.step) # meas_seq should be kept.

### 2.6.5 final model ----
summary(bryoid.shannon.step)

car::Anova(bryoid.shannon.step)

shannon.bryoid.emm <- emmeans(bryoid.shannon.step, ~ treatment)
pairs(shannon.bryoid.emm)

#' Every level is significantly higher than the clearcut. Most levels are 
#' different between each other as well.





#  ——————————————---------------------------------------------------------------

# 3. Richness models  -------------------------------------------------------------

# Enirely count data; it's appropriate to use poisson, binomial, and negative 
# binomial familites for this regression.

## 3.1 TOTAL  ------------------------------------------------------------------

### 3.1.1 visualization ----

boxplot(richness$TOTAL) # no outliers
hist(richness$TOTAL, breaks=30) # fairly normal
shapiro.test(richness$TOTAL) # p-value = 0.4389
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

#### 3.1.1.1 Colinearity check ----

car::vif(lm(TOTAL ~ scale(AHM) * treatment + preTOTAL, data = richness)) 

# nothing >= 5, but scale(AHM):treatment has a high GVIF with scale(AHM), 
# indicating that this may be a problem.

### 3.1.2 validation ----

# total model, normal distribution

total.richness <- glmmTMB(TOTAL ~ scale(AHM) * treatment + preTOTAL + meas_seq + (1|location/replicate),
                         data = richness,
                         family = gaussian(),
                         REML = FALSE,
                         na.action = "na.fail")

total.richness.lmer <- lme4::lmer(TOTAL ~ scale(AHM) * treatment + preTOTAL + meas_seq + (1|location/replicate),
                                  data = richness)

# check_model
sim <- simulateResiduals(total.richness)
plot(sim)
check_model(sim)

# linear residuals examination:
hist(resid(total.richness), breaks = 30, main = "Residual Distribution", col = "lightblue")

testCategorical(sim, catPred = richness$treatment)
testDispersion(sim)
testOutliers(sim)

qqnorm(resid(total.richness))
qqline(resid(total.richness), col = "red")
shapiro.test(resid(total.richness)) # p-value = 0.05807

### 3.1.3 model selection -----
# Models appear heteroscedastic. total.richness has by far the lowest AIC. 

MuMIn::dredge(total.richness) # nothing to eliminate, ditching interaction term doesn't lower AICc


### 3.1.4 final model ----

summary(total.richness)

car::Anova(total.richness)

pairs(emmeans(total.richness, ~ treatment))

#' Only the clearcut-30 ret are significantly different, with 30 ret having the 
#' highest richness. 60ret is very close to being significant.


##3.2  TREE  -------------------------------------------------------------------

### 3.2.1 visualization ----

boxplot(richness$TREE)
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

tree.richness <- glmmTMB(TREE ~ scale(AHM) * treatment + meas_seq + preTREE + (1|location/replicate),
                          data = richness,
                          family = compois(link = "log"), # compois best
                          REML = FALSE,
                          na.action = "na.fail")

sim <- simulateResiduals(tree.richness)
plot(sim)
check_model(sim)

# linear residuals examination:
hist(resid(tree.richness), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim, form = richness$preTREE)

testCategorical(sim, catPred = richness$treatment)
testDispersion(sim)
testOutliers(sim)

### 3.2.3 model selection  -----

MuMIn::dredge(tree.richness) # strong case to drop interaction

tree.richness.step <- update(tree.richness, 
                             . ~ . - scale(AHM):treatment)

anova(tree.richness.step, tree.richness, test = "LRT") # p = 0.89

summary(tree.richness.step)

### 3.2.4 final model----
summary(tree.richness)

car::Anova(tree.richness)

pairs(emmeans(tree.richness, ~ treatment))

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

shrub.richness <- glmmTMB(SHRUB ~ scale(AHM) * treatment + preSHRUB + meas_seq + (1|location/replicate),
                         data = richness,
                         family = compois(link = "log"),
                         REML = FALSE,
                         na.action = "na.fail")

# check_model
sim <- simulateResiduals(shrub.richness)
plot(sim)
check_model(sim)
diagnose(bryoid.shannon.step)

# linear residuals examination:

hist(resid(shrub.richness), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim, form = richness$preSHRUB)

testCategorical(sim, catPred = richness$treatment)
testDispersion(sim)
testOutliers(sim)

qqnorm(resid(shrub.richness))
qqline(resid(shrub.richness), col = "red")
shapiro.test(resid(shrub.richness)) # p-value = 0.2181

### 3.3.3 selection -----

MuMIn::dredge(shrub.richness) # best model actually keeps everything.

### 3.3.4 final model----

summary(shrub.richness)

car::Anova(shrub.richness)

richness.tot.emm <- emmeans(shrub.richness, ~ treatment)
pairs(richness.tot.emm)

pwpm(richness.tot.emm)



## 3.4 HERB  ------------------------------------------------------------------

### 3.4.1 visualization ----

boxplot(richness$HERB)
hist(richness$HERB, breaks=30) # maybe a bit zero inflated?
qqnorm(richness$HERB)
qqline(richness$HERB) 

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

herb.richness.p <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate),
                          data = richness,
                          family = poisson(link = "log"),
                          REML = FALSE,
                          na.action = "na.fail")
herb.richness.g <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate),
                         data = richness,
                         family = genpois(link = "log"),
                         REML = TRUE,
                         na.action = "na.fail")
herb.richness.c <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate),
                         data = richness,
                         family = compois(link = "log"),
                         REML = FALSE,
                         na.action = "na.fail")
herb.richness.n1 <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate),
                         data = richness,
                         family = nbinom1(link = "log"),
                         REML = FALSE,
                         na.action = "na.fail")
herb.richness.n2 <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate),
                         data = richness,
                         family = nbinom2(link = "log"),
                         REML = FALSE,
                         na.action = "na.fail")
herb.richness.n12 <- glmmTMB(HERB ~ scale(AHM) * treatment + preHERB + meas_seq + (1|location/replicate),
                            data = richness,
                            family = nbinom12(link = "log"),
                            REML = FALSE,
                            na.action = "na.fail")

# check_model
sim <- simulateResiduals(herb.richness.n12)
plot(sim) # n2 and g
check_model(sim) # n2 is winner
compare_performance(herb.richness.p, herb.richness.g, herb.richness.c, herb.richness.n1, herb.richness.n2, herb.richness.n12) # n2 minimize AIC, max r2

# linear residuals examination:

hist(resid(herb.richness), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim, form = richness$preHERB)

testCategorical(sim, catPred = richness$treatment)
testDispersion(sim)
testOutliers(sim)

qqnorm(resid(herb.richness))
qqline(resid(herb.richness), col = "red")
shapiro.test(resid(herb.richness))

### 3.4.3 selection -----

MuMIn::dredge(herb.richness.n2) # dropping interaction improves AICc 1.7
herb.richness.step <- update(herb.richness.n2,
                             . ~ . - scale(AHM):treatment)

anova(herb.richness.n2, herb.richness.step, test = "LRT") # 0.111

compare_performance(herb.richness.n2, herb.richness.step) # small decrease in IC for step.



### 3.4.4 final model----

summary(herb.richness.step)

car::Anova(herb.richness.step)

pairs(emmeans(herb.richness.step, ~ treatment))

#' Most are significant because the control has incredibly low richness, 
#' significantly different from all other levels.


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

bryoid.richness.p <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate),
                           data = richness,
                           family = poisson(link = "log"),
                           ziformula = ~ 1,
                           REML = FALSE,
                           na.action = "na.fail")
bryoid.richness.g <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate),
                           data = richness,
                           family = genpois(link = "log"),
                           ziformula = ~ 1,
                           dispformula = ~ preBRYOID,
                           REML = TRUE,
                           na.action = "na.fail")
bryoid.richness.tg <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate),
                           data = richness,
                           family = truncated_genpois(link = "log"),
                           ziformula = ~ 1,
                           REML = FALSE,
                           na.action = "na.fail")
bryoid.richness.n1 <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate),
                            data = richness,
                            family = nbinom1(link = "log"),
                            ziformula = ~ 1,
                            REML = FALSE,
                            na.action = "na.fail")
bryoid.richness.n2 <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate),
                            data = richness,
                            family = nbinom2(link = "log"),
                            ziformula = ~ 1,
                            REML = FALSE,
                            na.action = "na.fail")
bryoid.richness.tn1 <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate),
                             data = richness,
                             family = truncated_nbinom1(link = "log"),
                             ziformula = ~ 1,
                             REML = FALSE,
                             na.action = "na.fail")

plot(fitted(bryoid.richness.tn1), residuals(bryoid.richness.tn1, type="pearson"))

# check_model
sim <- simulateResiduals(bryoid.richness.n2) # g, n1 DOPE
plot(sim) 
check_model(sim) # all kinda divergent
compare_performance(bryoid.richness.p, bryoid.richness.g, bryoid.richness.tg, bryoid.richness.n1, bryoid.richness.n2, bryoid.richness.tn1) # n2 minimize AIC, max r2

# linear residuals examination:

hist(resid(bryoid.richness.n1), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim, form = richness$preBRYOID)

testCategorical(sim, catPred = richness$treatment)
testDispersion(sim)
testOutliers(sim)

qqnorm(resid(bryoid.richness.n1))
qqline(resid(bryoid.richness.n1), col = "red")
shapiro.test(resid(bryoid.richness.n1))

### 3.5.3 selection -----

MuMIn::dredge(bryoid.richness.n1) # dropping interaction improves AICc 5.5
bryoid.richness.step <- update(bryoid.richness.n1,
                             . ~ . - scale(AHM):treatment)

anova(bryoid.richness.n1, bryoid.richness.step, test = "LRT") # p = 0.4363

compare_performance(bryoid.richness.n1, bryoid.richness.step) # small decrease in IC for step.


### 3.5.4 final model----

summary(bryoid.richness.step)

car::Anova(bryoid.richness.step)

richness.tot.emm <- emmeans(bryoid.richness.step, ~ treatment)
pairs(richness.tot.emm)

pwpm(richness.tot.emm)


## 3.6 VEG GROUP --------------------------------------------------------------

### 3.6.1 visualization  ----
explore_variables(veg_long, "richness", c("retention", "canopy", "AHM", "pre_richness"))
hist(veg_long$richness, breaks=20) # very right skewed. Zero inflated. Log normal, ziGamma, inverse gaussian?
hist(sqrt(veg_long$richness), breaks = 20)
qqnorm(veg_long$richness)
shapiro.test(sqrt(veg_long$richness)) # p-value = 0.4389

### 3.6.2 model and validation ----
vegGroup.richness <- glmmTMB(richness ~ relevel(vegGroup, ref = "TREE") + treatment * scale(AHM) + pre_richness + meas_seq + (1|location/replicate),
                            data = veg_long,
                            family = compois(link = "log"),
                            ziformula = ~ 1,
                            REML = FALSE,
                            na.action = "na.fail")

vegGroup.richness.2 <- glmmTMB(richness ~ relevel(vegGroup, ref = "TREE") + treatment * scale(AHM) + pre_richness + meas_seq + (1|location/replicate),
                               data = veg_long,
                               family = nbinom1(link = "log"), #gen, n1,
                               ziformula = ~ 1,
                               dispformula = ~ 1,
                               REML = FALSE,
                               na.action = "na.fail")


sim <- simulateResiduals(vegGroup.richness.3)
plot(sim)
check_model(sim)
check_collinearity(vegGroup.richness)

compare_performance(vegGroup.richness, vegGroup.richness.2, vegGroup.richness.3) # nbinom1 is the winner. WAY higher R2, better AIC

hist(resid(vegGroup.richness), breaks = 30, main = "Residual Distribution", col = "lightblue")

testCategorical(sim, catPred = veg_long$treatment)
testDispersion(sim)
testOutliers(sim)

qqnorm(resid(vegGroup.richness.2))
qqline(resid(vegGroup.richness.2), col = "red")

### 2.2.3 model selection ----
MuMIn::dredge(vegGroup.richness.2)

# Drop the interaction term improves AICc by 3 <-!!! except that the model doesn't converge without the interaction.
vegGroup.richness.drop <- update(vegGroup.richness.2, . ~ . - treatment:scale(AHM))




#  ——————————————---------------------------------------------------------------

# 4. Interaction exploration ---------------------------------------------------

## 4.1 Total ----

## 4.2 Trees ----

## 4.3 Shrubs and herbs ------------
#' Shrubs have a negative aridity effect that gets increasingly positive with 
#' retention. The sign actually flips in complete retention so dryer sites are 
#' predicted to have higher shannon and richness.

### 4.3.1 shrub interaction plot ----

# pulling `plot_interaction()` from vegModelPlots.R
plot_interaction(shrub.shannon) + ylab("Linear predictor") + theme(legend.position = "none") + plot_interaction(shrub.richness) + theme(axis.title.y = element_blank())

### 4.3.2 emtrends ----

emtrends(shrub.shannon, pairwise ~ treatment, var = "AHM")
emtrends(shrub.richness, pairwise ~ treatment, var = "AHM")



#  ——————————————---------------------------------------------------------------

# 5. Percent Cover (not done yet) ----------------------------------------------

boxplot(veg_long$total_pct) # tons of upper outliers
hist(veg_long$total_pct, breaks=30) # heavily tailed
qqnorm(veg_long$total_pct)
qqline(veg_long$total_pct) # small left skew apparent on qqplot; treat as gaussian

explore_variables(richness, "TOTAL", c("AHM","canopy", "retention", "preTOTAL", "BRYOID", "HERB", "SHRUB", "TREE", "GERMINANT"))

fitdistrplus::plotdist((veg_long$total_pct
                        ))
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

#### 4.0.1 Colinearity check ----

car::vif(lm(TOTAL ~ scale(AHM) * treatment + preTOTAL, data = richness)) 

# nothing >= 5, but scale(AHM):treatment has a high GVIF with scale(AHM), 
# indicating that this may be a problem.

### 3.1.2 validation ----

# total model, normal distribution

total.richness <- glmmTMB(TOTAL ~ scale(AHM) * treatment + preTOTAL + meas_seq + (1|location/replicate),
                          data = richness,
                          family = gaussian(),
                          REML = FALSE,
                          na.action = "na.fail")

total.richness.lmer <- lme4::lmer(TOTAL ~ scale(AHM) * treatment + preTOTAL + meas_seq + (1|location/replicate),
                                  data = richness)

# check_model
sim <- simulateResiduals(total.richness)
plot(sim)
check_model(sim)

# linear residuals examination:
hist(resid(total.richness), breaks = 30, main = "Residual Distribution", col = "lightblue")

testCategorical(sim, catPred = richness$treatment)
testDispersion(sim)
testOutliers(sim)

qqnorm(resid(total.richness))
qqline(resid(total.richness), col = "red")
shapiro.test(resid(total.richness)) # p-value = 0.05807

### 3.1.3 model selection -----
# Models appear heteroscedastic. total.richness has by far the lowest AIC. 

MuMIn::dredge(total.richness) # nothing to eliminate, ditching interaction term doesn't lower AICc


### 3.1.4 final model ----

summary(total.richness)

car::Anova(total.richness)

richness.tot.emm <- emmeans(total.richness, ~ treatment)
pairs(richness.tot.emm)

# Significance matrix (p-values in upper triangle, differences in lower):
pwpm(richness.tot.emm)

# Effect sizes, maybe lets not go this route.
eff_size(richness.tot.emm)

veg_long



veg %>%
  dplyr::reframe(richness = n_distinct(spp),
                 .by = c(treatment, vegGroup)) %>%
  arrange(treatment, vegGroup)
  




# 5. Clean up ------------------------------------------------------------------

# The models that are kept all appear again in a separate, cleaner script. 
# This script is just to show my work, so you can safely clear the global 
# environment and proceed to "<script name here>".

rm(list = ls())
