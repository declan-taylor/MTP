library(lattice)
library(glmmTMB)
library(performance)
library(DHARMa)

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
         ylab = paste(response_var_as_string, "Shannon (H)"),
         panel=function(x, y, subscripts,...){
           panel.grid(h =- 1, v = 2)
           panel.points(x, y, col = 1, pch = 16)
           panel.loess(x, y, span = 0.7, col=1, lwd=2)
         })
}

# Load data
source("./scripts/vegData.R")

#  ——————————————   ----
# Shannon----
# Drop RF replicate 4, since there are no pre-measurements at it.
shannon <- filter(shannon, 
                  !(location == "RF" & replicate == 4)) # Removing the site with incomplete prelogging measurements
richness <- filter(richness,
                   !(location =="RF" & replicate == 4))

## TOTAL----
### visualization - total shannon ----
boxplot(shannon$TOTAL)
# Three zero values; they are outliers in the boxplot. Not a big deal.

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

#### model validation - total shannon ----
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

# check_model
check_model(total.shannon)
check_model(total.shannon.2) # worse linearity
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

#### model selection - total shannon -----
# Models appear heteroscedastic. total.shannon has by far the lowest AIC. 
compare_performance(total.shannon, total.shannon.2, total.shannon.3, total.shannon.4) # Keep total.shannon or .2.

MuMIn::dredge(total.shannon) # Full model looking good, second best, includes AHM, insignificant difference to AIC.
MuMIn::dredge(total.shannon.2) # Interaction term indicates lower AICc (299 vs 292). 

summary(total.shannon.2) # AHM/treatment interactions are insignificant (p > 0.3).
rm(list = ls(pattern = "total.shannon."))

### total - final model----
summary(total.shannon)

# Results table for stimates and standard error in the model.
broom.mixed::tidy(
  total.shannon, effects = "fixed") %>%  # conflict between broom and MuMIn??
  mutate(std_est = estimate / std.error) # Standardization: β / SE(β)

car::Anova(total.shannon)

shannon.tot.emm <- emmeans(total.shannon, ~ treatment)
pairs(shannon.tot.emm)

# Significance matrix (p-values in upper triangle, differences in lower):
pwpm(shannon.tot.emm)

# Effect sizes, maybe lets not go this route.
eff_size(shannon.tot.emm)



## >> Total by veg group ----
explore_variables(veg_long, "shannon", c("retention", "canopy", "AHM", "pre_shannon"))
hist(veg_long$shannon, breaks=20) # very right skewed. Zero inflated. Log normal, ziGamma, inverse gaussian?
hist(sqrt(veg_long$shannon), breaks = 20)
qqnorm(veg_long$shannon)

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

#MuMIn::dredge(vegGroup.shannon)
model_performance(vegGroup.shannon)
summary(vegGroup.shannon)
car::Anova(vegGroup.shannon)



## TREES ---- 
### visualization - trees----
hist(shannon$TREE, breaks=20) # very right skewed. Zero inflated. Log normal, ziGamma, inverse gaussian?
hist(sqrt(shannon$TREE), breaks = 20)
plot(shannon$canopy, shannon$TREE, xlab = "Canopy", 
     ylab = "Shannon")
qqnorm(shannon$TREE)

explore_variables(shannon, "TREE", c("retention", "canopy", "AHM", "preTREE"))

ggplot(data=shannon, aes(scale(AHM), TREE))+geom_point()+geom_smooth()
#### model - trees----
# Models will not converge with meas_seq as fixed; singular with meas_seq as random.

tree.shannon.twee <- glmmTMB(TREE ~ scale(AHM) * treatment + preTREE + meas_seq + (1|location/replicate), 
                        data = shannon,
                        family = tweedie(link = "log"),
                        start=list(psi=qlogis(1.3 - 1)), 
                        map = list(psi=factor(NA)),
                        ziformula = ~ treatment + preTREE,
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
                              ziformula = ~ treatment + preTREE,
                              na.action = "na.fail") 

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

MuMIn::dredge(tree.shannon.skNrm) # keep all terms. No clearly superior version.
tree.shannon.step <- update(tree.shannon.skNrm, . ~ . - meas_seq)
compare_performance(tree.shannon.skNrm, tree.shannon.step)

### trees - final model ----
summary(tree.shannon.skNrm)
car::Anova(tree.shannon.skNrm)

shannon.tree.emm <- emmeans(tree.shannon.skNrm, ~ treatment)
pairs(shannon.tree.emm)

# Significance matrix (p-values in upper triangle, differences in lower):
pwpm(shannon.tot.emm)

# Effect sizes, maybe lets not go this route.
eff_size(shannon.tot.emm)





## SHRUBS ----
### visualization ----
hist(shannon$SHRUB, breaks=20)
hist(sqrt(shannon$SHRUB), breaks=20)
shapiro.test((shannon$SHRUB)) # p-value = 4.945e-05
qqnorm((shannon$SHRUB)) # sqrt and log dont help.

ggplot(data = shannon %>% filter(SHRUB == 0),
       aes(preSHRUB))+
  geom_bar() # fewer zeros in control but generally, they're spread across treatments

explore_variables(shannon, "SHRUB", c("retention", "canopy", "AHM", "preSHRUB"))

#### model ----
shrub.shannon.ziGam <- glmmTMB(SHRUB ~ scale(AHM) * treatment + preSHRUB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = ziGamma(link = "log"), #0 inflated gamma
                              ziformula = ~ 1)

shrub.shannon.twee <- glmmTMB(SHRUB ~ scale(AHM) + treatment + preSHRUB + meas_seq + (1|location/replicate), 
                             data = shannon,
                             family = tweedie(link = "log"),
                             #start=list(psi=qlogis(1.3 - 1)), 
                             #map = list(psi=factor(NA)),
                             ziformula = ~ 1,
                             na.action = "na.fail")

shrub.shannon.skNrm <- glmmTMB(SHRUB ~ scale(AHM) * treatment + preSHRUB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = skewnormal(link = "identity"),
                              ziformula = ~ 1,
                              na.action = "na.fail")

#### verification----
compare_performance(shrub.shannon.ziGam, shrub.shannon.twee, shrub.shannon.skNrm) #twee is SO MUCH BETTER

sim.ziGam <- simulateResiduals(shrub.shannon.ziGam)
sim.twee <- simulateResiduals(shrub.shannon.twee)
sim.skNrm <- simulateResiduals(shrub.shannon.skNrm)

plot(sim.ziGam) 
plot(sim.twee)
plot(sim.skNrm) # winner

check_model(sim.ziGam)
check_model(sim.twee) # winner
check_model(sim.skNrm)

MuMIn::dredge(shrub.shannon.twee) # dropped the interaction term above.

### shrubs - final model ----
summary(shrub.shannon.twee)
car::Anova(shrub.shannon.twee)

shannon.shrub.emm <- emmeans(shrub.shannon.twee, ~ treatment)
pairs(shannon.shrub.emm)



## HERBS ----
### visualization ----
hist(shannon$HERB, breaks=20)
hist(sqrt(shannon$HERB), breaks=20)
shapiro.test((shannon$HERB)) # p-value = 4.945e-05
qqnorm((shannon$HERB)) # sqrt and log dont help.

ggplot(data = shannon %>% filter(HERB == 0),
       aes(treatment, HERB))+
  geom_bar() # most zeros occur in retention[0:0.3]

explore_variables(shannon, "HERB", c("retention", "canopy", "AHM", "preHERB"))

#### model ----
herb.shannon.ziGam <- glmmTMB(HERB ~ scale(AHM) + treatment + preHERB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = ziGamma(link = "log"), #0 inflated gamma
                              ziformula = ~ treatment
)

herb.shannon.twee <- glmmTMB(HERB ~ scale(AHM) + treatment + preHERB + meas_seq + (1|location/replicate), 
                             data = shannon,
                             family = tweedie(link = "log"),
                             #start=list(psi=qlogis(1.3 - 1)), 
                             #map = list(psi=factor(NA)),
                             ziformula = ~ 1,
                             na.action = "na.fail")

herb.shannon.skNrm <- glmmTMB(HERB ~ scale(AHM) + treatment + preHERB + meas_seq + (1|location/replicate), 
                              data = shannon,
                              family = skewnormal(link = "identity"),
                              #ziformula = ~ 1,
                              na.action = "na.fail")

#### verification----
compare_performance(herb.shannon.ziGam, herb.shannon.twee, herb.shannon.skNrm) #twee is SO MUCH BETTER

sim.ziGam <- simulateResiduals(herb.shannon.ziGam)
sim.twee <- simulateResiduals(herb.shannon.twee)
sim.skNrm <- simulateResiduals(herb.shannon.skNrm)

plot(sim.ziGam) 
plot(sim.twee)
plot(sim.skNrm) # winner

check_model(sim.skNrm)

MuMIn::dredge(herb.shannon.skNrm) # dropped the interaction term above.

### herbs - final model ----
summary(herb.shannon.skNrm)
car::Anova(herb.shannon.skNrm)

shannon.herb.emm <- emmeans(herb.shannon.skNrm, ~ treatment)
pairs(shannon.herb.emm)





## BRYOIDS ----
### visualization - bryoids----
hist(scale(shannon$preBRYOID), breaks=20) # a ton of zeros
qqnorm(sqrt(shannon$BRYOID))
explore_variables(shannon, "BRYOID", c("retention", "canopy", "AHM", "preBRYOID"))
#### model - bryoids ----
# ziGam is probably best but not a good fit, twee was tried but is garbage.

bryoid.shannon.ziGam <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + (1|location/replicate), 
                                data = shannon,
                                family = ziGamma(link = "log"), #0 inflated gamma
                                ziformula = ~ 1,
                                na.action = "na.fail")  #tons of NA values
bryoid.shannon.skNrm <- glmmTMB(BRYOID ~ scale(AHM) * treatment + preBRYOID + meas_seq + (1|location/replicate), 
                                data = shannon,
                                family = skewnormal(link = "identity"),
                                # ziformula = ~ treatment, # BETTER WITHOUT ZERO INFLATION
                                na.action = "na.fail")

#### verify model - bryoids ----
sim.ziGam <- simulateResiduals(bryoid.shannon.ziGam)
sim.skNrm <- simulateResiduals(bryoid.shannon.skNrm)

plot(sim.ziGam) #THAT'S A DUB (with ziFormula ~ treatment)
plot(sim.skNrm) # Even better!

check_model(sim.ziGam) # good posterior
check_model(sim.skNrm) # better except posterior

check_singularity(bryoid.shannon.ziGam) # ziGam is singular

compare_performance(bryoid.shannon.ziGam, bryoid.shannon.skNrm) # skNrm has lower AIC

### bryoids - final model ----
MuMIn::dredge(bryoid.shannon.skNrm) # Droping the interaction improves AIC by 6, to 3 off the best.
bryoid.shannon.step <- update(bryoid.shannon.skNrm, . ~ scale(AHM) + treatment + preBRYOID + meas_seq + (1|location/replicate))
summary(bryoid.shannon.step)

car::Anova(bryoid.shannon.step)

shannon.bryoid.emm <- emmeans(bryoid.shannon.step, ~ treatment)
pairs(shannon.bryoid.emm)











#  ——————————————   ----
# Richness ----
## TOTAL----
### visualization - total richness ----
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

# Colinearity
# If you have categorical predictions, you will get generalized VIFs (GVIFs).
car::vif(lm(TOTAL ~ scale(AHM) * treatment + preTOTAL, data = richness)) # nothing >= 5.

#### model validation - total richness ----
# total model, normal distribution
total.richness <- glmmTMB(TOTAL ~ scale(AHM) * treatment + preTOTAL + meas_seq + (1|location/replicate),
                         data = richness,
                         family = poisson(),
                         ziformula = ~ 1,
                         REML = FALSE,
                         na.action = "na.fail")

# check_model
sim <- simulateResiduals(total.richness)
plot(sim)
check_model(sim)

# linear residuals examination:
hist(resid(total.richness), breaks = 30, main = "Residual Distribution", col = "lightblue")
plotResiduals(sim, form = richness$preTOTAL)

testCategorical(sim, catPred = richness$treatment)
testDispersion(sim)
testOutliers(sim)

qqnorm(resid(total.richness))
qqline(resid(total.richness), col = "red")
shapiro.test(resid(total.richness)) # p-value = 0.01569

#### model selection - total richness -----
# Models appear heteroscedastic. total.richness has by far the lowest AIC. 
compare_performance(total.richness, total.richness.2, total.richness.3, total.richness.4) # Keep total.richness or .2.

MuMIn::dredge(total.richness) # Full model looking good, second best, includes AHM, insignificant difference to AIC.
MuMIn::dredge(total.richness.2) # Interaction term indicates lower AICc (299 vs 292). 

summary(total.richness.2) # AHM/treatment interactions are insignificant (p > 0.3).
rm(list = ls(pattern = "total.richness."))

### total - final model----
summary(total.richness)

# Results table for stimates and standard error in the model.
broom.mixed::tidy(
  total.richness, effects = "fixed") %>%  # conflict between broom and MuMIn??
  mutate(std_est = estimate / std.error) # Standardization: β / SE(β)

car::Anova(total.richness)

richness.tot.emm <- emmeans(total.richness, ~ treatment)
pairs(richness.tot.emm)

# Significance matrix (p-values in upper triangle, differences in lower):
pwpm(richness.tot.emm)

# Effect sizes, maybe lets not go this route.
eff_size(richness.tot.emm)

