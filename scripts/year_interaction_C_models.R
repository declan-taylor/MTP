#' Run all the setup in carbonAnalysis.R. These are just the models with more 
#' interactions. Singularity in random effects is a bigger problem so RE structure
#' is reduced. AHM being a fixed effect makes it okay-ish to remove rep as an RE.
#' Full model statement (all are based off):
#'    total ~ scale(AHM) * treatment * year + scale(pre_total) + (1|location/rep)

# 2. Data prep -----------------------------------------------------------------
C <- dplyr::filter(C, treatment != "control")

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
m.Gam <- glmmTMB(total ~ scale(AHM) * treatment * year + scale(pre_total) + 
                   (1|location),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

# log-normalized gaussian to address right-skew 
m.logN <- glmmTMB(total ~  scale(AHM) * treatment * year + scale(pre_total) +
                    (1 | location),
                  data = C,
                  family = lognormal(link = "log"),
                  REML = FALSE)
# non-log normalized for comparison
m.N <- glmmTMB(total ~  scale(AHM) * treatment * year + scale(pre_total) +
                 (1 | location/rep),
               data = C,
               family = gaussian(),
               REML = FALSE)

# Tweedie, just spinning it's wheels / timing out.
# m.twee <- glmmTMB(total ~  scale(AHM) * treatment * year + scale(pre_total) + 
#                    (1 | location/rep),
#                  family = tweedie(),
#                  data = C,
#                  REML = FALSE)

### 3.1.3 validation ----
# m.logN, m.N, m.Gam, m.twee

performance::check_collinearity(m.logN, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # logN looks the best, the other two are outlier-affected.

sim.Gam <- simulateResiduals(m.Gam)
sim.N <- simulateResiduals(m.N)
sim.logN <- simulateResiduals(m.logN)
sim.twee <- simulateResiduals(m.twee)

plot(sim.logN) # mGam the best

performance::check_singularity(m.Gam) # gotta drop rep, fixes problem
testCategorical(sim.logN, catPred = m.logN$frame$treatment) # logN fails
testDispersion(sim.logN) # 
testOutliers(sim.Gam) # Gam & logN are the best

# Go with gamma

total <- glmmTMB(total ~ scale(AHM) * treatment * year + scale(pre_total) + 
                   (1|location),
                 family = Gamma(link="log"),
                 data = C)

### 3.1.4 total carbon analysis ----

summary(total)

# Marginal means averaged over distribution of AHM
View(print(emmeans(total, ~ treatment * year,
                   type = "response")
           ))

View(print(pairs(emmeans(total, ~ treatment, type = "response"))))

pwpp(total.emm)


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
 
m.Gam <- glmmTMB(above_total ~ scale(AHM) * treatment * year + scale(pre_above_total) + (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

# Log normal (gaussian w log-link)
C$above_total_shift <- C$above_total + 0.001

m.logN <- glmmTMB(above_total ~ scale(AHM) * treatment * year + scale(pre_above_total) + (1|location/rep),
                  family = gaussian(link="log"),
                  data = C,
                  REML = FALSE)

# Log N but different and probably better
m.logN.2 <- glmmTMB(above_total ~ scale(AHM) * treatment * year + scale(pre_above_total) + (1|location/rep),
                  family = lognormal(),
                  data = C,
                  REML = FALSE)


# Tweedie
m.twee <- glmmTMB(above_total ~ scale(AHM) * treatment * year + scale(pre_above_total) + (1 | location),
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

above.total <-  glmmTMB(above_total ~ scale(AHM) * treatment * year + scale(pre_above_total) + (1|location),
                        family = Gamma(link="log"),
                        data = C,
                        REML = FALSE)

summary(above.total)

### 3.2.5 above_total analysis ----

# Marginal means averaged over distribution of AHM
View(print(emmeans(above.total, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(above.total, ~ treatment,
                         type = "response"))))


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

m.ziG <- glmmTMB(live_trees ~ year * scale(AHM) * treatment + scale(pre_live_trees) + (1|location/rep),
                 data = C,
                 family = ziGamma(link = "inverse"),
                 ziformula = ~ treatment,
                 REML = FALSE) # Error in fitTMB(TMBStruc) : negative log-likelihood is NaN at starting parameter values

m.twee <- glmmTMB(live_trees ~ year * scale(AHM) * treatment + scale(pre_live_trees) + (1|location/rep),
                  family = tweedie(link="log"),
                  dispformula = ~ treatment,
                  data = C,
                  REML = FALSE)

# Could add any positive value for log transformation of live_trees, some suggest
# half of minimum positive value.
min(C$live_trees[C$live_trees > 0], na.rm = TRUE) # 0.001081104
# 0.001081104 / 2 = 0.000540552

m.logN <- glmmTMB((live_trees + 0.000540552) ~ year * scale(AHM) * treatment + scale(pre_live_trees) + (1|location/rep),
                  family = lognormal(),
                  data = C, REML = FALSE)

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


live.trees <- glmmTMB(live_trees ~ scale(AHM) * treatment * year + scale(pre_live_trees) + (1 | location/rep),
                      dispformula = ~ treatment, # REQUIRED
                      family = tweedie(link="log"),
                      data = C)
### 3.3.4 model analysis ----

summary(live.trees)

View(print(emmeans(live.trees, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(live.trees, ~ treatment,
                         type = "response"))))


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

dead.trees <- glmmTMB(dead_trees ~ year * scale(AHM) * treatment + scale(pre_dead_trees) + (1|location/rep),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

# Go with ziG, it is the best

### 3.4.4 EMMs ----
View(print(emmeans(dead.trees, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(dead.trees, ~ treatment,
                         type = "response"))))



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

m.ziG <- glmmTMB(understory ~ year * scale(AHM) * treatment + scale(pre_dead_trees) + (1|location/rep),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(understory ~ year * scale(AHM) * treatment + scale(pre_dead_trees) + (1|location/rep),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)

m.logN <- glmmTMB(understory ~ year * scale(AHM) * treatment + scale(pre_dead_trees) + (1|location/rep),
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

plot(sim.logN) # twee does better on quantile deviations, only one to fully pass

testCategorical(sim.twee, catPred = m.twee$frame$treatment)
testDispersion(sim.twee)
testOutliers(sim.twee)

understory <- glmmTMB(understory ~ year * scale(AHM) * treatment + scale(pre_dead_trees) + (1|location/rep),
                      family = tweedie(link = "log"),
                      data = C,
                      REML = FALSE)

### 3.5.4 EMMs ----
View(print(emmeans(understory, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(understory, ~ treatment,
                         type = "response"))))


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

m.Gam <- glmmTMB(debris ~ year * scale(AHM) * treatment + scale(pre_debris) + (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

m.logN <- glmmTMB(debris ~ year * scale(AHM) * treatment + scale(pre_debris) + (1|location/rep),
                  family = lognormal(link = "log"),
                  data = C,
                  REML = FALSE)

### 3.6.3 validation ----
# m.logN, m.Gam

performance::check_collinearity(m.logN, interaction = TRUE)

# linear residuals examination:
hist(resid(m.logN), breaks = 30, main = "Residual Distribution", col = "lightblue") # Gam looks great

sim.Gam <- simulateResiduals(m.Gam) # passes KS but quantile deviations are worse.
sim.logN <- simulateResiduals(m.logN) # fails KS but better quantile deviations

plot(sim.Gam)

testCategorical(sim.Gam, catPred = m.Gam$frame$treatment)
testDispersion(sim.logN)
testOutliers(sim.Gam)

plotResiduals(sim.Gam, m.Gam$frame$`year`)
plotResiduals(sim.logN, m.logN$frame$`scale(AHM)`) #combined adjusted quantile test significant for both.
plotResiduals(sim.Gam, m.Gam$frame$`scale(pre_debris)`) #Gam is better but still has lower-quantile 

debris <- glmmTMB(debris ~ year * scale(AHM) * treatment + scale(pre_debris) + (1|location/rep),
                  family = Gamma(link="log"),
                  data = C)

### 3.6.4 marginal means ----
summary(debris)

View(print(emmeans(debris, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(debris, ~ treatment,
                         type = "response"))))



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

m.Gam <- glmmTMB(below_total ~ year * scale(AHM) * treatment + scale(pre_below_total) + (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

m.N <- glmmTMB(below_total ~ year * scale(AHM) * treatment + scale(pre_below_total) + (1|location/rep),
               family = gaussian(link = "identity"),
               data = C, 
               REML = FALSE) # non-convergence.

m.logN <- glmmTMB(below_total ~ year * scale(AHM) * treatment + scale(pre_below_total) + (1|location/rep),
                  family = lognormal(link = "log"),
                  data = C,
                  REML = FALSE)

m.twee <- glmmTMB(below_total~ year * scale(AHM) * treatment + scale(pre_below_total) + (1|location/rep),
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

below.total <- glmmTMB(below_total ~ year * scale(AHM) * treatment + scale(pre_below_total) + (1|location/rep),
                       family = Gamma(link="log"),
                       data = C)

### 3.7.4 below_total marginal means ----

summary(below.total)


View(print(emmeans(below.total, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(below.total, ~ treatment,
                         type = "response"))))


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

m.ziG <- glmmTMB(roots ~ year * scale(AHM) * treatment + scale(pre_roots) + (1|location/rep),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(roots ~ year * scale(AHM) * treatment + scale(pre_roots) + (1|location/rep),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)

### 3.8.3 validation ----
# m.ziG, m.twee

performance::check_collinearity(m.ziG, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # similar

sim.ziG <- simulateResiduals(m.ziG)
sim.twee <- simulateResiduals(m.twee) # clear winner

plot(sim.ziG) # Twee better

testCategorical(sim.twee, catPred = m.twee$frame$treatment) # both significant test for homogeneity of variances, not major
testDispersion(sim.twee)
testOutliers(sim.twee) 

tapply(residuals(sim.twee, type = "response"), m.twee$frame$treatment, sd) # max / min SD = 1.46...heteroskedasticity is sig in Levene Test

roots <- glmmTMB(roots ~ year * scale(AHM) * treatment + scale(pre_roots) + (1|location/rep),
                 family = tweedie(link = "log"),
                 dispformula = ~ treatment,
                 data = C)

### 3.8.4 roots carbon analysis ----

summary(roots)

View(print(emmeans(roots, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(roots, ~ treatment,
                         type = "response"))))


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

m.ziG <- glmmTMB(ff ~ year * scale(AHM) * treatment + scale(pre_ff) + (1|location/rep),
                 family = ziGamma(link="log"),
                 ziformula = ~ 1,
                 data = C,
                 REML = FALSE)

m.twee <- glmmTMB(ff ~ year * scale(AHM) * treatment + scale(pre_ff) + (1|location/rep),
                  family = tweedie(link = "log"),
                  data = C,
                  REML = FALSE)


m.Gam <- glmmTMB((ff + 0.001) ~ year * scale(AHM) * treatment + scale(pre_ff) + (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)


m.logN <- glmmTMB((ff + 0.001) ~ year * scale(AHM) * treatment + scale(pre_ff) + (1|location/rep),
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

# Selecting tweedie because it makes the most conceptual sense.

ff <- glmmTMB(ff ~ year * scale(AHM) * treatment + scale(pre_ff) + (1|location/rep),
              family = tweedie(link = "log"),
              data = C)

### 3.9.4 ff marg means ----

summary(ff)

View(print(emmeans(ff, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(ff, ~ treatment,
                         type = "response"))))
  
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

m.Gam <- glmmTMB(soil_min ~ year * scale(AHM) * treatment + scale(pre_soil_min) + (1|location/rep),
                 family = Gamma(link = "log"),
                 data = C,
                 REML = FALSE)

m.logN <- glmmTMB(soil_min ~ year * scale(AHM) * treatment + scale(pre_soil_min) + (1|location/rep),
                  family = lognormal(),
                  data = C,
                  REML = FALSE)

m.twee <- glmmTMB(soil_min ~ year * scale(AHM) * treatment + scale(pre_soil_min) + (1|location/rep),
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

plot(sim.logN) # gam much better

testCategorical(sim.logN, catPred = m.logN$frame$treatment) # Gam good
testDispersion(sim.Gam) # Gam fails
testOutliers(sim.Gam)  # Gam good

plotResiduals(sim.Gam, m.Gam$frame$`scale(AHM)`) # bad; adding a dispersion formula for AHM improves
plotResiduals(sim.Gam, m.Gam$frame$`scale(pre_below_total)`) # upper is slightly off

# Add a disp formula
soil.min <- glmmTMB(soil_min ~ year * scale(AHM) * treatment + scale(pre_soil_min) + (1|location/rep),
                   family = Gamma(link="log"),
                   dispformula = ~ scale(AHM),
                   data = C,
                   REML = FALSE)

plot(simulateResiduals(soil.min)) # still fails disp test but it's very close. will accept without further transformations.

### 3.10.4 soil.min marg means ----

summary(soil.min)

View(print(emmeans(soil.min, ~ treatment * year,
                   type = "response")))

View(print(pairs(emmeans(soil.min, ~ treatment,
                         type = "response"))))
