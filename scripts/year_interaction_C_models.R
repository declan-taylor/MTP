#' Run all the setup in carbonAnalysis.R. These are just the models with more 
#' interactions. Singularity in random effects is a bigger problem so RE structure
#' is reduced. AHM being a fixed effect makes it okay-ish to remove rep as an RE.
#' Full model statement (all are based off):
#'    total ~ scale(AHM) * treatment * year + scale(pre_total) + (1|location/rep)

C <- dplyr::filter(C, treatment != "control")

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
View(print(pairs(emmeans(total, ~ treatment * year))))

View(print(pairs(emmeans(total, ~ treatment))))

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

# Tweedie
m.twee <- glmmTMB(above_total ~ scale(AHM) * treatment * year + scale(pre_above_total) + (1 | location),
                  family = tweedie(link="log"),
                  data = C,
                  REML = FALSE) # not converging with the meas_seq interaction term

### 3.2.3 validation ----
#m.twee, m.logN, m.Gam

performance::check_collinearity(m.twee, interaction = FALSE)

# linear residuals examination:
hist(resid(m.twee), breaks = 30, main = "Residual Distribution", col = "lightblue") # twee has very thin tails

sim.twee <- simulateResiduals(m.twee)
sim.Gam <- simulateResiduals(m.Gam)
sim.logN <- simulateResiduals(m.logN)

plot(sim.logN) # Gam is best, logN fails

testCategorical(sim.Gam, catPred = m.Gam$frame$treatment) # Significant Levene test
testDispersion(sim.Gam) # 
testOutliers(sim.Gam)

### 3.2.4 model reduction ----

attr(terms(m.Gam), "term.labels")

View(
  candidate_models_table(m.Gam,
                         "scale(AHM):treatment", "scale(pre_above_total)", "meas_seq")
) #full and drop.meas are indistinguishable.

above.total <-  glmmTMB(above_total ~ scale(AHM) * treatment * year + scale(pre_above_total) + (1|location),
                        family = Gamma(link="log"),
                        data = C,
                        # DISPFORMULA?
                        REML = FALSE)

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
testDispersion(sim.twee) # underdispersed
testOutliers(sim.twee)

### 3.3.4 model reduction ----

live.trees <- glmmTMB(live_trees ~ scale(AHM) * treatment * year + scale(pre_live_trees) + (1 | location/rep),
                      dispformula = ~ treatment,
                      family = tweedie(link="log"),
                      data = C)

summary(live.trees)
