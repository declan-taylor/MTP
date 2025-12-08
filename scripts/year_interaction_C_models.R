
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
              se = FALSE) # more carbon year 2 than 1, decreases with AHM.

car::vif(lm(total ~ scale(AHM) * treatment + pre_total, data = C), type = 'predictor') # nothing > 2.1

### 3.1.2 candidate models -----------------------------------------------------

# Gamma, pretty good shape match?
m.Gam <- glmmTMB(total ~ scale(AHM) * treatment * meas_seq + scale(pre_total) + 
                   (1|location/rep),
                 family = Gamma(link="log"),
                 data = C,
                 REML = FALSE)

# log-normalized gaussian to address right-skew 
m.logN <- glmmTMB(total ~  scale(AHM) * treatment * meas_seq + scale(pre_total) +
                    (1 | location/rep),
                  data = C,
                  family = lognormal(link = "log"),
                  REML = FALSE)
# non-log normalized for comparison
m.N <- glmmTMB(total ~  scale(AHM) * treatment * meas_seq + scale(pre_total) +
                 (1 | location/rep),
               data = C,
               family = gaussian(),
               REML = FALSE)

# Tweedie, just spinning it's wheels / timing out.
m.twee <- glmmTMB(total ~  scale(AHM) * treatment * meas_seq + scale(pre_total) + 
                    (1 | location/rep),
                  family = tweedie(),
                  data = C,
                  REML = FALSE)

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

testCategorical(sim.logN, catPred = m.logN$frame$treatment) #all pass
testDispersion(m.logN) # std normal is worst
testOutliers(sim.logN) # Gam & logN are the best

# Go with gamma as it better suits glmm philosophy.

### 3.1.4 model reduction ----

attr(terms(m.Gam), "term.labels")
#View(
candidate_models_table(m.Gam,
                       "scale(AHM):treatment", "scale(pre_total)", "meas_seq") #drop_interaction is best as long as sensitivity checks are done.
#)
total <- glmmTMB(total ~ scale(AHM) * treatment * year + scale(pre_total) + 
                   (1|location/rep),
                 family = Gamma(link="log"),
                 data = C)
summary(total)

### 3.1.5 total carbon analysis ----

# Marginal means averaged over distribution of AHM
total.emm <- emmeans(total, ~ treatment)
pairs(total.emm)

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

hist(C$above_total, breaks=30) # very right skewed. data's whack.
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
              se = FALSE)

performance::check_collinearity(lm(above_total ~ scale(AHM) * treatment + pre_above_total, data = C), type = 'predictor') # nothing > 2.

### 3.2.2 candidate models -----------------------------------------------------

m.Gam <- glmmTMB(above_total ~ scale(AHM) * treatment * meas_seq + scale(pre_above_total) + (1|location/rep),
                 family = Gamma(link="log"),
                 dispformula = ~ treatment,
                 data = C,
                 REML = FALSE)

# Log normal (gaussian w log-link)
C$above_total_shift <- C$above_total + 0.001

m.logN <- glmmTMB(above_total ~ scale(AHM) * treatment * meas_seq + scale(pre_above_total) + (1|location/rep),
                  family = gaussian(link="log"),
                  data = C,
                  REML = FALSE)

# Tweedie
m.twee <- glmmTMB(above_total ~ scale(AHM) * treatment * meas_seq + scale(pre_above_total) + (1 | location/rep),
                  family = tweedie(link="log"),
                  dispformula = ~ treatment,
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

plot(sim.Gam) # tweedie is best of the three

testCategorical(sim.twee, catPred = m.twee$frame$treatment) #logN fails
testDispersion(sim.Gam) # logN best, ziG worst
testOutliers(sim.twee)

### 3.2.4 model reduction ----

attr(terms(m.Gam), "term.labels")

View(
  candidate_models_table(m.Gam,
                         "scale(AHM):treatment", "scale(pre_above_total)", "meas_seq")
) #full and drop.meas are indistinguishable.

above.total <- glmmTMB(above_total ~ scale(AHM) * treatment + scale(pre_above_total) 
                       #+ meas_seq 
                       + (1 | location/rep),
                       family = Gamma(link="log"),
                       dispformula = ~ treatment,
                       data = C)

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


