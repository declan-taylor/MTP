library(ggplot2)
library(sjPlot)
library(patchwork)
library(emmeans)

shannonModels <- list(total.shannon, vegGroup.shannon, tree.shannon.skNrm, shrub.shannon.twee, herb.shannon.skNrm, bryoid.shannon.skNrm)

# Model output figures ----
## Shannon ----
### total ----
#### std estimates----
plot_model(total.shannon,
           type = "std",
           sort.est = TRUE,
           show.values = TRUE, value.offset = .3) +
  labs(title = "All-species Shannon (H) Index",
       y = "Standard Estimate")

#### non-std estimates----
plot_model(total.shannon,
           show.values = TRUE, value.offset = .3) +
  labs(title = "All-species Shannon (H) Index",
       y = "Estimate")

#### emmmeans ----
plot(shannon.tot.emm,
     comparison = TRUE)

pwpp(shannon.tot.emm)



#### prediction ----
plot_model(total.shannon, type = "pred", terms = c("preTOTAL", "treatment"))



### shannon by treatment / vegGroup ----
ggplot(data = veg_long,
       aes(treatment, shannon)) +
  geom_boxplot(aes(fill = vegGroup, # demonstrate with violin too.
                  colour = vegGroup),
              draw_quantiles = TRUE,
              width = 0.5, size = 0.1, alpha = 0.4) +
  stat_summary(fun=mean, geom="smooth", aes(group=vegGroup,
                                          colour = vegGroup),
               position = position_dodge(width = 0.5))  + 
  stat_summary(fun=mean, geom="point", aes(group=vegGroup,
                                           colour = vegGroup),
               position = position_dodge(width = 0.5)) # Take away: use tree as baseline!


### veg group ----
#### non-std estimates ----
plot_model(vegGroup.shannon,
           show.values = TRUE, value.offset = .3) +
  labs(title = "Shannon (H) index across vegetation groups",
       y = "Estimate")
# much more significant comparing against a clearcut than using control as reference.



### tree ----
#### non-std estimates ----
# log link here
plot_model(tree.shannon.skNrm,
           show.values = TRUE, value.offset = .3
           #, transform = "plogis"
           ) + # normally auto takes log odds ratio, we've removed this
    labs(title = "TREE Shannon (H) Index",
       y = "Estimate")

# Infinite estimates for the zero inflated portion. Confusion!!
hist(shannon$TREE[shannon$treatment == "30% retention"])

#### emmeans----
plot(shannon.tree.emm,
     comparison = TRUE)

pwpp(shannon.tree.emm)


### shrub ----
plot_model(shrub.shannon.twee,
           show.values = TRUE, value.offset = .3) + # normally auto takes log odds ratio, we've removed this
  labs(title = "SHRUB Shannon (H) Index",
       y = "Estimate")

#### emmeans----
plot(shannon.shrub.emm,
     comparison = TRUE)

pwpp(shannon.shrub.emm)




### herb ----
plot_model(herb.shannon.skNrm,
           show.values = TRUE, value.offset = .3) + # normally auto takes log odds ratio, we've removed this
  labs(title = "HERB Shannon (H) Index",
       y = "Estimate")

#### emmeans----
plot(shannon.herb.emm,
     comparison = TRUE)

pwpp(shannon.herb.emm)

### bryoid ---
plot_model(bryoid.shannon.skNrm,
           show.values = TRUE, value.offset = .3) +
  labs(title = "BRYOID Shannon (H) Index",
       y = "Estimate")

ggplot(data = shannon, aes(BRYOID, treatment)) +
  geom_boxplot()

plot(shannon.bryoid.emm,
     comparison = TRUE)

pwpp(shannon.bryoid.emm)



## Pairwise p-value plot for all veg models -----
#total.shannon, vegGroup.shannon, tree.shannon.skNrm, shrub.shannon.twee, herb.shannon.skNrm, bryoid.shannon.skNrm
pwpp(shannon.tot.emm, xlab = "Tukey adjusted P-value (Δ shannon, whole community)", plim = c(0.001, 1))  + geom_vline (aes(xintercept = 0.05)) + theme_bw()+ 
  pwpp(shannon.tree.emm, xlab = "tree", plim = c(0.001, 1))  + geom_vline (aes(xintercept = 0.05))+ theme_bw()+ 
  pwpp(shannon.shrub.emm, xlab = "shrub", plim = c(0.001, 1))  + geom_vline (aes(xintercept = 0.05))+ theme_bw()+ 
  pwpp(shannon.herb.emm, xlab = "herb", plim = c(0.001, 1))  + geom_vline (aes(xintercept = 0.05))+ theme_bw()+ 
  pwpp(shannon.bryoid.emm, xlab = "bryoid", plim = c(0.001, 1)) + geom_vline (aes(xintercept = 0.05)) + plot_layout(ncol = 1) + theme_bw()
  