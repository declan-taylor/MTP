library(tidyverse)
library(patchwork)
library(devtools)
library(lme4) # This package masks expand, pack, unpack from tidyverse.
library(lmerTest) # Providing p-values on top of lme4.

# SHANNON----
## Homoscedasticity
bartlett.test(shannon ~ vegGroup, data = groupShannon) # df = 4, p-value < 2.2e-16
## Check data distributions----
# total: no transformation
hist(shannon$TOTAL, breaks=20)
ggplot(shannon, aes(x = TOTAL)) + 
  geom_density() + 
  theme_classic() # slightly left skewed & bimodal
shapiro.test(shannon$TOTAL) # p = 0.033
summary(shannon$TOTAL)
qqnorm(shannon$TOTAL) 
qqline(shannon$TOTAL) # looks pretty good along Q-Q plot.

# distribution and data transfo
#trees 
hist(shannon$TREE, breaks=20)
# Examine without the zeros.
hist((filter(shannon, TREE > 0))$TREE, breaks=40)
hist(sqrt(shannon$TREE), breaks=20)
hist(log(shannon$TREE), breaks=20) # could we log it and then give it to a model like that?
shapiro.test(shannon$TREE) # p-value = 7.183e-12
qqnorm(shannon$TREE)

#bryoids  none
hist(shannon$BRYOID, breaks=20) # a ton of zeros
hist(log(shannon$BRYOID), breaks=20)
shapiro.test((shannon$BRYOID)) # p = 8.399e-05
qqnorm((shannon$BRYOID))

#herbs none
hist(shannon$HERB, breaks=15)
hist(log10(shannon$HERB), breaks=10)
shapiro.test((shannon$HERB)) # p-value = 4.945e-05
qqnorm((shannon$HERB))

#shrubs none
hist(shannon$SHRUB, breaks=10)
hist(sqrt(shannon$SHRUB), breaks=10)
shapiro.test((shannon$SHRUB)) # p-value = 2.137e-05
qqnorm((shannon$SHRUB))

## Shannon Models ----
# @THOMPSON DID YOU SCALE YOUR AHM?

# glmer
tree_model_1 <- glmer(shannon$TREE ~ AHM +
                                (1|location/replication/plot),
                              data = shannon,
                      family=poisson)
#lmer
tree_model_1a <- lmer(sqrt(shannon$TREE) ~ AHM +
                                (1|location/replication),
                              data = shannon)
summary(tree_model_1a)

#test against the null model 

#glmer
tree_model_null <- glmer(shannon$TREE ~ 1 +
                                   (1|location/replication/plot),
                                 data = shannon,family=poisson)

anova(tree_model_1,tree_model_null)

#lmer
tree_model_nulla <- lmer(sqrt(shannon$TREE) ~ 1 +
                                   (1|location/replication),
                                 data = shannon)

anova(tree_model_1a,tree_model_nulla)


#Wald test on fixed effects
#lmer
Anova(tree_model_1a)


#model adequacy: check model assumptions 
hist(residuals(tree_model_1a), col="darkgray")
plot(fitted(tree_model_1a),residuals(tree_model_1a)) 

p0<-plot_model(tree_model_1a, type = "diag", 
               show.intercept=T, show.p=T, show.data=T, 
               axis.title="Standardized beta coefficients", color="gs",
               title="", dot.size=5,p.style = "asterisk",show.legend = TRUE,
               p.threshold = c(0.05, 0.01, 0.001))
p0



#model fit: coefficient of determination of the model
r.squaredGLMM(tree_model_1a) #the fixed effects (AHM and MAT) explain 48% of the data variance

#results visualisation
#slopes

p1<-plot_model(tree_model_1a, type = "slope", show.loess=FALSE,
               show.p=T,
               show.intercept=T,show.data=T, auto.label = TRUE,
               legend=T,show.legend = TRUE)+
  labs(y= "Shannon diversity index
       (trees, square root)",
       x="Model predictor")+ 
  theme(axis.title.x = element_text(size = 15, face = "bold"),
        axis.title.y = element_text(size=15, face ="bold"),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15, face = "bold"))+
  geom_point(size=2,alpha = 1/5)
p1


jpeg("tree_AHM.jpeg", width = 5, height = 4, units = 'in', res = 300)
p1
dev.off()  


#standardized beta coeff
p2<-plot_model(tree_model_1a, type = "std2", 
               show.intercept=T, show.p=T, show.data=T, 
               axis.title="Standardized beta coefficients", color="bw",
               title="", dot.size=4,p.style = "asterisk",show.legend = TRUE,
               p.threshold = c(0.05, 0.01, 0.001))+
  theme(axis.title.x = element_text(size = 15, face = "bold"),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_text(size = 15, face = "bold"))+
  geom_hline(yintercept = 0, linetype="dashed")

p2


jpeg("beta_coeff_tree.jpeg", width = 5, height = 4, units = 'in', res = 300)
p2
dev.off() 

std_beta(tree_model_1a, type = "std2",ci.lvl = 0.95)

