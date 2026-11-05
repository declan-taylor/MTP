# Vegan CCA

# Big question: is this the best way, with the recovery (delta) between years? What about just individual points?

library(vegan)

cca <- CCorA(C_rec, veg_rec, stand.Y = TRUE, stand.X = TRUE)


biplot(cca, "ov")

# candisc CCA

veg_rec <- veg_recovery %>%
  select(-c(location, treatment, AHM)) %>%
  column_to_rownames("NFI_id")

str(veg_rec)


C_rec <- carbon_recovery %>%
  rowwise() %>%  mutate(below_total = sum_or_na(roots, soil_min, ff)) %>% ungroup() %>%
  select(NFI_id, below_total, ff) %>%
  column_to_rownames("NFI_id")

str(C_rec)


veg.stand <- scale(veg_rec)
C.stand <- scale(C_rec)

m1.cancor <- candisc::cancor(C.stand, veg.stand, set.names = c("carbon, vegetation"))

m1.cancor















# VEGAN EXAMPLE
data(mite)

mite

# Two mite species associations (Legendre 2005, Fig. 4)
group.1 <- c(1,2,4:8,10:15,17,19:22,24,26:30)
group.2 <- c(3,9,16,18,23,25,31:35)
# Separate Hellinger transformations of the two groups of species 
mite.hel.1 <- decostand(mite[,group.1], "hel")
mite.hel.2 <- decostand(mite[,group.2], "hel")
rownames(mite.hel.1) = paste("S",1:nrow(mite),sep="")
rownames(mite.hel.2) = paste("S",1:nrow(mite),sep="")
out <- CCorA(mite.hel.1, mite.hel.2)
out
biplot(out, "ob")                 # Two plots of objects
biplot(out, "v", cex=c(0.7,0.6))  # Two plots of variables
biplot(out, "ov", cex=c(0.7,0.6)) # Four plots (2 for objects, 2 for variables)
biplot(out, "b", cex=c(0.7,0.6))  # Two biplots
biplot(out, xlabs = NA, plot.axes = c(3,5))    # Plot axes 3, 5. No object names
biplot(out, plot.type="biplots", xlabs = NULL) # Replace object names by numbers

# Example using random numbers. No significant relationship is expected
mat1 <- matrix(rnorm(60),20,3)
mat2 <- matrix(rnorm(100),20,5)
out2 = CCorA(mat1, mat2, permutations=99)
out2
biplot(out2, "b")
