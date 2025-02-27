library(tidyverse)
library(ggfortify)

# CLIMATE PCA----
climate.pca <- 
  prcomp(climateNFI %>%
           select(c("MAP", "MAT", "SHM", "NFFD", "FFP", "MST")), 
         center = TRUE, 
         scale. = TRUE)
autoplot(climate.pca, 
         data = climateNFI,
         colour = 'lat',
         loadings = TRUE, #loadings.colour = 'blue',
         loadings.label = TRUE, loadings.label.size = 3,
         frame = TRUE, 
         frame.type = 'norm') +
  theme_bw()
  
rm(climate.pca)

# CLIMATE FIGURES----
## rainfall and temp 1----
ggplot(climateNFI) +
  geom_col(aes(x = AHM,
               y = MAP/400),
           fill = "#8dcfec",
           alpha = 0.1,
           position = "jitter")+
  geom_point(aes(x = AHM,
                 y = MAT,
                 colour = LOCATION,
                 fill = LOCATION,
                 size = `Mean warmest month temp` - `Mean coldest month temp`),
             alpha = 0.1)+
  scale_size(range = c(3, 25)) +
  geom_point(aes(x = AHM,
                 y = MAT,
                 colour = LOCATION),
             size = 2) +
  scale_y_continuous(sec.axis = sec_axis(~ . * (max(climateNFI$MAP)/max(climateNFI$MAT)), 
                                         name = "Rainfall(mm)"))+
  guides(size = "none") +
  labs(fill = "Site",
       colour = "Site",
       linetype = NULL,
       x = "Aridity (AHM)",
       y = "Temperature (ºC)") +
  theme_bw()+
  # Remove gridlines
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
