mod1b<- glm(Sepal.Length  ~ 1, data = iris)
summary(mod1b) #look at the null and residual deviance. output. 


ggplot(iris, aes(x = Species, y = Sepal.Length))+
  ggdist::stat_halfeye(point_interval = "mean_qi") +
geom_segment( aes(x= Species, 
                  xend = as.numeric(Species)+1, 
                  y = mean(Sepal.Length), 
                  yend = mean(Sepal.Length), 
                  colour = Species),
              size = 0.6, 
              linetype = "dashed")

# 1. AHM x C by treatment & interaction plots ------------------------------------------------------

#' Showing how the linear predictor of treatment on C_resevoir varies across levels of AHM
#' 

AHM_treatment_figure <- function(model, plot_letter){
  sjPlot::plot_model(model, type = "pred", 
                   terms = c("AHM [all]", "treatment"),
                   legend.title = "",
                   alpha = 0.1) +
  
  scale_colour_manual(values = c("red4", "green4", "yellow2",  "blue2", "black")) +
  scale_fill_manual(values = c("red4", "green4", "yellow2",  "blue2", "black")) +
  #scale_color_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20")) +
  #scale_fill_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20"))+
  
  geom_point(data = C, mapping = aes(x = AHM, y = above_total), 
             inherit.aes = FALSE, size = 0.5) +
  
  labs(x = "Annual Heat Moisture Index", 
       y = bquote("Predicted Above-ground Carbon (Mg ha" ^"-1" * ")"),
       title = NULL,
       tag = plot_letter) +
  theme_MTPemm() +
  theme(legend.position = "top",
                legend.text = element_text(size = 17),
                legend.key = element_rect(fill = NA, color = NA))
}

interaction_slope_figure <- function(model, plot_letter){
  plot(emtrends(model, ~ treatment, var = "AHM", adjust = "bonferroni")) +
  
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "black") +
  
  # Significance labels
  geom_text(aes(label = c("", ".  ", "**", "", "")), hjust = 1.5, 
            vjust = -1,
            size = 5,
            family = "Times") +
  
  # Trend values
  geom_text(aes(label = round(c(0.01655, 0.02351, 0.05844, 0.00695, -0.01354), 3), hjust = -0.3),
            size = 5,
            family = "Times") +
  
  coord_flip()+
  
  labs(x = "AHM - Retention Interaction Slope", 
       y = "",
       title = NULL,
       tag = plot_letter) +
  theme_MTPemm()
}

theme_MTPemm <- function(base_size = 15, base_family = "Times") {
  theme(
    panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.75),
    panel.grid.major = element_line(colour = "gray60", linewidth = 0.05),
    panel.grid.minor = element_blank(),
    axis.text  = element_text(size = base_size, family = base_family),
    axis.title = element_text(size = base_size, family = base_family),
    text       = element_text(family = base_family)
  )
}
  
AHM_treatment_figure()
# Total
AHM_treatment_figure(total, "(a)") + theme(aspect.ratio = 1) + interaction_slope_figure(total, "(d)") + theme(aspect.ratio = 0.3) + patchwork::plot_layout(ncol = 1) # export 1000x1600px

# Aboveground Total C
AHM_treatment_figure(above.total, "(a)") + theme(aspect.ratio = 1) + interaction_slope_figure(above.total, "(d)") + theme(aspect.ratio = 0.3) + patchwork::plot_layout(ncol = 1) # export 1000x1600px

# Veg style plot
above.total.margMeans + above.total.dw

ggsave("above_total_IRR_2.jpeg", scale = 1.5,
       path = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/carbon_prelim_figs")
 
ggsave("above_total_withoutOutlier.jpeg", scale = 2, units = "px",
       path = "/Users/declantaylor/Documents/Work/MotherTree/info_for_boss/carbon_prelim_figs")

 # 3. Veg style plot ------------------------------------------------------------------

## 2.1 model means plot  ----------

#plot_modMeans <- function(model, fig_letter = NULL){
  
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }

  responseVar <- sub("(\\.)", "_", deparse(substitute(model)))
  
  emm <- emmeans(above.total, ~ treatment,
                 type = "response",
                 mode = "latent")
  
  emm_df <- as.data.frame(emm) %>% # Convert emmeans to a data frame for plotting
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
    rename_with(~ "emmean", .cols = dplyr::any_of(c("emmean", "response")))
  
  emm_pairs <- pairs(emm) %>% 
    as.data.frame() %>%
    separate(contrast, into = c("group1", "group2"), sep = c(" - | \\/ ")) |>
    mutate(y.position = seq(max(as.numeric(factor(emm_df$treatment))) + 0.5, 
                            length.out = n(), 
                            by = 0.3),
           p.value = round(p.value, 3)) # adjust spacing as needed
  
above.total.margMeans <-   
  ggplot() +
    # Plot modelled means with CIs
    geom_pointrange(data = emm_df,
                    aes(x = emmean, 
                        y = treatment, 
                        xmin = lower, 
                        xmax = upper,
                        colour = treatment),
                    position = position_dodge(width = 0.5),
                    size = 1.2) +
    
    # Add raw data points
    geom_jitter(data = C, 
                aes(x = above_total, 
                    y = treatment,
                    colour = treatment),
                width = 0,
                height = 0.1,
                alpha = 0.5) +
    
    # Annotate p-values
    #stat_pvalue_manual(emm_pairs,
    #                  label = "p.value",
    #                   xmin = "group1",
    #                   xmax = "group2",
    #                   y.position = "y.position",
    #                   tip.length = 0.01) +
    
    scale_color_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20")) +
    
    # Flip coordinates for vertical layout
    coord_flip() +
    
    # Labels
    labs(x = #paste(tools::toTitleCase(
           expression("Aboveground C (marginal mean; Mg ha"^-1*")")#))
      , y = "Treatment") +
    scale_y_discrete(guide = guide_axis(angle = 30)) +
    #ggtitle(paste0(fig_letter, vegGroup, " ", toupper(responseVar))) +
    
    theme_minimal() +
    theme(
      panel.grid = element_blank(), # Remove grid lines
      axis.line = element_blank(),  # Lines on bottom and left
      axis.line.x.bottom = element_line(colour = "black"),
      axis.line.y.left = element_line(colour = "black"),
      #axis.title.x = element_text(margin = margin(t = 20)),
      
      plot.title = element_text(face = "bold"),
      legend.position = "none"
    )
#}

## 2.2 model estimates plot  ----------

#plot_estimates <- function(model){
  
  expon <- family(above.total)$link != "identity"
  
  xint <- if (expon) 1 else 0
  
  #responseVar <- sub("(.*\\.)", "", deparse(substitute(model)))
  
  tidy_mod <- broom.mixed::tidy(above.total, effects = "fixed",
                   conf.int = TRUE, 
                   exponentiate = expon) |>
    filter(term != "(Intercept)") |>
    mutate(model = paste("above.total"),
           sig = case_when(
             p.value < 0.001 ~ "***",
             p.value < 0.01  ~ "**",
             p.value < 0.05  ~ "*",
             TRUE            ~ ""
           ),
           estimate_label = paste(round(estimate, 2), sig))
  
  if ("component" %in% colnames(tidy_mod)) {
    tidy_mod <- tidy_mod %>% filter(component == "cond")
  }
above.total.dw <-   
  dotwhisker::dwplot(tidy_mod,
         dot_args = list(size = 3)) +  # makes the CI lines thicker 
    # Add estimate labels beside the dots
    geom_text(data = tidy_mod,
              aes(x = estimate, y = term, label = estimate_label),
              vjust = ifelse(tidy_mod$estimate > 0, 
                             -1.3, 1.3),  # adjust based on sign
              size = 3.5) +
    geom_vline(aes(xintercept = xint),
               linetype = 3, width = 0.8) +
    scale_y_discrete(position = "right") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.line = element_blank(),
      axis.line.x.bottom = element_line(colour = "black"),
      axis.line.y.right = element_line(colour = "black"),
      axis.title.y = element_text(margin = margin(l = 10)),
      
      panel.border = element_blank(),
      legend.position = "none"
    ) +
    labs(y = "Model Term") +
    (if (expon) labs(x = "Incident Response Ratio") else labs(x = "β coefficient"))
#}
