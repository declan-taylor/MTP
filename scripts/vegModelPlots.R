# VEGETATION MODEL PLOTS -----------------------------------------------------------
#' @Description: Functions to plot the model outputs from vegetation GLMMs.

#' @Author Declan Taylor
#' @Date 08 April 2024



# 1. Load packages -------------------------------------------------------------
library(tidyverse)
library(ggplot2)
library(broom.mixed)
library(patchwork)
library(emmeans)
library(dotwhisker)
library(viridis)

## 1.1 Load data ----

# rm(list = ls()) # optionallly, clear global environment.
# source("./scripts/vegModels.R")

shannonModels <- mget(modelList)


# 2. Model plot functions ------------------------------------------------------
#'  Something along the lines of: 
#'  
#'  `plot_means_bars(tree.richness) + 
#'  plot_estimates(tree.richness, TRUE) + 
#'  plot_layout(widths = c(1, 1.2))`
#'  
#'  will work well for laying out this plot as it is intended.

## 2.1 model means plot  ----------

plot_means <- function(model, fig_letter = NULL){
  
  if (!is.null(fig_letter)) {
    fig_letter <- paste0(fig_letter, ". ")
  }
  
  vegGroup <- toupper(sub("^([a-zA-Z]+)\\..*", "\\1", 
                          deparse(substitute(model))
  ))
  
  responseVar <- sub("(.*\\.)", "", deparse(substitute(model)))
  
  emm <- emmeans(model, ~ treatment,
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
    geom_jitter(data = get(responseVar), 
                aes(x = get(vegGroup), 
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
    labs(x = paste(tools::toTitleCase(responseVar)), y = "Treatment") +
    scale_y_discrete(guide = guide_axis(angle = 30)) +
    ggtitle(paste0(fig_letter, vegGroup, " ", toupper(responseVar))) +
    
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
}

## 2.2 model estimates plot  ----------

plot_estimates <- function(model){
  
  expon <- family(model)$link != "identity"
  
  xint <- if (expon) 1 else 0
  
  vegGroup <- toupper(sub("^([a-zA-Z]+)\\..*", "\\1", 
                          deparse(substitute(model))
  ))
  
  responseVar <- sub("(.*\\.)", "", deparse(substitute(model)))
  
  tidy_mod <- tidy(model, effects = "fixed",
                   conf.int = TRUE, 
                   exponentiate = expon) |>
    filter(term != "(Intercept)") |>
    mutate(model = paste(vegGroup),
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
  
  dwplot(tidy_mod,
         dot_args = list(size = 3)) +  # makes the CI lines thicker 
    # Add estimate labels beside the dots
    geom_text(data = tidy_mod,
              aes(x = estimate, y = term, label = estimate_label),
              vjust = ifelse(tidy_mod$estimate > 0, 
                             -1.3, 1.3),  # adjust based on sign
              size = 3.5) +
    geom_vline(aes(xintercept = xint),
               linetype = 3,
               width = 0.8) +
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
}

## 2.3 vegGroup model plot  ------------


plot_vegGroupMod <- function(model){ # All expect zero inflation log-scale models.
  
  # 2.3.1: Input data ---------------------------------------------------------
  

  responseVar <- sub("(.*\\.)", "", deparse(substitute(model))) # extract response variable
  
  # Prepare tidy coefficients.
  tidy_mod <- tidy(model, effects = "fixed",
                   conf.int = TRUE, 
                   component = "cond",
                   exponentiate = TRUE) |>
    filter(term != "(Intercept)") |>
    mutate(model = paste(responseVar),
           sig = case_when(
             p.value < 0.001 ~ "***",
             p.value < 0.01  ~ "**",
             p.value < 0.05  ~ "*",
             TRUE            ~ ""
           ),
           estimate_label = paste(round(estimate, 2), sig))
  
  # Prepare emmeans model means.
  emm_treatment <- emmeans(model, ~ treatment,
                           type = "response",
                           mode = "latent")
  emm_treatment_df <- as.data.frame(emm) %>% # Convert emmeans to a data frame for plotting
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
    rename_with(~ "emmean", .cols = dplyr::any_of(c("emmean", "response")))
  
  emm_treatment_vegGroup <- emmeans(vegGroup.richness, ~ relevel(vegGroup, ref = "TREE"), data = veg_long)
  
  pairs(emm0, by = "vegGroup", type = "response")
  # 2.3.2: Model means ---------------------------------------------------------
  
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
    geom_jitter(data = get(responseVar), 
                aes(x = get(vegGroup), 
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
    labs(x = paste(tools::toTitleCase(responseVar)), y = "Treatment") +
    ggtitle(paste(vegGroup, toupper(responseVar))) +
    
    theme_minimal() +
    theme(
      panel.grid = element_blank(), # Remove grid lines
      axis.line = element_blank(),  # Lines on bottom and left
      axis.line.x.bottom = element_line(colour = "black"),
      axis.line.y.left = element_line(colour = "black"),
      
      plot.title = element_text(face = "bold"),
      legend.position = "none"
    )
  
  # 2.3.3 dotwhisker estimates  ------------------------------------------------
  
  dwplot(tidy_mod,
         dot_args = list(size = 3)) +  # makes the CI lines thicker 
    # Add estimate labels beside the dots
    geom_text(data = tidy_mod,
              aes(x = estimate, y = term, label = estimate_label),
              vjust = ifelse(tidy_mod$estimate > 0, 
                             -1.3, 1.3),  # adjust based on sign
              size = 3.5) +
    geom_vline(aes(xintercept = 1),
               linetype = 3,
               width = 0.8) +
    scale_y_discrete(position = "right") +
    theme_minimal() +
    theme(
      panel.grid = element_blank(),
      axis.line = element_blank(),
      axis.line.x.bottom = element_line(colour = "black"),
      axis.line.y.right = element_line(colour = "black"),
      panel.border = element_blank(),
      legend.position = "none"
    ) +
    labs(x = "β coefficient", y = "Model Term")

}


## 2.4 Pairwise p-value plot -----
#' Currently designed for all veg models, with shannon on the left and richness
#' on the right. WIll requrie substantive change to do other ways.
#' 
#' In the future I would love to add little box plots at the end of each graph 
#' with the model means and confidence intervals. It would be hard, not quite 
#' what ggMarginal is designed for.

plot_pwpp <- function(model, x_lab = NULL){
  
  if (!is.null(x_lab)) {x_lab <- "Pairwise Tukey adjusted P-value"}
  
  vegGroup <- sub("^([a-zA-Z]+)\\..*", "\\1", deparse(substitute(model)))
  responseVar <- sub("(.*\\.)", "", deparse(substitute(model)))
  
  emm <- emmeans(model, ~ treatment,
                 type = "response",
                 mode = "latent")
  
  emm_df <- as.data.frame(emm) %>% # Convert emmeans to a data frame for plotting
    rename_with(~ "lower", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
    rename_with(~ "emmean", .cols = dplyr::any_of(c("emmean", "response")))
  
  pwpp(emm,
       sort = FALSE,
       plim = c(0.001, 1),
       xlab = x_lab,
       ylab = NULL) +
    
    geom_vline (aes(xintercept = 0.05)) + 
    
    scale_color_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20")) +
    theme_bw() + 
    
    # The following only if shannon and richness together:
    
    (if (responseVar == "shannon") ggtitle(vegGroup, responseVar) else ggtitle("", responseVar)) + # richness doesn't also need vegGroup
    
    if (responseVar == "richness") theme(axis.text.y = element_blank()) else theme()
}



# 3. Interaction plots ---------------------------------------------------------

# 3.1 --------

plot_interaction <- function(model, meas_seq = FALSE){
  
  if (meas_seq) {
    emmip_formula <- as.formula("treatment ~ AHM | meas_seq")
  } else {
    emmip_formula <- as.formula("treatment ~ AHM")
  }
  
  emmip(model, emmip_formula, 
        cov.reduce = range, 
        ggplot = TRUE) +
    
    geom_line(aes(linetype = treatment), linewidth = 1.2) +    
    
    scale_color_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20")) +
    
    ggtitle(paste(toupper(sub("^([a-zA-Z]+)\\..*", "\\1", # pull the title from the model name.
                              deparse(substitute(model)))), 
                  toupper(sub("(.*\\.)", "", deparse(substitute(model))))
    )) +
    
    
    labs(
      color = "Treatment",
      fill = "Treatment",
      linetype = "Treatment"
    ) +
    
    theme_bw() +                        
    theme(strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"),
          panel.grid = element_blank())  # bold facet labels
}

  