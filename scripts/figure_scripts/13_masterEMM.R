# The master figure-building script for marginal between-year treatment means, 
# model coefficients, and means-over-AHM.

library(tidyverse)
library(patchwork)
library(emmeans)

# also required: package:ggpubr

# Load models if you haven't already (this will load all the required data too).
source("./scripts/analysis/04_models.R")

# Load the ggplot helper functions if you haven't already.
source("./scripts/analysis/00_helper_functions.R")

# Panel A: marginal mean dot-whisker---------------------------------------------

plot_trt_emmeans <- function(model, resevoir, y_axis_text = c("carbon", "shannon", "richness", "abundance"),
                               y_cap = NULL){
  
  emm <- emmeans(model, ~ year | treatment, #order shouldn't matter for 
                 type = "response",
                 adjust = "bonferroni")
  
  raw_data <- model$frame %>%
    mutate(treatment_jit = as.numeric(treatment) + ifelse(year == "1yr post", -0.15, +0.15)) %>%
    filter(NFI_id != 2504001) %>% # Optional for the BIG TREE at malcolm knapp that ruins all the plots
    select(all_of({{resevoir}}), year, treatment, treatment_jit)
  
  emm_df <- as.data.frame(emm) %>%
    rename_with(~ "lower.CL", .cols = dplyr::any_of(c("asymp.LCL", "lower.CL"))) %>%
    rename_with(~ "upper.CL", .cols = dplyr::any_of(c("asymp.UCL", "upper.CL"))) %>%
    mutate(treatment_jit = as.numeric(treatment) + ifelse(year == "1yr post", -0.15, +0.15))
  #rename_with(~ "emmean",   .cols = dplyr::any_of(c("emmean", "response"))) # we want an error thrown if it isn't on the response.
  
  contrasts <- pairs(emm) %>%
    as.data.frame() %>%
    select(treatment, p.value) %>%
    left_join(summarise(raw_data, y.position = max(get(resevoir)), 
                        .by = treatment),
              by = "treatment") %>%
    mutate(group1 = (filter(emm_df, year == "1yr post"))$treatment_jit,
           group2 = (filter(emm_df, year == "3yr post"))$treatment_jit,
           p = ifelse(p.value < 0.001, "< 0.001", paste(signif(p.value, 2))))
  
  p <- {
    ggplot(emm_df, aes(x = treatment_jit, y = response,
                       group = year,
                       colour = treatment)) +
      
      # Linerange for errorbars
      geom_linerange(
        aes(ymin = lower.CL, ymax = upper.CL),
        linewidth = 3.7,
        #colour = "#9EC5FF",
        alpha = 0.4
      ) +
      geom_jitter(data = raw_data,
                  aes(y = get(resevoir),
                      shape = year),
                  alpha = 0.8,
                  width = 0.07) +
      ggpubr::stat_pvalue_manual(data = contrasts,
                                 inherit.aes = FALSE,
                                 label = "p = {p}", hide.ns = TRUE,
                                 family = "Times", size = 3,
                                 tip.length = 0.015, bracket.shorten = 0.6, bracket.nudge.y = 10
      ) +
      # AHM trend values
      geom_point(aes(shape = factor(year)),
                 colour = "black",
                 size = 2.5) +
      # value labels
      # Model mean labels: 1-year left, 3-year right
      geom_text(aes(
          label = round(response, 2),
          hjust = if_else(year == "1yr post", 1.35, -0.35)),
        size = 2.9,
        fontface = "bold",
        colour = "grey15"
      ) +
      
      scale_x_continuous(
        breaks = seq_along(unique(emm_df$treatment)),
        # breaks = 1:length(unique(emm_df$treatment)),
        labels = unique(emm_df$treatment),
        expand = expansion(mult = c(0.1, 0.1))
      ) +
      scale_trt("colour") +
      
      labs(x = "Retention treatment",
           # tag = plot_letter,
           shape = ""
      ) +
      guides(fill = "none",
             colour = "none") +
      theme_MTPemm() +
      theme(axis.title.y = ggtext::element_markdown(),
            legend.position = "top",
            legend.box.background = element_rect())
    
  }
  if (grepl("carbon", y_axis_text, ignore.case = TRUE)) {
    p <- p + ylab(paste(str_to_sentence(y_axis_text), "(Mg ha<sup>-1</sup>)"))
  } else {
    p <- p + ylab(paste(str_to_sentence(y_axis_text)))
  }
  
  if (!is.null(y_cap)) {
    p <- p + ylim(NA, y_cap)
  } else {
    p
  }
  
  p
}


## Panel B: emmeans over AHM --------------------------

plot_ahm_emmeans <- function(model, data, y_axis_text){
  
  emm <- emmeans(model, ~ year | treatment * AHM,
                 at   = list(AHM = sort(unique(data$AHM))),
                 type = "response") |>
    as.data.frame() |>
    rename(
      lower.CL = any_of(c("asymp.LCL", "lower.CL")),
      upper.CL = any_of(c("asymp.UCL", "upper.CL")))
  
  
  p <- ggplot(emm, aes(AHM, response)) +
    geom_ribbon(
      aes(ymin = lower.CL, ymax = upper.CL, 
          fill = year), 
      alpha  = 0.15, colour = NA) +
    geom_line(aes(linetype = year, colour = year), 
              linewidth = 0.5) +
    geom_point(aes(colour = year, shape = year), 
               size = 2) +
    facet_wrap(~ treatment, nrow = 1) +
    
    scale_linetype_manual(values = c("dotdash", "solid")) +
    scale_colour_manual(values = c("3yr post" = "#152238", "1yr post" = "#550816")) +
    labs(x = "Site aridity (increasing annual heat moisture index)",
         fill = "Year", linetype = "Year", shape = "Year", colour = "Year") +
    
    theme_MTPemm() + 
    theme(axis.title.y = ggtext::element_markdown(),
          legend.position = "bottom",
          legend.box.background = element_rect())
  
  if (grepl("carbon", y_axis_text, ignore.case = TRUE)) {
    p <- p + ylab(paste(str_to_sentence(y_axis_text), "(Mg ha<sup>-1</sup>)"))
  } else {
    p <- p + ylab(paste(str_to_sentence(y_axis_text)))
  }
  
  #if (strip_legend) p <- p + theme(legend.position = "none")
  
  p
  
}

## Panel C: model coefficients --------------------------------------------------------------

model_coeffs <- function(model){
  
  expon <- family(model)$link != "identity"
  
  xint <- if (expon) 1 else 0
  
  #responseVar <- sub("(.*\\.)", "", deparse(substitute(model)))
  
  tidy_mod <- broom.mixed::tidy(model, effects = "fixed",
                                conf.int = TRUE, 
                                exponentiate = expon) |>
    filter(term != "(Intercept)") |>
    mutate(model = paste(deparse(substitute(model))),
           sig = case_when(
             p.value < 0.001 ~ "***",
             p.value < 0.01  ~ "**",
             p.value < 0.05  ~ "*",
             TRUE            ~ ""
           ),
           estimate_label = paste(round(estimate, 2), sig),
           fontface = if_else(p.value < 0.05, "bold", "plain"))
  
  if ("component" %in% colnames(tidy_mod)) {
    tidy_mod <- tidy_mod %>% filter(component == "cond")
  }
  
  dotwhisker::dwplot(tidy_mod,
                     dot_args = list(size = 3)) +  # makes the CI lines thicker 
    # Add estimate labels beside the dots
    geom_text(data = tidy_mod,
              aes(x = estimate, y = term, label = estimate_label,
                  fontface = fontface),
              vjust = ifelse(tidy_mod$estimate > 0, 
                             -1.3, 1.3),  # adjust based on sign
              hjust = -0.1,          # left-align the label just past the CI
              family = "Times", size = 3.5) +
    geom_vline(aes(xintercept = xint),
               linetype = 3) +
    scale_y_discrete(position = "right",
                     expand = expansion(mult = c(0.01, 0.08))) +
    scale_x_continuous(expand = expansion(mult = c(0.1, 0.1))) +
    theme_MTPemm(base_size = 10) +
    theme(legend.position = "none") +
    labs(y = "Model Term") +
    (if (expon) labs(x = "Incident Response Ratio") else labs(x = "β coefficient"))
}


## Multi-panel assembly --------------------------------------------------------------


AB_multipanel <- function(model, data = c(C, shannon, richness, pctCov),
                                var, y_label){
  
  plot_trt_emmeans(model, var, y_label) + 
    theme(legend.position = "none",
          axis.title.x = element_blank(),
          axis.text = element_blank(),
          #plot.margin = margin(5, 5, 0, 5, "pt")
    ) +
    
    plot_ahm_emmeans(model, data, y_label) + 
    # theme(strip.text = element_text(size = 9)) +
    
    plot_layout(ncol = 1, heights = c(3, 1))
}


ABC_multipanel <- function(model, data = c(C, shannon, richness, pctCov),
                            var, y_label){
  
  (
  (plot_trt_emmeans(model, var, y_label) + 
    theme(legend.position = "none",
          axis.title.x = element_blank(),
          axis.text = element_blank(),
          #plot.margin = margin(5, 5, 0, 5, "pt")
    )) /
    
    plot_ahm_emmeans(model, data, y_label)
    # theme(strip.text = element_text(size = 9)) +
  ) |
    
    model_coeffs(model) +
    
    plot_layout(ncol = 2)

}

AB_multipanel(totalC, C, "total", "Total carbon")
ABC_multipanel(totalC, C, "total", "Total carbon")

AB_multipanel(above.total, C, "above_total", "Total aboveground carbon")

custom_ggsave("ABC/emm_AHM_treeAbundance", scale = 1.1, aspect_ratio = 1.5/1)



ABC_multipanel(totalC, C, "total", "Total ecosystem carbon")
ABC_multipanel(above.total, C, "above_total", "Total aboveground carbon")
ABC_multipanel(below.total, C, "below_total", "Total belowground carbon")
ABC_multipanel(live.trees, C, "live_trees", "Live tree carbon")
ABC_multipanel(dead.trees, C, "dead_trees", "Dead tree carbon")
ABC_multipanel(understory, C, "understory", "Understory plant carbon")
ABC_multipanel(debris, C, "debris", "Woody debris carbon")
ABC_multipanel(roots, C, "roots", "Root carbon")
ABC_multipanel(ff, C, "ff", "Forest floor carbon")
ABC_multipanel(soil.min, C, "soil_min", "Mineral soil carbon") #!!!!!!!!!

ABC_multipanel(total.shannon, shannon, "TOTAL", "Total Shannon diversity (H)")
ABC_multipanel(tree.shannon, shannon, "TREE", "Shannon diversity (trees; H)")
ABC_multipanel(shrub.shannon, shannon, "SHRUB", "Shannon diversity (shrubs; H)")
ABC_multipanel(herb.shannon, shannon, "BRYOID", "Shannon diversity (bryoids; H)") #!!!!!!!!
ABC_multipanel(understory.shannon, shannon, "UNDER", "Understory shannon diversity (H)")  #!!!!!!!!

ABC_multipanel(total.richness, richness, "TOTAL", "Total species richness")
ABC_multipanel(tree.richness, richness, "TREE", "Tree species richness")
ABC_multipanel(shrub.richness, richness, "SHRUB", "Shrub species richness")
ABC_multipanel(herb.richness, richness, "BRYOID", "Bryoid species richness")
ABC_multipanel(understory.richness, richness, "UNDER", "Understory species richness")

ABC_multipanel(total.pctCov, pctCov, "TOTAL", "Total percent cover")
ABC_multipanel(tree.pctCov, pctCov, "TREE", "Tree percent cover")
ABC_multipanel(shrub.pctCov, pctCov, "SHRUB", "Shrub percent cover")
ABC_multipanel(herb.pctCov, pctCov, "BRYOID", "Bryoid percent cover")
ABC_multipanel(understory.pctCov, pctCov, "UNDER", "Understory percent cover")
























custom_ggsave("AB/emm_AHM_understoryAbundance", scale = 1.1, aspect_ratio = 1.5/1)



AB_multipanel(totalC, C, "total", "Total ecosystem carbon")
AB_multipanel(above.total, C, "above_total", "Total aboveground carbon")
AB_multipanel(below.total, C, "below_total", "Total belowground carbon")
AB_multipanel(live.trees, C, "live_trees", "Live tree carbon")
AB_multipanel(dead.trees, C, "dead_trees", "Dead tree carbon")
AB_multipanel(understory, C, "understory", "Understory plant carbon")
AB_multipanel(debris, C, "debris", "Woody debris carbon")
AB_multipanel(roots, C, "roots", "Root carbon")
AB_multipanel(ff, C, "ff", "Forest floor carbon")
AB_multipanel(soil.min, C, "soil_min", "Mineral soil carbon") #!!!!!!!!!

AB_multipanel(total.shannon, shannon, "TOTAL", "Total Shannon diversity (H)")
AB_multipanel(tree.shannon, shannon, "TREE", "Shannon diversity (trees; H)")
AB_multipanel(shrub.shannon, shannon, "SHRUB", "Shannon diversity (shrubs; H)")
AB_multipanel(herb.shannon, shannon, "BRYOID", "Shannon diversity (bryoids; H)") #!!!!!!!!
AB_multipanel(understory.shannon, shannon, "UNDER", "Understory shannon diversity (H)")  #!!!!!!!!

AB_multipanel(total.richness, richness, "TOTAL", "Total species richness") #!!!!!!!!
AB_multipanel(tree.richness, richness, "TREE", "Tree species richness") #!!!!!!!!
AB_multipanel(shrub.richness, richness, "SHRUB", "Shrub species richness)")
AB_multipanel(herb.richness, richness, "BRYOID", "Bryoid species richness")#!!!!!!!!
AB_multipanel(understory.richness, richness, "UNDER", "Understory species richness")#!!!!!!!!

AB_multipanel(total.pctCov, pctCov, "TOTAL", "Total percent cover")
AB_multipanel(tree.pctCov, pctCov, "TREE", "Tree percent cover")
AB_multipanel(shrub.pctCov, pctCov, "SHRUB", "Shrub percent cover)")#!!!!!!!!
AB_multipanel(herb.pctCov, pctCov, "BRYOID", "Bryoid percent cover")#!!!!!!!!
AB_multipanel(understory.pctCov, pctCov, "UNDER", "Understory percent cover") 

