# VEGETATION FIGURES -----------------------------------------------------------
#' @Description: Code that appears in the knitted `Veg Report.Rmd` but doesn't
#' exist in a dedicated script. This script isn't intended to be run, rather it 
#' is a stable backup of some of the code in the report.

#' @Author Declan Taylor
#' @Date 20 April 2024



# 1. LaTeX model table --------------------------------------------------------
#' Code to take the manually-created excel CSV of models and their car::ANOVA 
#' summaries, and turn them into a paper-ready summary table.
#' 
#' Work still to do (2025.04.20): bold the p-values, and eliminate the lines
#' between precdictors in the same response variable group.

library(knitr)
library(kableExtra)

# Load the Excel sheet
df <- read_csv("./data/modelBuilding.csv")
is_html <- knitr::is_html_output()

# Remove "Notes" column and NA rows for Factor (fixed)
df <- df %>%
  select(-Notes) %>%
  filter(!is.na(`Factor (fixed)`))

# Apply rounding and formatting rules
df <- df %>%
  mutate(
    AICc = round(AICc, 1),
    `Model log likelihood ratio` = round(`Model log likelihood ratio`, 1),
    `df (residuals)` = as.integer(round(`df (residuals)`)),
    `Conditional R^2` = round(`Conditional R^2`, 3),
    `Marginal R^2` = round(`Marginal R^2`, 3),
    `Wald χ^2` = round(`Wald χ^2`, 2),
    `P-value` = case_when(
      is.na(`P-value`) ~ NA_character_,
      `P-value` < 0.001 ~ if_else(is_html, "p&lt;0.001", "$p<0.001$"),
      `P-value` >= 0.001 & `P-value` < 0.2 ~ sprintf("%.3f", `P-value`),
      `P-value` >= 0.2 ~ sprintf("%.2f", `P-value`)
    )
  ) %>%
  rename(`p-value` = `P-value`)

# Convert ALL columns to character and replace NA with blank

df <- df %>%
  mutate(across(everything(), ~ ifelse(is.na(.), "", as.character(.))))

# Create table

df <- df %>%
  select(-c(`Vegetation group`)) %>%
  kbl(booktabs = TRUE, escape = FALSE, caption = "GLMM Model Summary") %>% 
  pack_rows(
    index = c("Whole community" = 9, 
              "Whole community, separated by veg group" = 11, 
              "Trees" = 8,
              "Shrubs" = 10,
              "Herbs" = 9,
              "Bryoids" = 8
    ))

kable(df)

# 2. Model output plots  ------------------------------------------------------------

# TOTAL
plot_means(total.shannon) + plot_estimates(total.shannon, FALSE)
plot_means(total.richness) + plot_estimates(total.richness, FALSE)

# TREE
plot_means(tree.shannon) + plot_estimates(tree.shannon, TRUE)
plot_means(tree.richness) + plot_estimates(tree.richness, TRUE)

#SHRUB
plot_means(shrub.shannon) + plot_estimates(shrub.shannon, TRUE)
plot_means(shrub.richness) + plot_estimates(shrub.richness, TRUE)

#HERB
plot_means(herb.shannon) + plot_estimates(herb.shannon, FALSE)
plot_means(herb.richness) + plot_estimates(herb.richness, TRUE)

#BRYOID
plot_means(bryoid.shannon) + plot_estimates(bryoid.shannon, FALSE)
plot_means(bryoid.richness) + plot_estimates(bryoid.richness, TRUE)

# INTERACTIONS
plot_interaction(total.richness)
plot_interaction(tree.shannon)
plot_interaction(herb.richness)
# 8. Figure alternatives  ------------------------------------------------------
#' Likely not the ones that will be used in the report.

## 8.1 model means w/bars --------------

plot_means_bars <- function(model){
  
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
                    size = 0.8) +
    
    geom_col(data = emm_df,
             aes(x = emmean, 
                 y = treatment,
                 colour = treatment,
                 fill = treatment),
             alpha = 0.3,
             position = position_dodge(width = 0.5)) +
    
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
    scale_fill_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20")) +
    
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
}


## 8.2 model means w/boxplot --------------

plot_means_boxplot <- function(model){
  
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
                    size = 0.8) +
    
    geom_boxplot(data = get(responseVar), 
                 aes(x = get(vegGroup), 
                     y = treatment,
                     colour = treatment,
                     fill = treatment),
             alpha = 0.2,
             width = 0.5) +
    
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
    scale_fill_manual(values = c("#A8E6A3", "#6BBF59", "#3E8E3A", "#556B2F", "#1B5E20")) +
    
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
}


# 9. Model tabels --------------------------------------------------------------

## 9.1 Shannon --------------

tbl_shannon <- Map(function(model, var_name) {
  
  expon <- family(model)$link != "identity"
  
  tbl_regression(model,
                 exponentiate = expon,
                 component = "cond") %>%
    modify_table_body(~ .x %>%
                        mutate(
                          variable = if_else(variable == var_name, "pre-harvest shannon", variable),
                          var_label = if_else(variable == "pre-harvest shannon", "pre-harvest shannon", var_label),
                          label = if_else(variable == "pre-harvest shannon", "pre-harvest shannon", label)
                        )
    ) %>%
    bold_p() %>%
    bold_labels()
}, 
list(total.shannon, tree.shannon, shrub.shannon, herb.shannon, bryoid.shannon), 
c("preTOTAL", "preTREE", "preSHRUB", "preHERB", "preBRYOID"))

# Merge side by side
tbl_merge(
  tbls = tbl_shannon,
  tab_spanner = c("TOTAL", "TREE", "SHRUB", "HERB", "BRYOID")
)



## 9.2 Richness --------------

tbl_rich <- Map(function(model, var_name) {
  
  expon <- family(model)$link != "identity"
  
  tbl_regression(model,
                 exponentiate = expon,
                 component = "cond") %>%
    modify_table_body(~ .x %>%
                        mutate(
                          variable = if_else(variable == var_name, "pre-harvest richness", variable),
                          var_label = if_else(variable == "pre-harvest richness", "pre-harvest richness", var_label),
                          label = if_else(variable == "pre-harvest richness", "pre-harvest richness", label)
                        )
    ) %>%
    #add_glance_source_note(
    #  label = list(sigma = "\U03C3"),
    #  include = c(AIC, sigma)
    #  ) %>%
    #add_global_p() %>%
    bold_p() %>%
    bold_labels()
}, 
list(total.richness, tree.richness, shrub.richness, herb.richness, bryoid.richness), 
c("preTOTAL", "preTREE", "preSHRUB", "preHERB", "preBRYOID"))

# Merge side by side
tbl_merge(
  tbls = tbl_rich,
  tab_spanner = c("TOTAL", "TREE", "SHRUB", "HERB", "BRYOID")
)




## 9.3 vegGroup --------------


tbl_list <- Map(function(model, var_name) {
  tbl_regression(model, 
                 exponentiate = FALSE) %>%
    modify_table_body(~ .x %>%
                        mutate(
                          variable = if_else(variable == var_name, "pre-harvest richness", variable),
                          var_label = if_else(variable == "pre-harvest richness", "pre-harvest richness", var_label),
                          label = if_else(variable == "pre-harvest richness", "pre-harvest richness", label)
                        )
    ) %>%
    #add_glance_source_note(
    #  label = list(sigma = "\U03C3"),
    #  include = c(AIC, sigma)
    #  ) %>%
    add_global_p() %>%
    bold_p() %>%
    bold_labels()
}, 
list(total.richness, tree.richness, shrub.richness, herb.richness, bryoid.richness), 
c("preTOTAL", "preTREE", "preSHRUB", "preHERB", "preBRYOID"))

# Merge side by side
tbl_merge(
  tbls = tbl_list,
  tab_spanner = c("TOTAL", "TREE", "SHRUB", "HERB", "BRYOID")
)
