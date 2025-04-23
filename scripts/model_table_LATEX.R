# Load necessary libraries
library(readxl)
library(dplyr)
library(tidyr)
library(knitr)
library(kableExtra)

# Load the Excel sheet
df <- read_csv("./data/Model building.csv")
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
df %>%
  select(-c(`Vegetation group`)) %>%
  kbl(booktabs = TRUE, escape = FALSE, caption = "GLMM Model Summary") %>% 
  pack_rows(
    index = c("Whole community" = 9, 
              "Whole community, separated by veg group" = 11, 
              "Trees" = 8,
              "Shrubs" = 10,
              "Herbs" = 9,
              "Bryoids" = 8
    )) %>%
    kable_styling(latex_options = c("hold_position"),
                  full_width = FALSE, position = "center")

kable(df)
