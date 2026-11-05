# =============================================================================
# Understory Plant Species Heatmap — ComplexHeatmap
#
# Inputs (already constructed in your environment):
#   delta_df  – mean Δ log-cover per spp × vegGroup × treatment × year
#   abund_spp – selected species vector (top 50 common + abundant)
#
# Figure:
#   Two heatmaps side by side: Year 1 and Year 3 post-logging
#   Columns : 4 treatments, ordered most → least logging pressure
#   Rows    : species in abund_spp, clustered within vegGroup
#   Row annotation : vegGroup brackets (left)
#   Column annotation : coloured treatment headers (top)
# =============================================================================

library(tidyverse)
library(ComplexHeatmap)  # BiocManager::install("ComplexHeatmap")
library(circlize)        # for colorRamp2()
library(grid)

# =============================================================================
# 1.  PIVOT TO MATRICES  (one per year, rows = spp, cols = treatment)
# =============================================================================

trt_levels <- c("clearcut", "seed tree", "30% retention", "60% retention")
# update year labels to match your factor levels exactly
yr1_label  <- "1yr post"
yr3_label  <- "3yr post"


df <- veg %>%
  filter(vegGroup != "GERMINANT" & vegGroup != "TREE" & treatment != "control") %>%
  filter(!grepl("SPP|UNKN|LICHEN|MOSS|SHRUB|BRYOID|HERB|1|2|3|4", spp)) %>% # drop unknown species
  select(c(location, treatment, year, NFI_id, vegGroup, spp, ec_spp_pct)) %>%
  reframe(ec_spp_pct = sum(ec_spp_pct),
          .by = c(location, treatment, year, vegGroup, NFI_id, spp)) %>%
  mutate(log_cover = log1p(ec_spp_pct))

# Within-plot Δ for post-logging years
delta_df <- df %>%
  filter(year != "pre-logging") %>%
  left_join(df %>%
              filter(year == "pre-logging") %>%
              select(spp, NFI_id, log_cover_pre = log_cover),
            by = c("spp", "NFI_id")) %>%
  mutate(
    log_cover_pre = replace_na(log_cover_pre, 0), # NA means none pre-logging
    delta = log_cover - log_cover_pre) %>%
  summarise(
    mean_delta = mean(delta, na.rm = TRUE),
    .by = c(spp, vegGroup, treatment, year))


# SUMMARISE OPTIONS
## n_plots_pres = n_distinct(NFI_id),
## n_plots_total = n_distinct(df$NFI_id[df$year == unique(year) & df$treatment == unique(treatment)]),
## mean_cov = mean(log_cover, na.rm = TRUE), # averaging across 1 and 3y post, to be used ONLY FOR RANKING
## mean_pre_cov = mean(log_cover_pre, na.rm = TRUE),  # not a delta, to be used ONLY FOR RANKING

# 2.  Select species for heatmap rows -------------------------------------------

abund_spp <- df %>%
  filter(year != "pre-logging") %>%
  summarise(mean_cov = mean(log_cover, na.rm = TRUE),
            n_plots_pres = n_distinct(NFI_id),
            n_plots_total = n_distinct(df$NFI_id), # to what level do we want to filter the total plots?
            .by = c(spp, vegGroup)) %>%
  mutate(prop_present = n_plots_pres / n_plots_total) %>%
  
  # Rank within vegGroup by pre-logging mean cover; keep top 70% cumulatively
  group_by(vegGroup) %>%
  arrange(vegGroup, desc(mean_cov)) %>%
  mutate(sum_cov = sum(mean_cov),
         relative_cov = mean_cov / sum(mean_cov)) %>%
  ungroup() %>%
  filter(prop_present >= 0.1) %>% # 106 in 10% of plots, 58 in 20% of plots
  arrange(desc(relative_cov)) %>%
  slice(1:50) %>%
  pull(spp)

# Helper: pivot delta_df to a numeric matrix for one year
make_matrix <- function(year_label) {
  delta_df %>%
    filter(spp %in% abund_spp, year == year_label) %>%
    #mutate(treatment = factor(treatment, levels = trt_levels)) %>%
    select(spp, treatment, mean_delta) %>%
    pivot_wider(names_from = treatment, values_from = mean_delta,
                values_fill = 0) %>%
    tibble::column_to_rownames("spp") %>%
    as.matrix()
}

mat_yr1 <- make_matrix(yr1_label)
mat_yr3 <- make_matrix(yr3_label)

invasive_df <- read_csv("./data/vegetation/veg_characteristics.csv") |>
  mutate(spp = case_when(
    grepl("POA.*", spp) ~ sub("^(.{3})(.*)$", "\\1 \\2", spp),
    .default = sub("^(.{4})(.*)$", "\\1 \\2", spp)),
    invasive = replace_na(invasive, 0)
  ) |>
  select(spp, invasive)

# Species present in one year but not the other get filled with 0
# (absent post-logging = no change from baseline = delta of 0)
all_spp <- union(rownames(mat_yr1), rownames(mat_yr3))

# Add missing rows of zeros to whichever matrix lacks them
pad_matrix <- function(mat, all_spp, all_cols) {
  missing_rows <- setdiff(all_spp, rownames(mat))
  missing_cols <- setdiff(all_cols, colnames(mat))
  
  if (length(missing_rows) > 0) {
    zero_rows <- matrix(0, nrow = length(missing_rows), ncol = ncol(mat),
                        dimnames = list(missing_rows, colnames(mat)))
    mat <- rbind(mat, zero_rows)
  }
  if (length(missing_cols) > 0) {
    zero_cols <- matrix(0, nrow = nrow(mat), ncol = length(missing_cols),
                        dimnames = list(rownames(mat), missing_cols))
    mat <- cbind(mat, zero_cols)
  }
  mat
}

mat_yr1 <- pad_matrix(mat_yr1, all_spp, trt_levels)
mat_yr3 <- pad_matrix(mat_yr3, all_spp, trt_levels)

# Enforce identical row and column order
mat_yr1 <- mat_yr1[all_spp, trt_levels]
mat_yr3 <- mat_yr3[all_spp, trt_levels]

# If `stopifnot` fires, it most likely means a species name has a trailing whitespace 
# or factor level inconsistency between years, which you can diagnose with 
# `setdiff(rownames(mat_yr1), rownames(mat_yr3))`.
stopifnot(identical(rownames(mat_yr1), rownames(mat_yr3)))
stopifnot(identical(colnames(mat_yr1), colnames(mat_yr3)))

invasive_vec <- invasive_df$invasive[match(rownames(mat_yr3), invasive_df$spp)]
invasive_vec <- replace_na(invasive_vec, 0) # confirmed ACER GLA and all the SALI aren't invasive.

# =============================================================================
# 2.  VEGGROUP LOOKUP  (for row annotation and within-group clustering)
# =============================================================================

veg_groups  <- c("BRYOID", "HERB", "SHRUB")   # adjust to your levels

spp_veggroup <- delta_df %>%
  filter(spp %in% abund_spp) %>%
  distinct(spp, vegGroup) %>%
  mutate(spp      = as.character(spp),
         vegGroup = factor(vegGroup, levels = veg_groups)) %>%
  arrange(vegGroup, spp)

veggroup_vec <- spp_veggroup$vegGroup[match(rownames(mat_yr3), spp_veggroup$spp)]

# =============================================================================
# 4.  COLOUR SCALES
# =============================================================================

heat_limit <- ceiling(
  quantile(abs(c(mat_yr1, mat_yr3)), 0.97, na.rm = TRUE) * 10
) / 10

col_fun <- colorRamp2(
  c(-heat_limit, 0, heat_limit),
  c("#053061",  "white", "#80001f")
)

trt_colors <- c(
  "clearcut"      = "#00C48A",
  "seed tree"     = "#0057FF",
  "30% retention" = "#FF8C00",
  "60% retention" = "#9C27B0"
)

# =============================================================================
# 5.  ANNOTATIONS
# =============================================================================

# -- Column annotation: coloured treatment header boxes

col_ann <- HeatmapAnnotation(
  Treatment = anno_text(
    x = c("clearcut", "seed tree", "small patch", "large patch"),
    which = "column",
    gpar(fontfamily = "Times", fontsize = 9),
    rot = 45,
    just = "left",
    location = 0
    ))

#col_ann <- HeatmapAnnotation(
#  Treatment = anno_block(
#    gp        = gpar(fill = NA, col = NA),
#    labels    = c("clearcut", "seed tree", "small patch", "large patch"),
#    labels_gp = gpar(fontsize = 9, fontfamily = "Times"),
#    labels_rot = 45,
#    labels_just = "bottom"
#  )
#)

# =============================================================================
# 6.  BUILD HEATMAPS
# =============================================================================

# Shared options
ht_opts <- list(
  col                  = col_fun,
  cluster_rows         = TRUE,
  cluster_columns      = FALSE,   # keep treatment order fixed
  show_row_names       = TRUE,
  show_row_dend = FALSE,
  show_column_names    = FALSE,
  column_title_gp = gpar(fontfamily = "Times", fontsize = 12, fontface = "bold"),
  row_title_gp = gpar(fontfamily = "Times", fontsize = 12, fontface = "bold"),
  row_names_gp = gpar(
    fontfamily = "Times",
    fontsize  = 7,
    col       = ifelse(invasive_vec == 1, "#E63946", "black"),
    fontface  = ifelse(invasive_vec == 1, "bold.italic", "plain")
  ),
  row_split            = veggroup_vec,
  column_split         = factor(trt_levels, levels = trt_levels),
  top_annotation       = col_ann,
  row_gap              = unit(3, "mm"),
  column_gap           = unit(1, "mm"),
  border               = FALSE,
  heatmap_legend_param = list(
    title          = "\u0394 log-cover\n(post \u2212 pre)",
    at             = c(-heat_limit, 0, heat_limit),
    labels         = c(paste0("\u2212", heat_limit), "0", paste0("+", heat_limit)),
    legend_height  = unit(4, "cm"),
    title_gp       = gpar(fontfamily = "Times", fontsize = 9),
    labels_gp      = gpar(fontfamily = "Times", fontsize = 7)
  )
)

ht_yr1 <- do.call(Heatmap, c(
  list(matrix = mat_yr1, name = "yr1",
       column_title = "1yr post",
       show_heatmap_legend = FALSE),
  ht_opts
))

ht_yr3 <- do.call(Heatmap, c(
  list(matrix = mat_yr3, name = "yr3",
       column_title = "3yr post",
       show_heatmap_legend = TRUE),
  ht_opts
))

# =============================================================================
# 7.  DRAW AND SAVE
# =============================================================================

ht_list <- ht_yr1 + ht_yr3

fig_height <- nrow(mat_yr3)

# PDF
#pdf("understory_heatmap.pdf", width = 12, height = fig_height)
#draw(ht_list,
#     merge_legend         = TRUE,
#     heatmap_legend_side  = "right",
#     annotation_legend_side = "right")
#dev.off()

# PNG
png("./figures/veg/understory_heatmap.png", width = 6, height = 8,
    units = "in", res = 300)
draw(ht_list,
     merge_legend           = TRUE,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right")
dev.off()

message(sprintf("Saved. %d species | %.1f in tall", nrow(mat_yr3), fig_height))