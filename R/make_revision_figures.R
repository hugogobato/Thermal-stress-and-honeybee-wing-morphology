#!/usr/bin/env Rscript
# ==============================================================================
# BJLS-8336 Major Revision — Publication-Ready Figures Script (Phase 2)
# "Phenotypic plasticity and developmental stability of the Apis mellifera wing
#  across contrasting thermal environments"
#
# Generates vector PDF (editable text via cairo_pdf) and 300-dpi PNG figures in:
#   results/figures_revision/
#
# Figures produced:
#   - Figure_2  (.pdf, .png): Mean vein length (vein 1–vein 5) boxplots (12 pairs)
#   - Figure_3  (.pdf, .png): Three-panel LDA LD1 density plots
#   - Figure_4  (.pdf, .png): Combined DA heatmap (4A) + DA-corrected FA (4B)
#   - Figure_4A (.pdf, .png): Standalone Panel A (DA heatmap, Holm-Bonferroni)
#   - Figure_4B (.pdf, .png): Standalone Panel B (Paired colony DA-corrected FA)
#   - Figure_5  (.pdf, .png): Combined Reaction norms (5A) + GxE scatter (5B)
#   - Figure_5A (.pdf, .png): Standalone Panel A (Reaction norms, bee-level means)
#   - Figure_5B (.pdf, .png): Standalone Panel B (Bivariate GxE scatterplots)
#   - Figure_S1 (.pdf, .png): 4-panel PCA (scree, origin, wing side, colony pair)
#   - Figure_S2 (.pdf, .png): 3-panel Robust PCA (MCD) + Mahalanobis + Q-Q plot
#
# Usage:
#   Rscript R/make_revision_figures.R
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(tibble)
  library(patchwork)
  library(ggrepel)
  library(MASS)
  library(rrcov)
  library(scales)
})

# Prevent MASS::select from masking dplyr::select
select <- dplyr::select

# ── Resolve paths ──────────────────────────────────────────────────────────────
if (file.exists("data/data_clean.csv")) {
  BASE_DIR <- normalizePath(".")
} else if (file.exists("../data/data_clean.csv")) {
  BASE_DIR <- normalizePath("..")
} else {
  stop("Could not locate data/data_clean.csv. Run from repo root or R/ directory.")
}

DATA_PATH   <- file.path(BASE_DIR, "data", "data_clean.csv")
RESULTS_DIR <- file.path(BASE_DIR, "results")
OUT_DIR     <- file.path(RESULTS_DIR, "figures_revision")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

cat("Base directory:  ", BASE_DIR, "\n")
cat("Output directory:", OUT_DIR, "\n\n")

# ── Global Typography, Theme & Colour Palettes ─────────────────────────────────
# Colourblind-safe academic palettes
PAL_ORIGIN <- c(
  "Coyhaique"       = "#2B6CB0",   # steel blue
  "Ribeirão Preto"  = "#D95F02"    # warm vermilion
)

PAL_SIDE <- c(
  "Right" = "#009E73",             # teal green
  "Left"  = "#762A83"              # muted purple
)

# 12 high-contrast, distinguishable colours on white background (01–12)
PAL_PAIR12 <- c(
  "01" = "#1F78B4",
  "02" = "#E31A1C",
  "03" = "#33A02C",
  "04" = "#FF7F00",
  "05" = "#6A3D9A",
  "06" = "#B15928",
  "07" = "#1B9E77",
  "08" = "#E7298A",
  "09" = "#66A61E",
  "10" = "#E6AB02",
  "11" = "#A6761D",
  "12" = "#4D4D4D"
)

VEIN_COLS   <- c("nerv01", "nerv02", "nerv03", "nerv04", "nerv05")
VEIN_LABELS <- c(
  nerv01 = "vein 1",
  nerv02 = "vein 2",
  nerv03 = "vein 3",
  nerv04 = "vein 4",
  nerv05 = "vein 5"
)
VEIN_LEVELS <- unname(VEIN_LABELS)

ORIGIN_LABELS <- c(
  Chile          = "Coyhaique",
  Ribeirao_Preto = "Ribeirão Preto"
)

# Base publication theme
theme_bjls <- function(base_size = 11) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      panel.grid.minor    = element_blank(),
      panel.grid.major    = element_line(colour = "grey90", linewidth = 0.35),
      panel.border        = element_rect(colour = "grey30", linewidth = 0.6),
      strip.background    = element_rect(fill = "grey95", colour = "grey30", linewidth = 0.5),
      strip.text          = element_text(face = "bold", size = base_size, colour = "grey10"),
      axis.title          = element_text(face = "bold", size = base_size, colour = "grey10"),
      axis.title.x        = element_text(margin = margin(t = 6)),
      axis.title.y        = element_text(margin = margin(r = 6)),
      axis.text           = element_text(size = base_size - 1, colour = "grey20"),
      plot.title          = element_text(face = "bold", size = base_size + 1, colour = "grey10"),
      plot.subtitle       = element_text(size = base_size - 0.5, colour = "grey30"),
      legend.title        = element_text(face = "bold", size = base_size - 0.5),
      legend.text         = element_text(size = base_size - 1),
      legend.background   = element_rect(fill = "white", colour = NA),
      legend.key          = element_rect(fill = "white", colour = NA),
      plot.background     = element_rect(fill = "white", colour = NA),
      plot.margin         = margin(6, 8, 6, 8)
    )
}

theme_set(theme_bjls(base_size = 11))

# ── Helper Functions ───────────────────────────────────────────────────────────
scale_pop <- function(x) {
  x   <- as.matrix(x)
  mu  <- colMeans(x)
  sdp <- sqrt(colMeans(sweep(x, 2, mu, "-")^2))
  sweep(sweep(x, 2, mu, "-"), 2, sdp, "/")
}

fmt_p <- function(p) {
  ifelse(p < 0.001, "p < 0.001", sprintf("p = %.3f", p))
}

fmt_p_short <- function(p) {
  ifelse(p < 0.001, "p < 0.001",
         ifelse(p >= 0.05, sprintf("p = %.2f (n.s.)", p),
                sprintf("p = %.3f", p)))
}

save_pub_figure <- function(plot_obj, stem, width, height) {
  pdf_path <- file.path(OUT_DIR, paste0(stem, ".pdf"))
  png_path <- file.path(OUT_DIR, paste0(stem, ".png"))

  ggsave(
    filename = pdf_path,
    plot     = plot_obj,
    width    = width,
    height   = height,
    units    = "in",
    device   = cairo_pdf,
    bg       = "white"
  )
  ggsave(
    filename = png_path,
    plot     = plot_obj,
    width    = width,
    height   = height,
    units    = "in",
    dpi      = 300,
    device   = "png",
    bg       = "white"
  )
  cat(sprintf("  [SAVED] %s.pdf (%.1f KB) & %s.png (%.1f KB)\n",
              stem, file.info(pdf_path)$size / 1024,
              stem, file.info(png_path)$size / 1024))
}

# ── 0. Load Raw & Phase 1 Output Data ──────────────────────────────────────────
cat("=== 0. Loading data and Phase 1 results ===\n")

df_raw <- read_csv(
  DATA_PATH,
  na = c("", "NA", "--"),
  show_col_types = FALSE
) %>%
  mutate(
    origin       = factor(origin, levels = c("Chile", "Ribeirao_Preto")),
    origin_label = factor(unname(ORIGIN_LABELS[as.character(origin)]),
                          levels = c("Coyhaique", "Ribeirão Preto")),
    side         = factor(side, levels = c("right", "left")),
    side_label   = factor(ifelse(side == "right", "Right", "Left"),
                          levels = c("Right", "Left")),
    pair_id      = factor(str_pad(as.character(pair_id), width = 2, pad = "0"),
                          levels = sprintf("%02d", 1:12)),
    colony_code  = str_replace(colony_label, "^CH", "COY") %>%
                     str_replace("^RP", "RPR"),
    bee_id       = factor(paste(colony_label, amost, sep = "_"))
  )

df_complete <- df_raw %>% drop_na(all_of(VEIN_COLS))
df_right    <- df_complete %>% filter(side == "right")

paired_bee_ids <- df_complete %>%
  count(bee_id) %>%
  filter(n == 2) %>%
  pull(bee_id)

df_paired_wings <- df_complete %>%
  filter(bee_id %in% paired_bee_ids)

df_bee_mean <- df_paired_wings %>%
  group_by(bee_id, pair_id, origin, origin_label, colony_label, colony_code, amost) %>%
  summarise(across(all_of(VEIN_COLS), mean), .groups = "drop")

# Phase 1 summary CSVs
res_da_colony   <- read_csv(file.path(RESULTS_DIR, "results_da_colony.csv"),
                            show_col_types = FALSE)
res_fa_colony   <- read_csv(file.path(RESULTS_DIR, "results_fa_corrected_colony.csv"),
                            show_col_types = FALSE)
res_fa_lmm      <- read_csv(file.path(RESULTS_DIR, "results_fa_lmm.csv"),
                            show_col_types = FALSE)
res_gxe_corr    <- read_csv(file.path(RESULTS_DIR, "results_gxe_correlations.csv"),
                            show_col_types = FALSE)
res_lda         <- read_csv(file.path(RESULTS_DIR, "results_lda.csv"),
                            show_col_types = FALSE)

cat(sprintf("  Complete wings: %d | Complete right wings: %d | Paired workers: %d\n\n",
            nrow(df_complete), nrow(df_right), nrow(df_bee_mean)))

# ==============================================================================
# FIGURE 2: Boxplots of Mean Vein Length (vein 1–vein 5, mm) by Colony Pair
# ==============================================================================
cat("=== Generating Figure 2 ===\n")

df_fig2 <- df_right %>%
  mutate(mean_vein = rowMeans(across(all_of(VEIN_COLS))))

p_fig2 <- ggplot(df_fig2, aes(x = pair_id, y = mean_vein, fill = origin_label)) +
  geom_boxplot(
    width         = 0.66,
    linewidth     = 0.55,
    colour        = "grey20",
    outlier.size  = 1.0,
    outlier.alpha = 0.45,
    outlier.shape = 16,
    position      = position_dodge(width = 0.76)
  ) +
  scale_fill_manual(values = PAL_ORIGIN, name = "Origin") +
  scale_y_continuous(breaks = pretty_breaks(n = 6)) +
  labs(
    x = "Matched colony pair",
    y = "Mean vein length (vein 1\u2013vein 5, mm)"
  ) +
  theme_bjls(base_size = 11.5) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position    = "top",
    legend.direction   = "horizontal",
    legend.box.spacing = unit(4, "pt")
  )

save_pub_figure(p_fig2, "Figure_2", width = 10.5, height = 5.0)

# ==============================================================================
# FIGURE 3: Three-Panel Linear Discriminant Analysis (LD1 Density)
# ==============================================================================
cat("\n=== Generating Figure 3 ===\n")

# Panel A: Origin discrimination (right wing, n = 2,046)
X_right  <- as.matrix(df_right[VEIN_COLS])
y_origin <- df_right$origin_label

lda_origin_loo  <- MASS::lda(x = X_right, grouping = y_origin, CV = TRUE)
acc_origin      <- mean(lda_origin_loo$class == y_origin) * 100
lda_origin_full <- MASS::lda(x = X_right, grouping = y_origin)
ld1_origin      <- as.numeric(predict(lda_origin_full, X_right)$x[, 1])
if (mean(ld1_origin[y_origin == "Coyhaique"]) > 0) ld1_origin <- -ld1_origin

df_lda_A <- tibble(LD1 = ld1_origin, group = y_origin)
means_A  <- df_lda_A %>% group_by(group) %>% summarise(mu = mean(LD1), .groups = "drop")

p_fig3A <- ggplot(df_lda_A, aes(x = LD1, fill = group, colour = group)) +
  geom_density(alpha = 0.35, linewidth = 0.75) +
  geom_vline(data = means_A, aes(xintercept = mu, colour = group),
             linetype = "dashed", linewidth = 0.65, show.legend = FALSE) +
  scale_fill_manual(values = PAL_ORIGIN, name = "Origin") +
  scale_colour_manual(values = PAL_ORIGIN, name = "Origin") +
  labs(
    x        = "LD1 score",
    y        = "Density",
    title    = "Origin (right wing)",
    subtitle = sprintf("LOO-CV accuracy = %.1f%% (n = %s wings)",
                       acc_origin, comma(nrow(df_lda_A)))
  ) +
  theme_bjls(base_size = 11) +
  theme(
    legend.position  = "bottom",
    legend.title     = element_text(size = 10),
    plot.title       = element_text(size = 11.5),
    plot.subtitle    = element_text(size = 9.5)
  )

# Helper for Wing-side discrimination within each origin
make_lda_side_panel <- function(orig_code, orig_display) {
  d_sub  <- df_complete %>% filter(as.character(origin) == orig_code)
  X_sub  <- as.matrix(d_sub[VEIN_COLS])
  y_side <- d_sub$side_label

  lda_loo  <- MASS::lda(x = X_sub, grouping = y_side, CV = TRUE)
  acc_s    <- mean(lda_loo$class == y_side) * 100
  lda_full <- MASS::lda(x = X_sub, grouping = y_side)
  ld1_s    <- as.numeric(predict(lda_full, X_sub)$x[, 1])
  if (mean(ld1_s[y_side == "Left"]) > 0) ld1_s <- -ld1_s

  df_s    <- tibble(LD1 = ld1_s, group = y_side)
  means_s <- df_s %>% group_by(group) %>% summarise(mu = mean(LD1), .groups = "drop")

  ggplot(df_s, aes(x = LD1, fill = group, colour = group)) +
    geom_density(alpha = 0.35, linewidth = 0.75) +
    geom_vline(data = means_s, aes(xintercept = mu, colour = group),
               linetype = "dashed", linewidth = 0.65, show.legend = FALSE) +
    scale_fill_manual(values = PAL_SIDE, name = "Wing side") +
    scale_colour_manual(values = PAL_SIDE, name = "Wing side") +
    labs(
      x        = "LD1 score",
      y        = "Density",
      title    = sprintf("Wing side within %s", orig_display),
      subtitle = sprintf("LOO-CV accuracy = %.1f%% (n = %s wings)",
                         acc_s, comma(nrow(df_s)))
    ) +
    theme_bjls(base_size = 11) +
    theme(
      legend.position = "bottom",
      legend.title    = element_text(size = 10),
      plot.title      = element_text(size = 11.5),
      plot.subtitle   = element_text(size = 9.5)
    )
}

p_fig3B <- make_lda_side_panel("Chile", "Coyhaique")
p_fig3C <- make_lda_side_panel("Ribeirao_Preto", "Ribeirão Preto")

p_fig3 <- (p_fig3A | p_fig3B | p_fig3C) +
  plot_annotation(
    tag_levels = "A",
    theme      = theme(plot.margin = margin(4, 4, 4, 4))
  ) &
  theme(plot.tag = element_text(face = "bold", size = 13))

save_pub_figure(p_fig3, "Figure_3", width = 12.6, height = 4.5)

# ==============================================================================
# FIGURE 4: Directional Asymmetry (4A) & DA-Corrected Fluctuating Asymmetry (4B)
# ==============================================================================
cat("\n=== Generating Figure 4 (4A, 4B, and combined) ===\n")

# ── Panel 4A: Colony-level DA heatmap (Holm-Bonferroni across 120 vein tests) ──
colony_levels <- c(sprintf("COY%02d", 1:12), sprintf("RPR%02d", 1:12))

df_da <- res_da_colony %>%
  filter(trait %in% VEIN_LEVELS) %>%
  mutate(
    trait       = factor(trait, levels = VEIN_LEVELS),
    colony_code = factor(colony_code, levels = rev(colony_levels)),
    sig_stars   = case_when(
      is.na(wilcox_pvalue_holm)     ~ "",
      wilcox_pvalue_holm < 0.001    ~ "***",
      wilcox_pvalue_holm < 0.01     ~ "**",
      wilcox_pvalue_holm < 0.05     ~ "*",
      TRUE                          ~ ""
    ),
    val_str     = ifelse(mean_diff_RL < 0,
                         paste0("\u2212", sprintf("%.3f", abs(mean_diff_RL))),
                         sprintf("%.3f", mean_diff_RL)),
    cell_label  = ifelse(sig_stars != "",
                         paste0(val_str, " ", sig_stars),
                         val_str),
    text_col    = ifelse(abs(mean_diff_RL) > 0.042, "white", "grey10")
  )

lim_da <- max(abs(df_da$mean_diff_RL), na.rm = TRUE)
lim_da <- ceiling(lim_da * 100) / 100  # round up nicely (e.g. 0.08)

p_fig4A <- ggplot(df_da, aes(x = trait, y = colony_code, fill = mean_diff_RL)) +
  geom_tile(colour = "white", linewidth = 0.45) +
  geom_text(aes(label = cell_label, colour = text_col),
            size = 2.65, fontface = "plain", show.legend = FALSE) +
  geom_hline(yintercept = 12.5, colour = "grey15", linewidth = 0.9) +
  scale_colour_identity() +
  scale_fill_gradient2(
    low      = "#2166AC",
    mid      = "#FFFFFF",
    high     = "#B2182B",
    midpoint = 0,
    limits   = c(-lim_da, lim_da),
    breaks   = pretty_breaks(n = 5),
    name     = "Mean DA\n(R \u2212 L, mm)"
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(
    x        = "Wing vein",
    y        = "Colony",
    title    = "Directional asymmetry (mean R \u2212 L)",
    subtitle = "Paired Wilcoxon (Holm\u2013Bonferroni, 120 tests): * p < 0.05, ** p < 0.01, *** p < 0.001"
  ) +
  theme_bjls(base_size = 10.5) +
  theme(
    panel.grid         = element_blank(),
    axis.text.y        = element_text(size = 8.5, family = "mono"),
    axis.text.x        = element_text(size = 9.5, face = "bold"),
    plot.title         = element_text(size = 11.5),
    plot.subtitle      = element_text(size = 8.5),
    legend.position    = "bottom",
    legend.key.width   = unit(1.4, "cm"),
    legend.key.height  = unit(0.35, "cm"),
    legend.title       = element_text(size = 9, vjust = 0.85)
  )

save_pub_figure(p_fig4A, "Figure_4A", width = 6.2, height = 8.2)

# ── Panel 4B: Paired colony-level DA-corrected FA (FA_corr) ───────────────────
df_fa_plot <- res_fa_colony %>%
  filter(trait %in% VEIN_LEVELS) %>%
  mutate(
    trait        = factor(trait, levels = VEIN_LEVELS),
    origin_label = factor(origin_label, levels = c("Coyhaique", "Ribeirão Preto")),
    pair_id      = factor(str_pad(as.character(pair_id), width = 2, pad = "0"),
                          levels = sprintf("%02d", 1:12))
  )

# Extract LMM p-values for FA_corr
df_fa_annot <- res_fa_lmm %>%
  filter(metric == "FA_corr", trait %in% VEIN_LEVELS) %>%
  mutate(
    trait = factor(trait, levels = VEIN_LEVELS),
    label = case_when(
      p_value_wald < 0.001 ~ "LMM: p < 0.001 ***",
      p_value_wald < 0.01  ~ sprintf("LMM: p = %.3f ** (RPR \u2212%.1f%%)",
                                     p_value_wald, abs(pct_change_RPR_vs_COY)),
      p_value_wald < 0.05  ~ sprintf("LMM: p = %.3f *", p_value_wald),
      TRUE                 ~ sprintf("LMM: p = %.2f (n.s.)", p_value_wald)
    )
  ) %>%
  left_join(
    df_fa_plot %>%
      group_by(trait) %>%
      summarise(y_max = max(mean_FA_corr), y_min = min(mean_FA_corr), .groups = "drop"),
    by = "trait"
  ) %>%
  mutate(
    y_pos = y_max + 0.16 * (y_max - y_min),
    y_top = y_max + 0.28 * (y_max - y_min)
  )

df_fa_means <- df_fa_plot %>%
  group_by(trait, origin_label) %>%
  summarise(
    mu = mean(mean_FA_corr),
    se = sd(mean_FA_corr) / sqrt(n()),
    .groups = "drop"
  )

p_fig4B <- ggplot(df_fa_plot, aes(x = origin_label, y = mean_FA_corr)) +
  geom_line(aes(group = pair_id), colour = "grey65", linewidth = 0.55, alpha = 0.85) +
  geom_point(aes(colour = origin_label), size = 2.3, alpha = 0.85) +
  geom_errorbar(
    data = df_fa_means,
    aes(y = mu, ymin = mu - se, ymax = mu + se, colour = origin_label),
    width = 0.10, linewidth = 0.85,
    position = position_nudge(x = c(-0.16, 0.16))
  ) +
  geom_point(
    data = df_fa_means,
    aes(y = mu, fill = origin_label),
    shape = 23, size = 3.2, colour = "grey15", stroke = 0.7,
    position = position_nudge(x = c(-0.16, 0.16))
  ) +
  geom_blank(data = df_fa_annot, aes(x = 1.5, y = y_top)) +
  geom_text(
    data = df_fa_annot,
    aes(x = 1.5, y = y_pos, label = label),
    size = 3.05, fontface = "bold", colour = "grey15", inherit.aes = FALSE
  ) +
  facet_wrap(~ trait, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = PAL_ORIGIN, name = "Origin") +
  scale_fill_manual(values = PAL_ORIGIN, name = "Origin") +
  scale_x_discrete(expand = expansion(add = c(0.45, 0.45))) +
  scale_y_continuous(breaks = pretty_breaks(n = 4)) +
  labs(
    x        = "Origin",
    y        = expression(bold("DA-corrected FA  (" * "|" * "(R" * "\u2212" * "L)" * "\u2212" * bar(DA)[colony] * "|" * ", mm)")),
    title    = "DA-corrected fluctuating asymmetry",
    subtitle = "Matched colony pairs (n = 12); diamonds show origin mean \u00B1 SE"
  ) +
  theme_bjls(base_size = 10.5) +
  theme(
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_text(size = 9.0),
    plot.title         = element_text(size = 11.5),
    plot.subtitle      = element_text(size = 8.5),
    legend.position    = c(0.76, 0.14),
    legend.background  = element_rect(fill = "white", colour = "grey75", linewidth = 0.4),
    legend.margin      = margin(6, 10, 6, 10)
  )

save_pub_figure(p_fig4B, "Figure_4B", width = 6.8, height = 8.2)

# Combined Figure 4 (4A left, 4B right)
p_fig4 <- (p_fig4A | p_fig4B) +
  plot_layout(widths = c(0.92, 1.08)) +
  plot_annotation(
    tag_levels = "A",
    theme      = theme(plot.margin = margin(4, 4, 4, 4))
  ) &
  theme(plot.tag = element_text(face = "bold", size = 13))

save_pub_figure(p_fig4, "Figure_4", width = 13.0, height = 8.4)

# ==============================================================================
# FIGURE 5: Reaction Norms (5A) & Bivariate GxE Scatterplots (5B)
# Using bee-level means (average of R and L wings per paired worker, n = 2,038)
# to eliminate directional asymmetry / wing-side confounding.
# ==============================================================================
cat("\n=== Generating Figure 5 (5A, 5B, and combined) ===\n")

colony_bee_means <- df_bee_mean %>%
  group_by(pair_id, origin, origin_label) %>%
  summarise(across(all_of(VEIN_COLS), mean), .groups = "drop")

# ── Panel 5A: Reaction norms across all 12 colony pairs (01–12) ───────────────
rn_long <- colony_bee_means %>%
  pivot_longer(all_of(VEIN_COLS), names_to = "raw_col", values_to = "mean_mm") %>%
  mutate(
    trait   = factor(unname(VEIN_LABELS[raw_col]), levels = VEIN_LEVELS),
    pair_id = factor(as.character(pair_id), levels = sprintf("%02d", 1:12))
  )

p_fig5A <- ggplot(rn_long, aes(x = origin_label, y = mean_mm,
                               group = pair_id, colour = pair_id)) +
  geom_line(linewidth = 0.95, alpha = 0.9) +
  geom_point(size = 2.3) +
  facet_wrap(~ trait, nrow = 1, scales = "free_y") +
  scale_colour_manual(
    values = PAL_PAIR12,
    limits = sprintf("%02d", 1:12),
    drop   = FALSE,
    name   = "Colony pair"
  ) +
  scale_x_discrete(
    limits = c("Coyhaique", "Ribeirão Preto"),
    labels = c("Coyhaique", "Ribeirão\nPreto"),
    expand = expansion(add = c(0.25, 0.25))
  ) +
  scale_y_continuous(breaks = pretty_breaks(n = 5)) +
  labs(
    x = "Origin",
    y = "Colony mean vein length (mm)"
  ) +
  guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1.2, size = 2.6))) +
  theme_bjls(base_size = 10.5) +
  theme(
    panel.grid.major.x = element_blank(),
    legend.position    = "bottom",
    legend.box.spacing = unit(3, "pt"),
    legend.key.width   = unit(0.65, "cm")
  )

save_pub_figure(p_fig5A, "Figure_5A", width = 14.0, height = 4.2)

# ── Panel 5B: Bivariate GxE scatterplots (Pearson r & Spearman rho) ───────────
rn_wide <- colony_bee_means %>%
  select(pair_id, origin, all_of(VEIN_COLS)) %>%
  pivot_wider(
    id_cols     = pair_id,
    names_from  = origin,
    values_from = all_of(VEIN_COLS),
    names_glue  = "{.value}__{origin}"
  )

gxe_corr_bee <- res_gxe_corr %>%
  filter(dataset == "bee_mean") %>%
  mutate(trait = factor(trait, levels = VEIN_LEVELS))

gxe_panels <- lapply(seq_along(VEIN_COLS), function(i) {
  tr      <- VEIN_COLS[i]
  tr_name <- unname(VEIN_LABELS[tr])
  row_c   <- gxe_corr_bee %>% filter(raw_col == tr)

  d_sc <- tibble(
    pair_id = rn_wide$pair_id,
    COY     = rn_wide[[paste0(tr, "__Chile")]],
    RPR     = rn_wide[[paste0(tr, "__Ribeirao_Preto")]]
  )

  # Square axis limits with extra top headroom for the clean annotation box
  rng    <- range(c(d_sc$COY, d_sc$RPR))
  span   <- diff(rng)
  x_lims <- c(rng[1] - 0.08 * span, rng[2] + 0.08 * span)
  y_lims <- c(rng[1] - 0.08 * span, rng[2] + 0.28 * span)

  fit_lm <- lm(RPR ~ COY, data = d_sc)
  x_seq  <- seq(x_lims[1], x_lims[2], length.out = 60)
  d_line <- tibble(COY = x_seq, RPR = coef(fit_lm)[1] + coef(fit_lm)[2] * x_seq)

  annot_txt <- sprintf(
    "r = %.2f (%s)\n\u03C1 = %.2f (%s)",
    row_c$pearson_r,  fmt_p(row_c$pearson_p),
    row_c$spearman_rho, fmt_p(row_c$spearman_p)
  )

  ggplot(d_sc, aes(x = COY, y = RPR)) +
    geom_abline(slope = 1, intercept = 0,
                linetype = "dashed", colour = "grey50", linewidth = 0.6) +
    geom_line(data = d_line, aes(x = COY, y = RPR),
              colour = "#D95F02", linewidth = 0.95, inherit.aes = FALSE) +
    geom_point(aes(fill = pair_id), shape = 21, size = 2.8,
               colour = "grey15", stroke = 0.5, show.legend = FALSE) +
    geom_text_repel(
      aes(label = pair_id),
      size              = 2.6,
      colour            = "grey20",
      box.padding       = 0.22,
      point.padding     = 0.18,
      min.segment.length = 0.25,
      segment.colour    = "grey60",
      segment.size      = 0.3,
      max.overlaps      = 25,
      seed              = 42
    ) +
    annotate(
      "label",
      x             = x_lims[1] + 0.02 * diff(x_lims),
      y             = y_lims[2] - 0.02 * diff(y_lims),
      label         = annot_txt,
      hjust         = 0,
      vjust         = 1,
      size          = 2.75,
      lineheight    = 1.15,
      fill          = alpha("white", 0.92),
      colour        = "grey10",
      linewidth     = 0.25,
      label.padding = unit(0.22, "lines")
    ) +
    scale_fill_manual(values = PAL_PAIR12, limits = sprintf("%02d", 1:12)) +
    scale_x_continuous(breaks = pretty_breaks(n = 4)) +
    scale_y_continuous(breaks = pretty_breaks(n = 4)) +
    coord_cartesian(xlim = x_lims, ylim = y_lims) +
    labs(
      x     = "Coyhaique mean (mm)",
      y     = if (i == 1) "Ribeirão Preto mean (mm)" else NULL,
      title = tr_name
    ) +
    theme_bjls(base_size = 10.5) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 10.5, face = "bold"),
      axis.text  = element_text(size = 8.5)
    )
})

p_fig5B <- wrap_plots(gxe_panels, nrow = 1)
save_pub_figure(p_fig5B, "Figure_5B", width = 14.0, height = 3.6)

# Combined Figure 5 (5A top, 5B bottom)
p_fig5 <- (p_fig5A / p_fig5B) +
  plot_layout(heights = c(1.08, 1.0)) +
  plot_annotation(
    tag_levels = list(c("A", "B", "", "", "", "")),
    theme      = theme(plot.margin = margin(4, 4, 4, 4))
  ) &
  theme(plot.tag = element_text(face = "bold", size = 13))

save_pub_figure(p_fig5, "Figure_5", width = 14.2, height = 7.8)

# ==============================================================================
# FIGURE S1: Principal Component Analysis (4-Panel: Scree, Origin, Side, Pair)
# ==============================================================================
cat("\n=== Generating Figure S1 ===\n")

X_mat    <- as.matrix(df_complete[VEIN_COLS])
X_scaled <- scale_pop(X_mat)
pca_fit  <- prcomp(X_scaled, center = FALSE, scale. = FALSE)

# Deterministic sign convention (largest |loading| positive)
flip <- sign(pca_fit$rotation[
  cbind(apply(abs(pca_fit$rotation), 2, which.max), seq_len(ncol(pca_fit$rotation)))
])
pca_fit$rotation <- sweep(pca_fit$rotation, 2, flip, "*")
pca_fit$x        <- sweep(pca_fit$x,        2, flip, "*")

var_exp <- pca_fit$sdev^2 / sum(pca_fit$sdev^2) * 100

pca_df <- as_tibble(pca_fit$x) %>%
  mutate(
    origin_label = df_complete$origin_label,
    side_label   = df_complete$side_label,
    pair_id      = df_complete$pair_id
  )

# Panel A: Scree plot
scree_df <- tibble(PC = factor(paste0("PC", 1:5), levels = paste0("PC", 1:5)),
                   var = var_exp,
                   cum = cumsum(var_exp))

p_s1A <- ggplot(scree_df, aes(x = PC, y = var, group = 1)) +
  geom_col(fill = "#2B6CB0", alpha = 0.8, width = 0.62, colour = "grey20", linewidth = 0.4) +
  geom_line(colour = "grey20", linewidth = 0.7) +
  geom_point(colour = "grey10", size = 2.4) +
  geom_text(aes(y = var + 2.6, label = sprintf("%.1f%%", var)),
            vjust = 0, fontface = "bold", size = 3.2, colour = "grey10") +
  scale_y_continuous(limits = c(0, max(var_exp) * 1.18), breaks = pretty_breaks(n = 5)) +
  labs(
    x     = "Principal component",
    y     = "Variance explained (%)",
    title = "Scree plot (vein 1\u2013vein 5)"
  ) +
  theme_bjls(base_size = 11) +
  theme(panel.grid.major.x = element_blank())

# Panel B: PCA by Origin
p_s1B <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = origin_label)) +
  geom_point(alpha = 0.22, size = 0.9) +
  stat_ellipse(type = "norm", level = 0.95, linetype = "dashed", linewidth = 1.0) +
  scale_colour_manual(values = PAL_ORIGIN, name = "Origin") +
  labs(
    x     = sprintf("PC1 (%.1f%%)", var_exp[1]),
    y     = sprintf("PC2 (%.1f%%)", var_exp[2]),
    title = "PCA by origin (95% data ellipses)"
  ) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.2))) +
  theme_bjls(base_size = 11) +
  theme(legend.position = "bottom")

# Panel C: PCA by Wing Side
p_s1C <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = side_label)) +
  geom_point(alpha = 0.22, size = 0.9) +
  stat_ellipse(type = "norm", level = 0.95, linetype = "dashed", linewidth = 1.0) +
  scale_colour_manual(values = PAL_SIDE, name = "Wing side") +
  labs(
    x     = sprintf("PC1 (%.1f%%)", var_exp[1]),
    y     = sprintf("PC2 (%.1f%%)", var_exp[2]),
    title = "PCA by wing side (95% data ellipses)"
  ) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.2))) +
  theme_bjls(base_size = 11) +
  theme(legend.position = "bottom")

# Panel D: PCA by Colony Pair & Origin
p_s1D <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = pair_id, shape = origin_label)) +
  geom_point(alpha = 0.35, size = 1.1) +
  scale_colour_manual(
    values = PAL_PAIR12,
    limits = sprintf("%02d", 1:12),
    drop   = FALSE,
    name   = "Colony pair"
  ) +
  scale_shape_manual(
    values = c("Coyhaique" = 16, "Ribeirão Preto" = 17),
    name   = "Origin"
  ) +
  labs(
    x     = sprintf("PC1 (%.1f%%)", var_exp[1]),
    y     = sprintf("PC2 (%.1f%%)", var_exp[2]),
    title = "PCA by colony pair and origin"
  ) +
  guides(
    colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(alpha = 1, size = 2.4)),
    shape  = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 2.4))
  ) +
  theme_bjls(base_size = 11) +
  theme(
    legend.position  = "bottom",
    legend.box       = "vertical",
    legend.box.just  = "center",
    legend.spacing.y = unit(2, "pt"),
    legend.margin    = margin(2, 0, 2, 0)
  )

p_figS1 <- ((p_s1A | p_s1B) / (p_s1C | p_s1D)) +
  plot_annotation(
    tag_levels = "A",
    theme      = theme(plot.margin = margin(4, 4, 4, 4))
  ) &
  theme(plot.tag = element_text(face = "bold", size = 13))

save_pub_figure(p_figS1, "Figure_S1", width = 12.6, height = 10.6)

# ==============================================================================
# FIGURE S2: Robust PCA (MCD) + Outlier Diagnostics + Chi-Square Q–Q Plot
# ==============================================================================
cat("\n=== Generating Figure S2 ===\n")

set.seed(42)
mcd_fit     <- rrcov::CovMcd(X_scaled)
robust_cov  <- getCov(mcd_fit)
robust_mean <- getCenter(mcd_fit)

eig         <- eigen(robust_cov)
var_exp_rob <- eig$values / sum(eig$values) * 100
eigvecs     <- eig$vectors
# Deterministic sign alignment
flip_r <- sign(eigvecs[cbind(apply(abs(eigvecs), 2, which.max), seq_len(ncol(eigvecs)))])
eigvecs <- sweep(eigvecs, 2, flip_r, "*")

X_cent_r      <- sweep(X_scaled, 2, robust_mean, "-")
robust_scores <- X_cent_r %*% eigvecs

mahal_rob  <- mahalanobis(X_scaled, center = robust_mean, cov = robust_cov)
cutoff_rob <- qchisq(0.975, df = 5)
n_outliers <- sum(mahal_rob > cutoff_rob)
pct_out    <- n_outliers / length(mahal_rob) * 100

cat(sprintf("  Robust PCA: RPC1 = %.1f%%, RPC2 = %.1f%% | Outliers = %d (%.2f%%) > %.2f\n",
            var_exp_rob[1], var_exp_rob[2], n_outliers, pct_out, cutoff_rob))

# Panel A: Robust PCA by Origin
rpc_df <- tibble(
  RPC1         = robust_scores[, 1],
  RPC2         = robust_scores[, 2],
  origin_label = df_complete$origin_label
)

p_s2A <- ggplot(rpc_df, aes(x = RPC1, y = RPC2, colour = origin_label)) +
  geom_point(alpha = 0.24, size = 0.85) +
  stat_ellipse(type = "norm", level = 0.95, linetype = "dashed", linewidth = 1.0) +
  scale_colour_manual(values = PAL_ORIGIN, name = "Origin") +
  labs(
    x     = sprintf("RPC1 (%.1f%%)", var_exp_rob[1]),
    y     = sprintf("RPC2 (%.1f%%)", var_exp_rob[2]),
    title = "Robust PCA (MCD) by origin"
  ) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.2))) +
  theme_bjls(base_size = 11) +
  theme(legend.position = "bottom")

# Panel B: Sorted Robust Mahalanobis Distances
mahal_sorted <- sort(mahal_rob)
df_mahal <- tibble(
  idx        = seq_along(mahal_sorted),
  dist       = mahal_sorted,
  is_outlier = factor(ifelse(mahal_sorted > cutoff_rob, "Outlier", "Within cutoff"),
                      levels = c("Within cutoff", "Outlier"))
)

p_s2B <- ggplot(df_mahal, aes(x = idx, y = dist, colour = is_outlier)) +
  geom_point(alpha = 0.55, size = 0.7) +
  geom_hline(yintercept = cutoff_rob, colour = "#B2182B",
             linetype = "dashed", linewidth = 0.8) +
  annotate(
    "text",
    x      = 120,
    y      = cutoff_rob + 1.8,
    label  = sprintf("\u03C7\u00B2(5, 0.975) = %.2f", cutoff_rob),
    colour = "#B2182B",
    hjust  = 0,
    size   = 3.2,
    fontface = "bold"
  ) +
  scale_colour_manual(
    values = c("Within cutoff" = "#2B6CB0", "Outlier" = "#D95F02"),
    name   = NULL
  ) +
  scale_x_continuous(labels = comma) +
  labs(
    x        = sprintf("Wing observation (sorted, n = %s wings)", comma(length(mahal_sorted))),
    y        = "Robust Mahalanobis distance",
    title    = sprintf("Outlier detection (%d wings, %.1f%%)", n_outliers, pct_out)
  ) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.2))) +
  theme_bjls(base_size = 11) +
  theme(legend.position = "bottom")

# Panel C: Chi-Square Q-Q Plot
n_samp  <- length(mahal_sorted)
probs   <- ppoints(n_samp)
theor_q <- qchisq(probs, df = 5)
lims_qq <- c(0, max(c(theor_q, mahal_sorted)) * 1.03)

df_qq <- tibble(theoretical = theor_q, observed = mahal_sorted)

p_s2C <- ggplot(df_qq, aes(x = theoretical, y = observed)) +
  geom_point(colour = "#2B6CB0", alpha = 0.35, size = 0.75) +
  geom_abline(slope = 1, intercept = 0, colour = "#B2182B",
              linetype = "dashed", linewidth = 0.9) +
  coord_cartesian(xlim = lims_qq, ylim = lims_qq) +
  labs(
    x     = expression(bold("Theoretical " * chi^2 * " (df = 5) quantiles")),
    y     = "Observed Mahalanobis distance",
    title = "Chi-square Q\u2013Q plot"
  ) +
  theme_bjls(base_size = 11)

p_figS2 <- (p_s2A | p_s2B | p_s2C) +
  plot_annotation(
    tag_levels = "A",
    theme      = theme(plot.margin = margin(4, 4, 4, 4))
  ) &
  theme(plot.tag = element_text(face = "bold", size = 13))

save_pub_figure(p_figS2, "Figure_S2", width = 13.5, height = 4.8)

cat("\n=== All Phase 2 revision figures successfully generated! ===\n")
