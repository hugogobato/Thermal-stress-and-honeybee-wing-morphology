# Corrected Stratified PERMANOVA (BJLS-8336 Major Revision)
# Fixes within-individual pseudoreplication of paired right/left wings:
#   1. Between-individual origin effect: bee-level mean Y_mean ~ origin (n = 2,038),
#      permutations restricted within maternal lineage (blocks = pair_id).
#   2. Sensitivity check: right-wing-only Y_right ~ origin (n = 2,046),
#      permutations restricted within pair_id.
#   3. Multivariate origin x side interaction: bee-level signed asymmetry
#      D = Y_right - Y_left ~ origin (n = 2,038), permutations restricted within pair_id.
#   4. Within-individual side and origin:side: paired wings (n = 4,076 wings, 2,038 bees),
#      Condition(bee_id) with permutations restricted within bee_id (Euclidean RDA = PERMANOVA).
#
# Usage:  Rscript R/permanova.R   (from repo root or inside R/)

suppressPackageStartupMessages({
  library(vegan)
  library(permute)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
})

if (file.exists("data/data_clean.csv")) {
  BASE_DIR <- normalizePath(".")
} else if (file.exists("../data/data_clean.csv")) {
  BASE_DIR <- normalizePath("..")
} else {
  stop("Could not locate data/data_clean.csv.")
}

VEIN_COLS <- c("nerv01", "nerv02", "nerv03", "nerv04", "nerv05")

df <- read_csv(
  file.path(BASE_DIR, "data", "data_clean.csv"),
  na = c("", "NA", "--"),
  show_col_types = FALSE
) %>%
  mutate(
    origin  = factor(origin, levels = c("Chile", "Ribeirao_Preto")),
    side    = factor(side,   levels = c("right", "left")),
    pair_id = factor(str_pad(as.character(pair_id), width = 2, pad = "0")),
    bee_id  = factor(paste(colony_label, amost, sep = "_"))
  )

df_complete <- df %>% drop_na(all_of(VEIN_COLS))
paired_ids  <- df_complete %>% count(bee_id) %>% filter(n == 2) %>% pull(bee_id)
df_paired   <- df_complete %>% filter(bee_id %in% paired_ids) %>% mutate(bee_id = droplevels(bee_id))

df_bee_mean <- df_paired %>%
  group_by(bee_id, pair_id, origin, colony_label) %>%
  summarise(across(all_of(VEIN_COLS), mean), .groups = "drop")

df_bee_diff <- df_paired %>%
  select(bee_id, pair_id, origin, colony_label, side, all_of(VEIN_COLS)) %>%
  pivot_wider(names_from = side, values_from = all_of(VEIN_COLS), names_sep = "__") %>%
  transmute(
    bee_id, pair_id, origin, colony_label,
    nerv01 = nerv01__right - nerv01__left,
    nerv02 = nerv02__right - nerv02__left,
    nerv03 = nerv03__right - nerv03__left,
    nerv04 = nerv04__right - nerv04__left,
    nerv05 = nerv05__right - nerv05__left
  )

df_right <- df_complete %>% filter(side == "right")

extract_adonis <- function(res, analysis_name, scaling_type, strata_desc, n_units) {
  as.data.frame(res) %>%
    rownames_to_column("term") %>%
    transmute(
      analysis = analysis_name,
      scaling  = scaling_type,
      strata   = strata_desc,
      n_units  = n_units,
      term     = term,
      Df       = Df,
      SumOfSqs = SumOfSqs,
      R2       = R2,
      F_stat   = F,
      p_value  = `Pr(>F)`
    )
}

perm_rows <- list()
for (sc in c("standardized", "raw")) {
  Y_mean <- as.matrix(df_bee_mean[VEIN_COLS])
  if (sc == "standardized") Y_mean <- scale(Y_mean)
  set.seed(42)
  p_mean <- adonis2(
    Y_mean ~ origin, data = df_bee_mean, method = "euclidean",
    permutations = how(blocks = df_bee_mean$pair_id, nperm = 999), parallel = 4
  )
  perm_rows[[paste0("bee_mean_", sc)]] <- extract_adonis(
    p_mean, "bee_mean_origin", sc, "blocks = pair_id", nrow(df_bee_mean)
  )

  Y_rw <- as.matrix(df_right[VEIN_COLS])
  if (sc == "standardized") Y_rw <- scale(Y_rw)
  set.seed(42)
  p_rw <- adonis2(
    Y_rw ~ origin, data = df_right, method = "euclidean",
    permutations = how(blocks = df_right$pair_id, nperm = 999), parallel = 4
  )
  perm_rows[[paste0("right_wing_", sc)]] <- extract_adonis(
    p_rw, "right_wing_origin", sc, "blocks = pair_id", nrow(df_right)
  )

  Y_D <- as.matrix(df_bee_diff[VEIN_COLS])
  if (sc == "standardized") Y_D <- scale(Y_D)
  set.seed(42)
  p_D <- adonis2(
    Y_D ~ origin, data = df_bee_diff, method = "euclidean",
    permutations = how(blocks = df_bee_diff$pair_id, nperm = 999), parallel = 4
  )
  perm_rows[[paste0("asymmetry_D_", sc)]] <- extract_adonis(
    p_D, "bee_asymmetry_D_origin", sc, "blocks = pair_id", nrow(df_bee_diff)
  )

  Y_w <- as.matrix(df_paired[VEIN_COLS])
  if (sc == "standardized") Y_w <- scale(Y_w)
  Y_w_df <- as_tibble(Y_w) %>%
    mutate(bee_id = df_paired$bee_id) %>%
    group_by(bee_id) %>%
    mutate(across(all_of(VEIN_COLS), ~ .x - mean(.x))) %>%
    ungroup()
  Y_within <- as.matrix(Y_w_df[VEIN_COLS])

  df_pw_c <- df_paired %>%
    mutate(
      side_c      = if_else(side == "right", 0.5, -0.5),
      orig_c      = if_else(origin == "Ribeirao_Preto", 0.5, -0.5),
      side_x_orig = side_c * orig_c
    )

  set.seed(42)
  rda_w <- rda(Y_within ~ side_c + side_x_orig, data = df_pw_c)
  an_w  <- anova.cca(
    rda_w, by = "terms",
    permutations = how(blocks = df_pw_c$bee_id, nperm = 999), parallel = 4
  )
  n_bees_p    <- n_distinct(df_pw_c$bee_id)
  df_res_true <- n_bees_p - 2L
  within_ss   <- sum(Y_within^2)
  an_w_raw    <- as.data.frame(an_w) %>% rownames_to_column("term_raw")
  ss_vec      <- an_w_raw$Variance * (nrow(df_pw_c) - 1)
  ms_resid_w  <- ss_vec[an_w_raw$term_raw == "Residual"] / df_res_true

  perm_rows[[paste0("within_bee_", sc)]] <- an_w_raw %>%
    mutate(
      term = case_when(
        term_raw == "side_c"      ~ "side",
        term_raw == "side_x_orig" ~ "origin:side",
        TRUE                      ~ term_raw
      ),
      Df_exact = if_else(term == "Residual", df_res_true, as.integer(Df)),
      SS_exact = Variance * (nrow(df_pw_c) - 1),
      R2_exact = SS_exact / within_ss,
      F_exact  = if_else(term == "Residual", NA_real_, (SS_exact / Df_exact) / ms_resid_w)
    ) %>%
    transmute(
      analysis = "paired_wings_within_bee",
      scaling  = sc,
      strata   = "blocks = bee_id (bee-centered)",
      n_units  = n_bees_p,
      term     = term,
      Df       = Df_exact,
      SumOfSqs = SS_exact,
      R2       = R2_exact,
      F_stat   = F_exact,
      p_value  = `Pr(>F)`
    )
}

res_all <- bind_rows(perm_rows)
out_path <- file.path(BASE_DIR, "results", "results_permanova_stratified.csv")
write_csv(res_all, out_path)
print(res_all, n = 40)
cat("Saved:", out_path, "\n")
