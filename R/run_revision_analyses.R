#!/usr/bin/env Rscript
# ==============================================================================
# BJLS-8336 Major Revision — Complete Reproducible Statistical Pipeline
# "Phenotypic plasticity and developmental stability of the Apis mellifera wing
#  across contrasting thermal environments"
#
# Usage:
#   Rscript R/run_revision_analyses.R
# (Can be run from the repo root or from inside R/.)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(tibble)
  library(lme4)
  library(car)
  library(vegan)
  library(permute)
  library(MASS)
  library(rrcov)
})

# Avoid MASS::select masking dplyr::select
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
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

cat("Base directory:   ", BASE_DIR, "\n")
cat("Data path:        ", DATA_PATH, "\n")
cat("Results directory:", RESULTS_DIR, "\n\n")

# ── Constants & Helpers ────────────────────────────────────────────────────────
VEIN_COLS   <- c("nerv01", "nerv02", "nerv03", "nerv04", "nerv05")
ALL_TRAITS  <- c(VEIN_COLS, "hamuli")
TRAIT_NAMES <- c(
  nerv01 = "vein 1",
  nerv02 = "vein 2",
  nerv03 = "vein 3",
  nerv04 = "vein 4",
  nerv05 = "vein 5",
  hamuli = "hamuli"
)
ORIGIN_LABELS <- c(
  Chile          = "Coyhaique",
  Ribeirao_Preto = "Ribeirão Preto"
)

scale_pop <- function(x) {
  x   <- as.matrix(x)
  mu  <- colMeans(x)
  sdp <- sqrt(colMeans(sweep(x, 2, mu, "-")^2))
  sweep(sweep(x, 2, mu, "-"), 2, sdp, "/")
}

save_csv <- function(df, filename) {
  out <- file.path(RESULTS_DIR, filename)
  write_csv(df, out)
  cat(sprintf("  [SAVED] %s (%d rows x %d cols)\n", filename, nrow(df), ncol(df)))
}

# ── 0. Load and Standardize Data ───────────────────────────────────────────────
cat("=== 0. Loading and preparing data ===\n")
df_raw <- read_csv(
  DATA_PATH,
  na = c("", "NA", "--"),
  show_col_types = FALSE
) %>%
  mutate(
    origin       = factor(origin, levels = c("Chile", "Ribeirao_Preto")),
    origin_label = unname(ORIGIN_LABELS[as.character(origin)]),
    side         = factor(side, levels = c("right", "left")),
    pair_id      = factor(str_pad(as.character(pair_id), width = 2, pad = "0")),
    colony_code  = str_replace(colony_label, "^CH", "COY") %>%
                     str_replace("^RP", "RPR"),
    bee_id       = factor(paste(colony_label, amost, sep = "_"))
  )

# Complete wing records across all 5 veins
df_complete <- df_raw %>% drop_na(all_of(VEIN_COLS))

# Identify workers with BOTH right and left complete wings
paired_bee_ids <- df_complete %>%
  count(bee_id) %>%
  filter(n == 2) %>%
  pull(bee_id)

df_paired_wings <- df_complete %>%
  filter(bee_id %in% paired_bee_ids) %>%
  mutate(bee_id = droplevels(bee_id))

# Bee-level wide table (one row per complete paired bee, n = 2,038)
df_paired_wide <- df_paired_wings %>%
  select(bee_id, pair_id, origin, origin_label, colony_label, colony_code,
         amost, side, all_of(VEIN_COLS)) %>%
  pivot_wider(
    names_from  = side,
    values_from = all_of(VEIN_COLS),
    names_sep   = "__"
  )

# Bee-level mean across R and L wings (n = 2,038)
df_bee_mean <- df_paired_wings %>%
  group_by(bee_id, pair_id, origin, origin_label, colony_label, colony_code, amost) %>%
  summarise(across(all_of(VEIN_COLS), mean), .groups = "drop")

# Bee-level signed asymmetry D = R - L (n = 2,038)
df_bee_diff <- df_paired_wide %>%
  transmute(
    bee_id, pair_id, origin, origin_label, colony_label, colony_code, amost,
    nerv01 = nerv01__right - nerv01__left,
    nerv02 = nerv02__right - nerv02__left,
    nerv03 = nerv03__right - nerv03__left,
    nerv04 = nerv04__right - nerv04__left,
    nerv05 = nerv05__right - nerv05__left
  )

# Right-wing complete records (n = 2,046)
df_right <- df_complete %>% filter(side == "right")

# Hamuli paired workers
df_hamuli_complete <- df_raw %>% drop_na(hamuli)
paired_hamuli_ids <- df_hamuli_complete %>%
  count(bee_id) %>%
  filter(n == 2) %>%
  pull(bee_id)
df_hamuli_paired_wide <- df_hamuli_complete %>%
  filter(bee_id %in% paired_hamuli_ids) %>%
  select(bee_id, pair_id, origin, origin_label, colony_label, colony_code,
         amost, side, hamuli) %>%
  pivot_wider(names_from = side, values_from = hamuli, names_prefix = "hamuli__")

# ==============================================================================
# 1. EXACT SAMPLE SIZE AUDIT
# ==============================================================================
cat("\n=== 1. Exact Sample Size Audit ===\n")

c_by_os <- df_complete %>% count(origin_label, side)
u_by_o  <- df_complete %>% distinct(bee_id, origin_label) %>% count(origin_label)
p_by_o  <- df_bee_mean %>% count(origin_label)
h_by_o  <- df_hamuli_paired_wide %>% count(origin_label)

sample_sizes_summary <- tibble(
  category = c(
    "Total wing records (raw)",
    "Unique workers (raw)",
    "Complete 5-vein wing records (total)",
    "Complete 5-vein wing records — Coyhaique right",
    "Complete 5-vein wing records — Coyhaique left",
    "Complete 5-vein wing records — Ribeirão Preto right",
    "Complete 5-vein wing records — Ribeirão Preto left",
    "Unique workers with >=1 complete wing (total)",
    "Unique workers with >=1 complete wing — Coyhaique",
    "Unique workers with >=1 complete wing — Ribeirão Preto",
    "Paired workers with BOTH complete wings (total)",
    "Paired workers with BOTH complete wings — Coyhaique",
    "Paired workers with BOTH complete wings — Ribeirão Preto",
    "Paired complete wing records (2 x paired workers)",
    "Complete hamuli wing records (total)",
    "Paired workers with BOTH hamuli counts (total)",
    "Paired workers with BOTH hamuli counts — Coyhaique",
    "Paired workers with BOTH hamuli counts — Ribeirão Preto"
  ),
  n = c(
    nrow(df_raw),
    n_distinct(df_raw$bee_id),
    nrow(df_complete),
    c_by_os$n[c_by_os$origin_label == "Coyhaique" & c_by_os$side == "right"],
    c_by_os$n[c_by_os$origin_label == "Coyhaique" & c_by_os$side == "left"],
    c_by_os$n[c_by_os$origin_label == "Ribeirão Preto" & c_by_os$side == "right"],
    c_by_os$n[c_by_os$origin_label == "Ribeirão Preto" & c_by_os$side == "left"],
    n_distinct(df_complete$bee_id),
    u_by_o$n[u_by_o$origin_label == "Coyhaique"],
    u_by_o$n[u_by_o$origin_label == "Ribeirão Preto"],
    nrow(df_bee_mean),
    p_by_o$n[p_by_o$origin_label == "Coyhaique"],
    p_by_o$n[p_by_o$origin_label == "Ribeirão Preto"],
    nrow(df_paired_wings),
    nrow(df_hamuli_complete),
    nrow(df_hamuli_paired_wide),
    h_by_o$n[h_by_o$origin_label == "Coyhaique"],
    h_by_o$n[h_by_o$origin_label == "Ribeirão Preto"]
  )
)

sample_sizes_by_colony <- df_raw %>%
  group_by(colony_code, colony_label, pair_id, origin_label) %>%
  summarise(
    n_wings_raw    = n(),
    n_workers_raw  = n_distinct(bee_id),
    .groups = "drop"
  ) %>%
  left_join(
    df_complete %>%
      group_by(colony_code) %>%
      summarise(
        n_right_complete = sum(side == "right"),
        n_left_complete  = sum(side == "left"),
        n_workers_ge1_complete = n_distinct(bee_id),
        .groups = "drop"
      ),
    by = "colony_code"
  ) %>%
  left_join(
    df_bee_mean %>% count(colony_code, name = "n_paired_complete_veins"),
    by = "colony_code"
  ) %>%
  left_join(
    df_hamuli_paired_wide %>% count(colony_code, name = "n_paired_hamuli"),
    by = "colony_code"
  ) %>%
  arrange(colony_code)

save_csv(sample_sizes_summary, "results_sample_sizes.csv")
save_csv(sample_sizes_by_colony, "results_sample_sizes_by_colony.csv")

# ==============================================================================
# 2. CORRECTED LINEAR MIXED-EFFECTS MODELS (LMMs) & FORMAL GxE LRTs
# ==============================================================================
cat("\n=== 2. Nested Linear Mixed-Effects Models & Formal GxE LRTs ===\n")

lme_nested_rows <- list()
lme_anova_rows  <- list()
gxe_lrt_rows    <- list()

for (tr in VEIN_COLS) {
  tr_label <- unname(TRAIT_NAMES[tr])

  # 2a. Primary nested LMM: trait ~ origin * side + (1 | pair_id) + (1 | pair_id:bee_id)
  fmla_m0 <- as.formula(paste(tr, "~ origin * side + (1 | pair_id) + (1 | pair_id:bee_id)"))
  fit_reml <- lmer(fmla_m0, data = df_complete, REML = TRUE)
  fit_ml   <- lmer(fmla_m0, data = df_complete, REML = FALSE)

  cf <- summary(fit_reml)$coefficients
  vc <- as.data.frame(VarCorr(fit_reml))
  var_bee   <- vc$vcov[vc$grp == "pair_id:bee_id"]
  var_pair  <- vc$vcov[vc$grp == "pair_id"]
  var_resid <- vc$vcov[vc$grp == "Residual"]
  var_total <- var_bee + var_pair + var_resid

  ests   <- cf[, "Estimate"]
  ses    <- cf[, "Std. Error"]
  t_vals <- cf[, "t value"]
  p_wald <- 2 * pnorm(-abs(t_vals))

  lme_nested_rows[[tr]] <- tibble(
    trait               = tr_label,
    raw_col             = tr,
    term                = rownames(cf),
    estimate            = as.numeric(ests),
    std_err             = as.numeric(ses),
    t_value             = as.numeric(t_vals),
    p_value_wald        = as.numeric(p_wald),
    AIC_REML            = AIC(fit_reml),
    BIC_REML            = BIC(fit_reml),
    AIC_ML              = AIC(fit_ml),
    BIC_ML              = BIC(fit_ml),
    var_pair            = var_pair,
    var_bee             = var_bee,
    var_resid           = var_resid,
    ICC_pair            = var_pair / var_total,
    ICC_bee_within_pair = var_bee / var_total,
    ICC_bee_total       = (var_pair + var_bee) / var_total,
    n_obs               = nobs(fit_reml),
    n_bees              = n_distinct(df_complete$bee_id),
    n_pairs             = n_distinct(df_complete$pair_id),
    is_singular         = lme4::isSingular(fit_reml)
  )

  # 2b. Type-III Omnibus Wald Chi-square ANOVA (under sum-to-zero contrasts)
  old_c <- options(contrasts = c("contr.sum", "contr.poly"))
  fit_sum <- lmer(fmla_m0, data = df_complete, REML = TRUE)
  an3 <- car::Anova(fit_sum, type = "III", test.statistic = "Chisq")
  options(old_c)

  an3_df <- as.data.frame(an3) %>%
    rownames_to_column("term") %>%
    filter(term != "(Intercept)") %>%
    transmute(
      trait    = tr_label,
      raw_col  = tr,
      term     = term,
      Chisq    = Chisq,
      df       = Df,
      p_value  = `Pr(>Chisq)`,
      AIC_REML = AIC(fit_reml),
      BIC_REML = BIC(fit_reml)
    )
  lme_anova_rows[[tr]] <- an3_df

  # 2c. Formal GxE Random-Slope LRTs (3 datasets)
  # Dataset 1: Full nested wings
  fmla_m1_full <- as.formula(paste(tr, "~ origin * side + (1 + origin | pair_id) + (1 | pair_id:bee_id)"))
  m0_full <- fit_ml
  m1_full <- lmer(fmla_m1_full, data = df_complete, REML = FALSE)
  lrt_full <- anova(m0_full, m1_full)
  m1_full_reml <- lmer(fmla_m1_full, data = df_complete, REML = TRUE)
  vc1_full <- as.data.frame(VarCorr(m1_full_reml))
  cf1_full <- summary(m1_full_reml)$coefficients

  gxe_lrt_rows[[paste0(tr, "_full")]] <- tibble(
    dataset          = "full_wings_nested",
    trait            = tr_label,
    raw_col          = tr,
    n_obs            = nrow(df_complete),
    n_bees           = n_distinct(df_complete$bee_id),
    logLik_m0        = as.numeric(logLik(m0_full)),
    logLik_m1        = as.numeric(logLik(m1_full)),
    AIC_m0           = AIC(m0_full),
    AIC_m1           = AIC(m1_full),
    BIC_m0           = BIC(m0_full),
    BIC_m1           = BIC(m1_full),
    LRT_chisq        = lrt_full$Chisq[2],
    df               = lrt_full$Df[2],
    p_value          = lrt_full$`Pr(>Chisq)`[2],
    isSingular_m0    = lme4::isSingular(m0_full),
    isSingular_m1    = lme4::isSingular(m1_full),
    var_pair_int_m1  = vc1_full$vcov[vc1_full$grp == "pair_id" & vc1_full$var1 == "(Intercept)" & is.na(vc1_full$var2)],
    var_pair_slope_m1= vc1_full$vcov[vc1_full$grp == "pair_id" & vc1_full$var1 == "originRibeirao_Preto" & is.na(vc1_full$var2)],
    cor_int_slope_m1 = vc1_full$sdcor[vc1_full$grp == "pair_id" & !is.na(vc1_full$var2)],
    var_bee_m1       = vc1_full$vcov[vc1_full$grp == "pair_id:bee_id"],
    var_resid_m1     = vc1_full$vcov[vc1_full$grp == "Residual"],
    origin_est_m1    = cf1_full["originRibeirao_Preto", "Estimate"],
    origin_se_m1     = cf1_full["originRibeirao_Preto", "Std. Error"],
    origin_t_m1      = cf1_full["originRibeirao_Preto", "t value"],
    origin_p_wald_m1 = 2 * pnorm(-abs(cf1_full["originRibeirao_Preto", "t value"]))
  )

  # Dataset 2: Bee-level mean (n = 2,038 paired bees)
  fmla_bm0 <- as.formula(paste(tr, "~ origin + (1 | pair_id)"))
  fmla_bm1 <- as.formula(paste(tr, "~ origin + (1 + origin | pair_id)"))
  m0_bm <- lmer(fmla_bm0, data = df_bee_mean, REML = FALSE)
  m1_bm <- lmer(fmla_bm1, data = df_bee_mean, REML = FALSE)
  lrt_bm <- anova(m0_bm, m1_bm)
  m1_bm_reml <- lmer(fmla_bm1, data = df_bee_mean, REML = TRUE)
  vc1_bm <- as.data.frame(VarCorr(m1_bm_reml))
  cf1_bm <- summary(m1_bm_reml)$coefficients

  gxe_lrt_rows[[paste0(tr, "_bee_mean")]] <- tibble(
    dataset          = "bee_mean",
    trait            = tr_label,
    raw_col          = tr,
    n_obs            = nrow(df_bee_mean),
    n_bees           = nrow(df_bee_mean),
    logLik_m0        = as.numeric(logLik(m0_bm)),
    logLik_m1        = as.numeric(logLik(m1_bm)),
    AIC_m0           = AIC(m0_bm),
    AIC_m1           = AIC(m1_bm),
    BIC_m0           = BIC(m0_bm),
    BIC_m1           = BIC(m1_bm),
    LRT_chisq        = lrt_bm$Chisq[2],
    df               = lrt_bm$Df[2],
    p_value          = lrt_bm$`Pr(>Chisq)`[2],
    isSingular_m0    = lme4::isSingular(m0_bm),
    isSingular_m1    = lme4::isSingular(m1_bm),
    var_pair_int_m1  = vc1_bm$vcov[vc1_bm$grp == "pair_id" & vc1_bm$var1 == "(Intercept)" & is.na(vc1_bm$var2)],
    var_pair_slope_m1= vc1_bm$vcov[vc1_bm$grp == "pair_id" & vc1_bm$var1 == "originRibeirao_Preto" & is.na(vc1_bm$var2)],
    cor_int_slope_m1 = vc1_bm$sdcor[vc1_bm$grp == "pair_id" & !is.na(vc1_bm$var2)],
    var_bee_m1       = NA_real_,
    var_resid_m1     = vc1_bm$vcov[vc1_bm$grp == "Residual"],
    origin_est_m1    = cf1_bm["originRibeirao_Preto", "Estimate"],
    origin_se_m1     = cf1_bm["originRibeirao_Preto", "Std. Error"],
    origin_t_m1      = cf1_bm["originRibeirao_Preto", "t value"],
    origin_p_wald_m1 = 2 * pnorm(-abs(cf1_bm["originRibeirao_Preto", "t value"]))
  )

  # Dataset 3: Right-wing only (n = 2,046)
  m0_rw <- lmer(fmla_bm0, data = df_right, REML = FALSE)
  m1_rw <- lmer(fmla_bm1, data = df_right, REML = FALSE)
  lrt_rw <- anova(m0_rw, m1_rw)
  m1_rw_reml <- lmer(fmla_bm1, data = df_right, REML = TRUE)
  vc1_rw <- as.data.frame(VarCorr(m1_rw_reml))
  cf1_rw <- summary(m1_rw_reml)$coefficients

  gxe_lrt_rows[[paste0(tr, "_right")]] <- tibble(
    dataset          = "right_wing",
    trait            = tr_label,
    raw_col          = tr,
    n_obs            = nrow(df_right),
    n_bees           = nrow(df_right),
    logLik_m0        = as.numeric(logLik(m0_rw)),
    logLik_m1        = as.numeric(logLik(m1_rw)),
    AIC_m0           = AIC(m0_rw),
    AIC_m1           = AIC(m1_rw),
    BIC_m0           = BIC(m0_rw),
    BIC_m1           = BIC(m1_rw),
    LRT_chisq        = lrt_rw$Chisq[2],
    df               = lrt_rw$Df[2],
    p_value          = lrt_rw$`Pr(>Chisq)`[2],
    isSingular_m0    = lme4::isSingular(m0_rw),
    isSingular_m1    = lme4::isSingular(m1_rw),
    var_pair_int_m1  = vc1_rw$vcov[vc1_rw$grp == "pair_id" & vc1_rw$var1 == "(Intercept)" & is.na(vc1_rw$var2)],
    var_pair_slope_m1= vc1_rw$vcov[vc1_rw$grp == "pair_id" & vc1_rw$var1 == "originRibeirao_Preto" & is.na(vc1_rw$var2)],
    cor_int_slope_m1 = vc1_rw$sdcor[vc1_rw$grp == "pair_id" & !is.na(vc1_rw$var2)],
    var_bee_m1       = NA_real_,
    var_resid_m1     = vc1_rw$vcov[vc1_rw$grp == "Residual"],
    origin_est_m1    = cf1_rw["originRibeirao_Preto", "Estimate"],
    origin_se_m1     = cf1_rw["originRibeirao_Preto", "Std. Error"],
    origin_t_m1      = cf1_rw["originRibeirao_Preto", "t value"],
    origin_p_wald_m1 = 2 * pnorm(-abs(cf1_rw["originRibeirao_Preto", "t value"]))
  )
}

results_lme_nested <- bind_rows(lme_nested_rows)
results_lme_anova  <- bind_rows(lme_anova_rows)
results_gxe_lrt    <- bind_rows(gxe_lrt_rows)

save_csv(results_lme_nested, "results_lme_nested.csv")
save_csv(results_lme_anova,  "results_lme_anova.csv")
save_csv(results_gxe_lrt,    "results_gxe_lrt.csv")

# ==============================================================================
# 3. CORRECTED STRATIFIED PERMANOVA
# ==============================================================================
cat("\n=== 3. Corrected Stratified PERMANOVA (parallel = 4) ===\n")

extract_adonis <- function(res, analysis_name, scaling_type, strata_desc, n_units) {
  as.data.frame(res) %>%
    rownames_to_column("term") %>%
    transmute(
      analysis   = analysis_name,
      scaling    = scaling_type,
      strata     = strata_desc,
      n_units    = n_units,
      term       = term,
      Df         = Df,
      SumOfSqs   = SumOfSqs,
      R2         = R2,
      F_stat     = F,
      p_value    = `Pr(>F)`
    )
}

perm_rows <- list()

for (sc in c("standardized", "raw")) {
  cat(sprintf("  Running stratified PERMANOVA (%s)...\n", sc))

  # 3a. Between-individual origin effect on bee-level mean (n = 2,038), blocks = pair_id
  Y_mean <- as.matrix(df_bee_mean[VEIN_COLS])
  if (sc == "standardized") Y_mean <- scale(Y_mean)
  set.seed(42)
  p_mean <- adonis2(
    Y_mean ~ origin,
    data         = df_bee_mean,
    method       = "euclidean",
    permutations = how(blocks = df_bee_mean$pair_id, nperm = 999),
    parallel     = 4
  )
  perm_rows[[paste0("bee_mean_", sc)]] <- extract_adonis(
    p_mean, "bee_mean_origin", sc, "blocks = pair_id", nrow(df_bee_mean)
  )

  # 3b. Sensitivity: Right-wing only origin effect (n = 2,046), blocks = pair_id
  Y_rw <- as.matrix(df_right[VEIN_COLS])
  if (sc == "standardized") Y_rw <- scale(Y_rw)
  set.seed(42)
  p_rw <- adonis2(
    Y_rw ~ origin,
    data         = df_right,
    method       = "euclidean",
    permutations = how(blocks = df_right$pair_id, nperm = 999),
    parallel     = 4
  )
  perm_rows[[paste0("right_wing_", sc)]] <- extract_adonis(
    p_rw, "right_wing_origin", sc, "blocks = pair_id", nrow(df_right)
  )

  # 3c. Multivariate signed asymmetry D = R - L ~ origin (n = 2,038), blocks = pair_id
  # Directly tests multivariate origin x side without pseudoreplication!
  Y_D <- as.matrix(df_bee_diff[VEIN_COLS])
  if (sc == "standardized") Y_D <- scale(Y_D)
  set.seed(42)
  p_D <- adonis2(
    Y_D ~ origin,
    data         = df_bee_diff,
    method       = "euclidean",
    permutations = how(blocks = df_bee_diff$pair_id, nperm = 999),
    parallel     = 4
  )
  perm_rows[[paste0("asymmetry_D_", sc)]] <- extract_adonis(
    p_D, "bee_asymmetry_D_origin", sc, "blocks = pair_id", nrow(df_bee_diff)
  )

  # 3d. Within-bee paired wings: Y_wings ~ side + origin:side (n = 4,076 wings, 2,038 bees)
  # Permutations restricted within bee_id.
  # Subtracting each bee's mean (Y_within = Y_w - bee_mean) is algebraically
  # identical to Condition(bee_id) for Euclidean distance, avoids a 2,038-col
  # dense conditioning matrix, and runs in ~11s. We use exact within-bee
  # residual df = n_bees - 2 = 2,036 (permutation p-values are invariant to df).
  Y_w <- as.matrix(df_paired_wings[VEIN_COLS])
  if (sc == "standardized") Y_w <- scale(Y_w)
  Y_w_df <- as_tibble(Y_w) %>%
    mutate(bee_id = df_paired_wings$bee_id) %>%
    group_by(bee_id) %>%
    mutate(across(all_of(VEIN_COLS), ~ .x - mean(.x))) %>%
    ungroup()
  Y_within <- as.matrix(Y_w_df[VEIN_COLS])

  df_pw_c <- df_paired_wings %>%
    mutate(
      side_c      = if_else(side == "right", 0.5, -0.5),
      orig_c      = if_else(origin == "Ribeirao_Preto", 0.5, -0.5),
      side_x_orig = side_c * orig_c
    )

  set.seed(42)
  rda_within <- rda(Y_within ~ side_c + side_x_orig, data = df_pw_c)
  an_within  <- anova.cca(
    rda_within,
    by           = "terms",
    permutations = how(blocks = df_pw_c$bee_id, nperm = 999),
    parallel     = 4
  )
  n_bees_p   <- n_distinct(df_pw_c$bee_id)
  df_res_true <- n_bees_p - 2L
  within_ss  <- sum(Y_within^2)
  an_w_raw   <- as.data.frame(an_within) %>% rownames_to_column("term_raw")
  ss_vec     <- an_w_raw$Variance * (nrow(df_pw_c) - 1)
  ss_resid_w <- ss_vec[an_w_raw$term_raw == "Residual"]
  ms_resid_w <- ss_resid_w / df_res_true

  an_w_df <- an_w_raw %>%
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
  perm_rows[[paste0("within_bee_", sc)]] <- an_w_df
}

results_permanova_stratified <- bind_rows(perm_rows)
save_csv(results_permanova_stratified, "results_permanova_stratified.csv")

# ==============================================================================
# 4. BEE-LEVEL MULTIVARIATE TESTS (MANOVA, MARDIA, PCA, ROBUST PCA, LDA)
# ==============================================================================
cat("\n=== 4. Bee-Level MANOVA, Follow-up ANOVAs, Mardia, PCA, Robust PCA, LDA ===\n")

# Helper to extract all 4 MANOVA test statistics from car::Manova or manova()
extract_manova_stats <- function(lm_fit, model_label, n_units, include_intercept = FALSE) {
  stats_list <- c("Pillai", "Wilks", "Hotelling-Lawley", "Roy")
  out <- list()
  for (st in stats_list) {
    if (include_intercept) {
      # One-sample intercept test: Y ~ 1
      # Use summary.manova on lm(Y ~ 1) via Hotelling's T^2 / Pillai exact formula
      Y <- lm_fit$model[[1]]
      n <- nrow(Y)
      p <- ncol(Y)
      ybar <- colMeans(Y)
      S <- cov(Y)
      T2 <- as.numeric(n * t(ybar) %*% solve(S) %*% ybar)
      F_val <- T2 * (n - p) / (p * (n - 1))
      df1 <- p
      df2 <- n - p
      p_val <- pf(F_val, df1, df2, lower.tail = FALSE)
      # Exact mappings for 1-df hypothesis:
      # Hotelling-Lawley = Roy = T2 / (n - 1)
      hl <- T2 / (n - 1)
      val <- switch(st,
        "Pillai"           = hl / (1 + hl),
        "Wilks"            = 1 / (1 + hl),
        "Hotelling-Lawley" = hl,
        "Roy"              = hl
      )
      out[[st]] <- tibble(
        model     = model_label,
        n_units   = n_units,
        term      = "(Intercept) [Multivariate DA: R-L != 0]",
        statistic = st,
        value     = val,
        F_stat    = F_val,
        num_df    = df1,
        den_df    = df2,
        p_value   = p_val
      )
    } else {
      m_res <- car::Manova(lm_fit, type = "III", test.statistic = st)
      s_res <- summary(m_res, multivariate = TRUE)
      tab   <- s_res$multivariate.tests$origin
      # Extract from stats::summary.manova on same lm_fit (1 predictor -> Type II = Type III)
      sm <- summary(manova(lm_fit), test = st)$stats
      out[[st]] <- tibble(
        model     = model_label,
        n_units   = n_units,
        term      = "origin",
        statistic = st,
        value     = sm["origin", st],
        F_stat    = sm["origin", "approx F"],
        num_df    = sm["origin", "num Df"],
        den_df    = sm["origin", "den Df"],
        p_value   = sm["origin", "Pr(>F)"]
      )
    }
  }
  bind_rows(out)
}

Y_mean_mat <- as.matrix(df_bee_mean[VEIN_COLS])
Y_diff_mat <- as.matrix(df_bee_diff[VEIN_COLS])
Y_rw_mat   <- as.matrix(df_right[VEIN_COLS])

fit_manova_mean <- lm(Y_mean_mat ~ origin, data = df_bee_mean)
fit_manova_da   <- lm(Y_diff_mat ~ 1,      data = df_bee_diff)
fit_manova_int  <- lm(Y_diff_mat ~ origin, data = df_bee_diff)
fit_manova_rw   <- lm(Y_rw_mat   ~ origin, data = df_right)

results_manova_bee <- bind_rows(
  extract_manova_stats(fit_manova_mean, "bee_mean_origin",        nrow(df_bee_mean), FALSE),
  extract_manova_stats(fit_manova_da,   "bee_asymmetry_DA_zero",  nrow(df_bee_diff), TRUE),
  extract_manova_stats(fit_manova_int,  "bee_asymmetry_origin",   nrow(df_bee_diff), FALSE),
  extract_manova_stats(fit_manova_rw,   "right_wing_origin",      nrow(df_right),    FALSE)
)
save_csv(results_manova_bee, "results_manova_bee.csv")

# Follow-up univariate ANOVAs (Type II) for bee_mean ~ origin and D ~ origin, plus DA one-sample F
followup_rows <- list()
for (tr in VEIN_COLS) {
  tr_label <- unname(TRAIT_NAMES[tr])

  # 1) bee_mean ~ origin
  fm1 <- lm(as.formula(paste(tr, "~ origin")), data = df_bee_mean)
  a1  <- as.data.frame(car::Anova(fm1, type = "II"))
  ss_e1 <- a1["Residuals", "Sum Sq"]; df_e1 <- a1["Residuals", "Df"]
  ss_o1 <- a1["origin", "Sum Sq"];    df_o1 <- a1["origin", "Df"]
  followup_rows[[paste0(tr, "_mean")]] <- tibble(
    model    = "bee_mean_origin",
    trait    = tr_label,
    raw_col  = tr,
    Source   = "origin",
    SS       = ss_o1,
    DF       = df_o1,
    DF_resid = df_e1,
    MS       = ss_o1 / df_o1,
    F_stat   = a1["origin", "F value"],
    p_value  = a1["origin", "Pr(>F)"],
    eta2_p   = ss_o1 / (ss_o1 + ss_e1)
  )

  # 2) D ~ 1 (overall directional asymmetry)
  tt_da <- t.test(df_bee_diff[[tr]], mu = 0)
  F_da  <- as.numeric(tt_da$statistic)^2
  df_e2 <- as.numeric(tt_da$parameter)
  followup_rows[[paste0(tr, "_da")]] <- tibble(
    model    = "bee_asymmetry_DA_zero",
    trait    = tr_label,
    raw_col  = tr,
    Source   = "Intercept (R-L != 0)",
    SS       = nrow(df_bee_diff) * mean(df_bee_diff[[tr]])^2,
    DF       = 1,
    DF_resid = df_e2,
    MS       = nrow(df_bee_diff) * mean(df_bee_diff[[tr]])^2,
    F_stat   = F_da,
    p_value  = tt_da$p.value,
    eta2_p   = F_da / (F_da + df_e2)
  )

  # 3) D ~ origin (origin x side interaction)
  fm3 <- lm(as.formula(paste(tr, "~ origin")), data = df_bee_diff)
  a3  <- as.data.frame(car::Anova(fm3, type = "II"))
  ss_e3 <- a3["Residuals", "Sum Sq"]; df_e3 <- a3["Residuals", "Df"]
  ss_o3 <- a3["origin", "Sum Sq"];    df_o3 <- a3["origin", "Df"]
  followup_rows[[paste0(tr, "_int")]] <- tibble(
    model    = "bee_asymmetry_origin",
    trait    = tr_label,
    raw_col  = tr,
    Source   = "origin (origin x side)",
    SS       = ss_o3,
    DF       = df_o3,
    DF_resid = df_e3,
    MS       = ss_o3 / df_o3,
    F_stat   = a3["origin", "F value"],
    p_value  = a3["origin", "Pr(>F)"],
    eta2_p   = ss_o3 / (ss_o3 + ss_e3)
  )
}
results_manova_followup <- bind_rows(followup_rows)
save_csv(results_manova_followup, "results_manova_followup.csv")

# Mardia's Multivariate Normality Test
run_mardia <- function(X, label) {
  X <- as.matrix(X)
  n <- nrow(X); p <- ncol(X)
  Xc <- sweep(X, 2, colMeans(X), "-")
  S_inv <- solve(cov(X))
  D_mat <- Xc %*% S_inv %*% t(Xc)
  b1p <- mean(D_mat^3)
  stat_skew <- n * b1p / 6
  df_skew <- p * (p + 1) * (p + 2) / 6
  p_skew <- 1 - pchisq(stat_skew, df = df_skew)
  b2p <- mean(diag(D_mat)^2)
  stat_kurt <- (b2p - p * (p + 2)) / sqrt(8 * p * (p + 2) / n)
  p_kurt <- 2 * (1 - pnorm(abs(stat_kurt)))
  tibble(
    dataset   = label,
    n_obs     = n,
    p_dim     = p,
    test      = c("Mardia_skewness", "Mardia_kurtosis"),
    b_stat    = c(b1p, b2p),
    test_stat = c(stat_skew, stat_kurt),
    df        = c(df_skew, NA_real_),
    p_value   = c(p_skew, p_kurt),
    normal    = c(p_skew >= 0.05, p_kurt >= 0.05)
  )
}

results_mardia <- bind_rows(
  run_mardia(df_complete[VEIN_COLS], "all_complete_wings"),
  run_mardia(df_bee_mean[VEIN_COLS], "bee_level_means"),
  run_mardia(df_bee_diff[VEIN_COLS], "bee_level_signed_asymmetry")
)
save_csv(results_mardia, "results_mardia.csv")

# PCA (both all complete wings and bee-level means)
run_pca <- function(X, label) {
  Xs <- scale_pop(as.matrix(X))
  fit <- prcomp(Xs, center = FALSE, scale. = FALSE)
  flip <- sign(fit$rotation[cbind(apply(abs(fit$rotation), 2, which.max), seq_len(ncol(fit$rotation)))])
  fit$rotation <- sweep(fit$rotation, 2, flip, "*")
  var_exp <- fit$sdev^2 / sum(fit$sdev^2) * 100
  var_df <- tibble(
    dataset = label,
    n_obs   = nrow(Xs),
    PC      = paste0("PC", seq_along(var_exp)),
    eigenvalue      = fit$sdev^2,
    variance_pct    = var_exp,
    cumulative_pct  = cumsum(var_exp)
  )
  load_df <- as.data.frame(fit$rotation) %>%
    rownames_to_column("raw_col") %>%
    mutate(
      dataset = label,
      trait   = unname(TRAIT_NAMES[raw_col])
    ) %>%
    select(dataset, trait, raw_col, starts_with("PC"))
  list(var = var_df, load = load_df)
}

pca_all  <- run_pca(df_complete[VEIN_COLS], "all_complete_wings")
pca_mean <- run_pca(df_bee_mean[VEIN_COLS], "bee_level_means")

save_csv(bind_rows(pca_all$var,  pca_mean$var),  "results_pca_variance.csv")
save_csv(bind_rows(pca_all$load, pca_mean$load), "results_pca_loadings.csv")

# Robust PCA (MCD via rrcov::CovMcd)
run_robust_pca <- function(X, label) {
  set.seed(42)
  Xs <- scale_pop(as.matrix(X))
  mcd <- rrcov::CovMcd(Xs)
  rcov <- getCov(mcd)
  rmean <- getCenter(mcd)
  eig <- eigen(rcov)
  ve <- eig$values / sum(eig$values) * 100
  mahal <- mahalanobis(Xs, center = rmean, cov = rcov)
  cutoff <- qchisq(0.975, df = ncol(Xs))
  n_out <- sum(mahal > cutoff)
  tibble(
    dataset        = label,
    n_obs          = nrow(Xs),
    RPC1_pct       = ve[1],
    RPC2_pct       = ve[2],
    RPC3_pct       = ve[3],
    RPC4_pct       = ve[4],
    RPC5_pct       = ve[5],
    chisq_cutoff   = cutoff,
    n_outliers     = n_out,
    pct_outliers   = 100 * n_out / nrow(Xs)
  )
}

results_robust_pca <- bind_rows(
  run_robust_pca(df_complete[VEIN_COLS], "all_complete_wings"),
  run_robust_pca(df_bee_mean[VEIN_COLS], "bee_level_means")
)
save_csv(results_robust_pca, "results_robust_pca.csv")

# Linear Discriminant Analysis (LOO-CV)
run_lda_loo <- function(X, y, scenario_label) {
  fit <- MASS::lda(x = as.matrix(X), grouping = y, CV = TRUE)
  acc <- mean(fit$class == y)
  cm  <- table(Actual = y, Predicted = fit$class)
  lvls <- levels(factor(y))
  tibble(
    scenario        = scenario_label,
    n_obs           = length(y),
    class_1         = lvls[1],
    class_2         = lvls[2],
    n_class_1       = sum(y == lvls[1]),
    n_class_2       = sum(y == lvls[2]),
    loo_accuracy    = acc,
    loo_accuracy_pct= 100 * acc,
    c1_correct      = cm[lvls[1], lvls[1]],
    c1_misclass     = cm[lvls[1], lvls[2]],
    c2_correct      = cm[lvls[2], lvls[2]],
    c2_misclass     = cm[lvls[2], lvls[1]],
    recall_class_1  = cm[lvls[1], lvls[1]] / sum(y == lvls[1]),
    recall_class_2  = cm[lvls[2], lvls[2]] / sum(y == lvls[2])
  )
}

df_coy_w <- df_complete %>% filter(origin == "Chile")
df_rpr_w <- df_complete %>% filter(origin == "Ribeirao_Preto")

results_lda <- bind_rows(
  run_lda_loo(df_right[VEIN_COLS],    df_right$origin,    "origin_right_wing"),
  run_lda_loo(df_bee_mean[VEIN_COLS], df_bee_mean$origin, "origin_bee_mean"),
  run_lda_loo(df_coy_w[VEIN_COLS],    df_coy_w$side,      "side_within_Coyhaique"),
  run_lda_loo(df_rpr_w[VEIN_COLS],    df_rpr_w$side,      "side_within_Ribeirao_Preto")
)
save_csv(results_lda, "results_lda.csv")

# ==============================================================================
# 5. PROPER SEPARATION OF DIRECTIONAL ASYMMETRY (DA) vs FLUCTUATING ASYMMETRY (FA)
# ==============================================================================
cat("\n=== 5. Directional Asymmetry (DA) vs DA-Corrected Fluctuating Asymmetry (FA) ===\n")

# Build unified paired long table for all 5 veins (from df_paired_wide, n=2038) + hamuli (n=2063)
paired_veins_long <- df_paired_wide %>%
  pivot_longer(
    cols      = matches("^nerv0[1-5]__"),
    names_to  = c("raw_col", "side"),
    names_sep = "__",
    values_to = "val"
  ) %>%
  pivot_wider(names_from = side, values_from = val)

paired_hamuli_long <- df_hamuli_paired_wide %>%
  transmute(
    bee_id, pair_id, origin, origin_label, colony_label, colony_code, amost,
    raw_col = "hamuli",
    right   = hamuli__right,
    left    = hamuli__left
  )

df_paired_all_traits <- bind_rows(paired_veins_long, paired_hamuli_long) %>%
  mutate(
    trait   = unname(TRAIT_NAMES[raw_col]),
    diff_RL = right - left,
    raw_abs = abs(diff_RL)
  ) %>%
  group_by(colony_code, raw_col) %>%
  mutate(
    colony_mean_DA = mean(diff_RL),
    d_corr         = diff_RL - colony_mean_DA,
    FA_corr        = abs(d_corr)
  ) %>%
  ungroup()

# 5a. Colony-level Directional Asymmetry (DA) tests
da_rows <- df_paired_all_traits %>%
  group_by(colony_code, pair_id, origin, origin_label, trait, raw_col) %>%
  summarise(
    n_pairs        = n(),
    mean_R         = mean(right),
    sd_R           = sd(right),
    mean_L         = mean(left),
    sd_L           = sd(left),
    mean_diff_RL   = mean(diff_RL),
    median_diff_RL = median(diff_RL),
    sd_diff_RL     = sd(diff_RL),
    t_stat         = as.numeric(t.test(right, left, paired = TRUE)$statistic),
    t_pvalue       = t.test(right, left, paired = TRUE)$p.value,
    wilcox_stat    = as.numeric(suppressWarnings(wilcox.test(right, left, paired = TRUE, exact = FALSE))$statistic),
    wilcox_pvalue  = suppressWarnings(wilcox.test(right, left, paired = TRUE, exact = FALSE))$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    adj_family = if_else(raw_col == "hamuli", "hamuli_24_colonies", "veins_120_tests")
  ) %>%
  group_by(adj_family) %>%
  mutate(
    t_pvalue_bonf      = p.adjust(t_pvalue, method = "bonferroni"),
    t_pvalue_holm      = p.adjust(t_pvalue, method = "holm"),
    t_pvalue_bh        = p.adjust(t_pvalue, method = "BH"),
    wilcox_pvalue_bonf = p.adjust(wilcox_pvalue, method = "bonferroni"),
    wilcox_pvalue_holm = p.adjust(wilcox_pvalue, method = "holm"),
    wilcox_pvalue_bh   = p.adjust(wilcox_pvalue, method = "BH")
  ) %>%
  ungroup() %>%
  arrange(match(raw_col, ALL_TRAITS), colony_code)

save_csv(da_rows, "results_da_colony.csv")

# 5b. Colony-level DA-corrected FA summary
fa_colony <- df_paired_all_traits %>%
  group_by(colony_code, pair_id, origin, origin_label, trait, raw_col) %>%
  summarise(
    n_pairs         = n(),
    mean_DA         = mean(diff_RL),
    abs_mean_DA     = abs(mean(diff_RL)),
    mean_raw_abs    = mean(raw_abs),
    mean_FA_corr    = mean(FA_corr),
    sd_diff_RL      = sd(diff_RL),
    var_diff_RL     = var(diff_RL),
    FA_to_raw_ratio = mean(FA_corr) / mean(raw_abs),
    .groups = "drop"
  ) %>%
  arrange(match(raw_col, ALL_TRAITS), colony_code)

save_csv(fa_colony, "results_fa_corrected_colony.csv")

# 5c. Individual-level LMMs for DA-corrected FA, raw |R-L|, and signed DA
fa_lmm_rows <- list()
for (tr in ALL_TRAITS) {
  tr_label <- unname(TRAIT_NAMES[tr])
  d_tr <- df_paired_all_traits %>%
    filter(raw_col == tr) %>%
    mutate(
      sqrt_FA_corr = sqrt(FA_corr),
      log_FA_corr  = log(FA_corr + 1e-6)
    )

  metrics <- c(
    "FA_corr"      = "FA_corr",
    "sqrt_FA_corr" = "sqrt_FA_corr",
    "log_FA_corr"  = "log_FA_corr",
    "raw_abs_diff" = "raw_abs",
    "signed_DA"    = "diff_RL"
  )

  for (m_name in names(metrics)) {
    col_y <- metrics[[m_name]]
    fit <- lmer(as.formula(paste(col_y, "~ origin + (1 | pair_id)")),
                data = d_tr, REML = TRUE)
    cf <- summary(fit)$coefficients
    est <- cf["originRibeirao_Preto", "Estimate"]
    se  <- cf["originRibeirao_Preto", "Std. Error"]
    tv  <- cf["originRibeirao_Preto", "t value"]
    pv  <- 2 * pnorm(-abs(tv))

    coy_m <- mean(d_tr[[col_y]][d_tr$origin == "Chile"])
    rpr_m <- mean(d_tr[[col_y]][d_tr$origin == "Ribeirao_Preto"])

    fa_lmm_rows[[paste0(tr, "_", m_name)]] <- tibble(
      metric              = m_name,
      trait               = tr_label,
      raw_col             = tr,
      n_bees              = nrow(d_tr),
      coy_mean            = coy_m,
      rpr_mean            = rpr_m,
      estimate_RPR_vs_COY = est,
      std_err             = se,
      t_value             = tv,
      p_value_wald        = pv,
      pct_change_RPR_vs_COY = if (abs(coy_m) > 1e-9) 100 * (rpr_m - coy_m) / abs(coy_m) else NA_real_,
      is_singular         = lme4::isSingular(fit)
    )
  }
}
results_fa_lmm <- bind_rows(fa_lmm_rows)
save_csv(results_fa_lmm, "results_fa_lmm.csv")

# 5d. Colony-level paired tests across the 12 matched colony pairs
fa_paired_rows <- list()
for (tr in ALL_TRAITS) {
  tr_label <- unname(TRAIT_NAMES[tr])
  d_c <- fa_colony %>% filter(raw_col == tr)

  for (m_col in c("sd_diff_RL", "mean_FA_corr", "mean_raw_abs", "abs_mean_DA")) {
    d_w <- d_c %>%
      select(pair_id, origin, val = all_of(m_col)) %>%
      pivot_wider(names_from = origin, values_from = val)

    coy_v <- d_w$Chile
    rpr_v <- d_w$Ribeirao_Preto
    tt <- t.test(rpr_v, coy_v, paired = TRUE)
    wt <- suppressWarnings(wilcox.test(rpr_v, coy_v, paired = TRUE, exact = FALSE))

    fa_paired_rows[[paste0(tr, "_", m_col)]] <- tibble(
      metric                 = m_col,
      trait                  = tr_label,
      raw_col                = tr,
      n_colony_pairs         = nrow(d_w),
      mean_COY               = mean(coy_v),
      mean_RPR               = mean(rpr_v),
      mean_diff_RPR_minus_COY= mean(rpr_v - coy_v),
      pct_change_RPR_vs_COY  = 100 * (mean(rpr_v) - mean(coy_v)) / mean(coy_v),
      t_stat                 = as.numeric(tt$statistic),
      t_pvalue               = tt$p.value,
      wilcox_stat            = as.numeric(wt$statistic),
      wilcox_pvalue          = wt$p.value,
      n_pairs_RPR_greater    = sum(rpr_v > coy_v)
    )
  }
}
results_fa_paired_colonies <- bind_rows(fa_paired_rows)
save_csv(results_fa_paired_colonies, "results_fa_paired_colonies.csv")

# ==============================================================================
# 6. GxE CORRELATIONS & BOXPLOT SUMMARY
# ==============================================================================
cat("\n=== 6. GxE Correlations & Boxplot Summaries ===\n")

compute_gxe_corr <- function(dat, dataset_label) {
  rn_w <- dat %>%
    group_by(pair_id, origin) %>%
    summarise(across(all_of(VEIN_COLS), mean), .groups = "drop") %>%
    pivot_wider(
      id_cols     = pair_id,
      names_from  = origin,
      values_from = all_of(VEIN_COLS),
      names_glue  = "{.value}__{origin}"
    )

  bind_rows(lapply(VEIN_COLS, function(tr) {
    ch <- rn_w[[paste0(tr, "__Chile")]]
    rp <- rn_w[[paste0(tr, "__Ribeirao_Preto")]]
    rp_test <- cor.test(ch, rp, method = "pearson")
    rs_test <- suppressWarnings(cor.test(ch, rp, method = "spearman", exact = FALSE))
    tibble(
      dataset      = dataset_label,
      trait        = unname(TRAIT_NAMES[tr]),
      raw_col      = tr,
      n_pairs      = length(ch),
      pearson_r    = as.numeric(rp_test$estimate),
      pearson_p    = rp_test$p.value,
      spearman_rho = as.numeric(rs_test$estimate),
      spearman_p   = rs_test$p.value
    )
  }))
}

results_gxe_correlations <- bind_rows(
  compute_gxe_corr(df_right,    "right_wing"),
  compute_gxe_corr(df_bee_mean, "bee_mean")
)
save_csv(results_gxe_correlations, "results_gxe_correlations.csv")

summarise_box <- function(dat, dataset_label) {
  dat %>%
    pivot_longer(all_of(VEIN_COLS), names_to = "raw_col", values_to = "value") %>%
    mutate(trait = unname(TRAIT_NAMES[raw_col])) %>%
    group_by(colony_code, pair_id, origin_label, trait, raw_col) %>%
    summarise(
      dataset = dataset_label,
      n       = n(),
      mean    = mean(value),
      sd      = sd(value),
      median  = median(value),
      iqr     = IQR(value),
      min     = min(value),
      max     = max(value),
      .groups = "drop"
    )
}

results_boxplot_summary <- bind_rows(
  summarise_box(df_right,    "right_wing"),
  summarise_box(df_bee_mean, "bee_mean")
)
save_csv(results_boxplot_summary, "results_boxplot_summary.csv")

# ==============================================================================
# 7. CLEAN SUPPLEMENTARY TABLES S1, S2, S3, S4
# ==============================================================================
cat("\n=== 7. Clean Supplementary Tables S1, S2, S3, S4 ===\n")

# Table S1: Mean ± SD (and n) per colony x side for all 5 veins + hamuli
table_S1_clean <- df_raw %>%
  pivot_longer(all_of(ALL_TRAITS), names_to = "raw_col", values_to = "value") %>%
  drop_na(value) %>%
  mutate(trait = unname(TRAIT_NAMES[raw_col])) %>%
  group_by(colony_code, pair_id, origin_label, side, trait, raw_col) %>%
  summarise(
    n    = n(),
    mean = mean(value),
    sd   = sd(value),
    .groups = "drop"
  ) %>%
  arrange(match(raw_col, ALL_TRAITS), colony_code, side)

save_csv(table_S1_clean, "table_S1_clean.csv")

# Table S2: Paired t-test (R vs L) per colony x trait (veins + hamuli) with raw & Holm p
table_S2_clean <- da_rows %>%
  select(
    colony_code, pair_id, origin_label, trait, raw_col, adj_family,
    n_pairs, mean_R, sd_R, mean_L, sd_L, mean_diff_RL, sd_diff_RL,
    t_stat, p_raw = t_pvalue, p_holm = t_pvalue_holm, p_bh = t_pvalue_bh
  )
save_csv(table_S2_clean, "table_S2_clean.csv")

# Table S3: Paired Wilcoxon signed-rank test (R vs L) per colony x trait with raw & Holm p
table_S3_clean <- da_rows %>%
  select(
    colony_code, pair_id, origin_label, trait, raw_col, adj_family,
    n_pairs, mean_diff_RL, median_diff_RL, sd_diff_RL,
    wilcox_V = wilcox_stat, p_raw = wilcox_pvalue,
    p_holm = wilcox_pvalue_holm, p_bh = wilcox_pvalue_bh
  )
save_csv(table_S3_clean, "table_S3_clean.csv")

# Table S4: Colony-level DA-corrected FA
table_S4_FA_clean <- fa_colony %>%
  select(
    colony_code, pair_id, origin_label, trait, raw_col,
    n_pairs, mean_DA, abs_mean_DA, mean_raw_abs, mean_FA_corr,
    sd_diff_RL, var_diff_RL, FA_to_raw_ratio
  )
save_csv(table_S4_FA_clean, "table_S4_FA_clean.csv")

cat("\n=== ALL REVISION ANALYSES COMPLETED SUCCESSFULLY ===\n")
