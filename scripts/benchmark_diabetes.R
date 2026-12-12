# ==============================================================================
# Full Reproducible Pipeline: Classifying Diagnosed Diabetes in the
# U.S. Virgin Islands vs. Puerto Rico (CDC BRFSS 2023 Single-Cycle Comparison)
# ==============================================================================

options(na.print = "NA")
options(survey.lonely.psu = "adjust")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(ggplot2)
  library(scales)
  library(survey)
  library(brms)
  library(ranger)
  library(xgboost)
  library(mgcv)
  library(tibble)
})

# ------------------------------------------------------------------------------
# 0. Paths & Configuration
# ------------------------------------------------------------------------------
WORK_DIR <- "C:/Users/900130126/Videos/OFFICE WORK/OWEN NEW PUBLICATIONS/BRFSS_USVI_PR_Diabetes"
OUT_DIR  <- file.path(WORK_DIR, "brfss_2023_usvi_pr_outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setwd(WORK_DIR)

IN_RDS <- file.path(WORK_DIR, "brfss_2021_2023_2025_usvi_pr_diabetes_harmonized.rds")
brfss_raw <- readRDS(IN_RDS)

TARGET_YEAR  <- 2023L
N_REPEATS_CV <- 10L
N_FOLDS_CV   <- 5L
N_CORES      <- max(1L, min(4L, parallel::detectCores(logical = TRUE) - 1L))

# Predictors: categorical age groups (18-44 yr ref), clinical awareness,
# behavioral/SES factors, and continuous BMI (no collinear bmi_cat_f; no year_f)
PRED_FACTORS <- c("age_group_f", "sex_f", "htn_f", "chol_f", "pa_f", "edu_f", "income_f")
ALL_PREDS    <- c(PRED_FACTORS, "bmi")

format_p_001 <- function(p) {
  ifelse(
    is.na(p),
    NA_character_,
    ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
}

# ------------------------------------------------------------------------------
# 1. Cohort Preparation & Survey Weight / Kish ESS Diagnostics (2023)
# ------------------------------------------------------------------------------
prepare_2023_cohort <- function(df, territory_label) {
  sub_df <- df %>%
    filter(year == TARGET_YEAR, territory == territory_label) %>%
    filter(
      !is.na(diabetes), diabetes %in% c(0L, 1L),
      !is.na(llcpwt), llcpwt > 0,
      !is.na(psu), !is.na(ststr),
      !is.na(bmi), is.finite(bmi)
    ) %>%
    filter(if_all(all_of(PRED_FACTORS), ~ !is.na(.x))) %>%
    droplevels() %>%
    mutate(
      diabetes    = as.integer(diabetes),
      w_2023      = as.numeric(llcpwt),
      psu_uid     = interaction(factor(ststr), factor(psu), drop = TRUE),
      age_group_f = stats::relevel(
        factor(as.character(age_group_f), levels = c("18-44 yr", "45-64 yr", "65+ yr")),
        ref = "18-44 yr"
      )
    )
  
  w_norm <- sub_df$w_2023 / sum(sub_df$w_2023)
  bmi_mu <- sum(w_norm * sub_df$bmi)
  bmi_sd <- sqrt(sum(w_norm * (sub_df$bmi - bmi_mu)^2))
  if (!is.finite(bmi_sd) || bmi_sd <= 0) bmi_sd <- 1
  
  sub_df %>%
    mutate(bmi_z = (bmi - bmi_mu) / bmi_sd)
}

df_usvi_23 <- prepare_2023_cohort(brfss_raw, "U.S. Virgin Islands")
df_pr_23   <- prepare_2023_cohort(brfss_raw, "Puerto Rico")

cohort_diag_23 <- bind_rows(
  df_usvi_23 %>% mutate(terr = "U.S. Virgin Islands"),
  df_pr_23   %>% mutate(terr = "Puerto Rico")
) %>%
  group_by(terr) %>%
  summarise(
    survey_year       = TARGET_YEAR,
    n_unweighted      = n(),
    n_cases_unwtd     = sum(diabetes == 1L),
    n_unique_psu      = n_distinct(psu),
    n_unique_ststr    = n_distinct(ststr),
    mean_resp_per_psu = round(n() / n_distinct(psu), 2),
    weighted_prev     = round(sum(w_2023 * diabetes) / sum(w_2023), 4),
    kish_ess          = round((sum(w_2023)^2) / sum(w_2023^2), 1),
    ess_pct_of_n      = round(100 * ((sum(w_2023)^2) / sum(w_2023^2)) / n(), 1),
    max_weight_share  = round(max(w_2023) / sum(w_2023), 4),
    .groups           = "drop"
  )

print(cohort_diag_23)
readr::write_csv(cohort_diag_23, file.path(OUT_DIR, "brfss_2023_cohort_diagnostics.csv"))

# ------------------------------------------------------------------------------
# 2. Survey-Weighted Evaluation Functions (AUC, Brier, BSS, Calibration, ROC, Deciles)
# ------------------------------------------------------------------------------
weighted_auc_23 <- function(y, p, w) {
  ok <- is.finite(y) & is.finite(p) & is.finite(w) & (w > 0)
  y <- y[ok]; p <- p[ok]; w <- w[ok]
  pos_w <- sum(w[y == 1]); neg_w <- sum(w[y == 0])
  if (pos_w <= 0 || neg_w <= 0) return(NA_real_)
  ord <- order(p, decreasing = TRUE)
  y_s <- y[ord]; p_s <- p[ord]; w_s <- w[ord]
  cuts <- sort(unique(p_s), decreasing = TRUE)
  tpr <- vapply(cuts, function(th) sum(w_s[p_s >= th & y_s == 1]) / pos_w, numeric(1))
  fpr <- vapply(cuts, function(th) sum(w_s[p_s >= th & y_s == 0]) / neg_w, numeric(1))
  fpr_f <- c(0, fpr, 1); tpr_f <- c(0, tpr, 1)
  sum(diff(fpr_f) * (head(tpr_f, -1) + tail(tpr_f, -1)) / 2)
}

roc_curve_points_23 <- function(y, p, w, terr_label, model_label) {
  ok <- is.finite(y) & is.finite(p) & is.finite(w) & (w > 0)
  y <- y[ok]; p <- p[ok]; w <- w[ok]
  pos_w <- sum(w[y == 1]); neg_w <- sum(w[y == 0])
  ord <- order(p, decreasing = TRUE)
  y_s <- y[ord]; p_s <- p[ord]; w_s <- w[ord]
  cuts <- sort(unique(p_s), decreasing = TRUE)
  tpr <- vapply(cuts, function(th) sum(w_s[p_s >= th & y_s == 1]) / pos_w, numeric(1))
  fpr <- vapply(cuts, function(th) sum(w_s[p_s >= th & y_s == 0]) / neg_w, numeric(1))
  tibble(
    territory = terr_label,
    model     = model_label,
    fpr       = c(0, fpr, 1),
    tpr       = c(0, tpr, 1)
  )
}

calibration_deciles_23 <- function(y, p, w, terr_label, model_label, n_dec = 10L) {
  p_c <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  tibble(y = y, p = p_c, w = w) %>%
    mutate(decile = dplyr::ntile(p, n_dec)) %>%
    group_by(decile) %>%
    summarise(
      territory = terr_label,
      model     = model_label,
      n_unwtd   = n(),
      mean_pred = sum(w * p) / sum(w),
      mean_obs  = sum(w * y) / sum(w),
      .groups   = "drop"
    )
}

metrics_23 <- function(y, p, w) {
  p_c   <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  prev  <- sum(w * y) / sum(w)
  brier <- sum(w * (y - p_c)^2) / sum(w)
  bss   <- 1 - (brier / (prev * (1 - prev)))
  auc   <- weighted_auc_23(y, p_c, w)
  
  lp      <- stats::qlogis(p_c)
  w_norm  <- w / mean(w)
  fit_cit <- tryCatch(stats::glm(y ~ 1 + offset(lp), weights = w_norm, family = stats::quasibinomial()), error = function(e) NULL)
  fit_cal <- tryCatch(stats::glm(y ~ lp, weights = w_norm, family = stats::quasibinomial()), error = function(e) NULL)
  
  c(
    prev      = prev,
    auc       = auc,
    brier     = brier,
    bss       = bss,
    citl      = if (!is.null(fit_cit)) unname(coef(fit_cit)[1]) else NA_real_,
    cal_int   = if (!is.null(fit_cal)) unname(coef(fit_cal)[1]) else NA_real_,
    cal_slope = if (!is.null(fit_cal)) unname(coef(fit_cal)[2]) else NA_real_
  )
}

# ------------------------------------------------------------------------------
# 3. Design Matrix & Model Fitting Helpers (GLM, Random Forest, XGBoost)
# ------------------------------------------------------------------------------
build_x_23 <- function(train_df, test_df) {
  x_tr <- list(bmi = as.numeric(train_df$bmi))
  x_te <- list(bmi = as.numeric(test_df$bmi))
  for (nm in PRED_FACTORS) {
    lvls <- levels(droplevels(factor(train_df[[nm]])))
    for (lv in lvls[-1]) {
      col_nm <- paste0(nm, "_", lv)
      x_tr[[col_nm]] <- as.numeric(as.character(train_df[[nm]]) == lv)
      x_te[[col_nm]] <- as.numeric(as.character(test_df[[nm]]) == lv)
    }
  }
  list(X_tr = do.call(cbind, x_tr), X_te = do.call(cbind, x_te))
}

fit_predict_cv_models <- function(train_df, test_df, seed = 2023L) {
  rhs_glm <- paste(c(PRED_FACTORS, "bmi"), collapse = " + ")
  fml_glm <- stats::as.formula(paste0("diabetes ~ ", rhs_glm))
  w_norm  <- train_df$w_2023 / mean(train_df$w_2023)
  
  des_tr  <- survey::svydesign(id = ~psu, strata = ~ststr, weights = ~w_2023, data = train_df, nest = TRUE)
  fit_glm <- survey::svyglm(fml_glm, design = des_tr, family = stats::quasibinomial())
  p_glm   <- as.numeric(stats::predict(fit_glm, newdata = test_df, type = "response"))
  
  set.seed(seed)
  fit_rf <- ranger::ranger(
    formula       = fml_glm,
    data          = train_df %>% mutate(diabetes = as.numeric(diabetes)),
    case.weights  = w_norm,
    num.trees     = 500,
    mtry          = 3,
    min.node.size = 30,
    probability   = FALSE,
    seed          = seed
  )
  p_rf <- as.numeric(stats::predict(fit_rf, data = test_df)$predictions)
  
  mats   <- build_x_23(train_df, test_df)
  dtrain <- xgboost::xgb.DMatrix(data = mats$X_tr, label = as.numeric(train_df$diabetes), weight = w_norm)
  dtest  <- xgboost::xgb.DMatrix(data = mats$X_te)
  
  set.seed(seed)
  fit_xgb <- xgboost::xgb.train(
    params = list(
      objective        = "binary:logistic",
      eval_metric      = "logloss",
      max_depth        = 2L,
      eta              = 0.03,
      min_child_weight = 10,
      subsample        = 0.80,
      colsample_bytree = 0.80
    ),
    data    = dtrain,
    nrounds = 100L,
    verbose = 0
  )
  p_xgb <- as.numeric(stats::predict(fit_xgb, dtest))
  
  list(
    "Survey-Weighted GLM (svyglm)"         = p_glm,
    "Weighted Random Forest (ranger)"      = p_rf,
    "Weighted Gradient Boosting (xgboost)" = p_xgb
  )
}

# ------------------------------------------------------------------------------
# 4. 10-Repeat x 5-Fold PSU-Clustered Cross-Validation (2023)
# ------------------------------------------------------------------------------
run_2023_repeated_cv <- function(df, terr_label, n_repeats = N_REPEATS_CV, n_folds = N_FOLDS_CV, base_seed = 202301L) {
  message("Running ", n_repeats, "x", n_folds, " PSU-clustered CV for ", terr_label, " (", TARGET_YEAR, ")...")
  run_records <- list()
  last_oof    <- list()
  
  for (r in seq_len(n_repeats)) {
    set.seed(base_seed + r * 100L)
    folds_tbl <- df %>%
      distinct(ststr, psu_uid) %>%
      group_by(ststr) %>%
      mutate(fold = sample(rep(seq_len(n_folds), length.out = n()))) %>%
      ungroup()
    
    df_f <- df %>% left_join(folds_tbl, by = c("ststr", "psu_uid"))
    oof_preds <- list()
    
    for (k in seq_len(n_folds)) {
      tr_k <- df_f %>% filter(fold != k)
      te_k <- df_f %>% filter(fold == k)
      res_k <- fit_predict_cv_models(tr_k, te_k, seed = base_seed + r * 10L + k)
      
      for (m_nm in names(res_k)) {
        if (is.null(oof_preds[[m_nm]])) oof_preds[[m_nm]] <- rep(NA_real_, nrow(df_f))
        oof_preds[[m_nm]][df_f$fold == k] <- res_k[[m_nm]]
      }
    }
    
    if (r == n_repeats) {
      last_oof <- list(df = df_f, preds = oof_preds)
    }
    
    for (m_nm in names(oof_preds)) {
      p_vec <- oof_preds[[m_nm]]
      m_all <- metrics_23(df_f$diabetes, p_vec, df_f$w_2023)
      
      idx_18_44 <- which(as.character(df_f$age_group_f) == "18-44 yr")
      idx_45_64 <- which(as.character(df_f$age_group_f) == "45-64 yr")
      idx_65_pl <- which(as.character(df_f$age_group_f) == "65+ yr")
      
      auc_strata <- c(
        auc_18_44   = weighted_auc_23(df_f$diabetes[idx_18_44], p_vec[idx_18_44], df_f$w_2023[idx_18_44]),
        auc_45_64   = weighted_auc_23(df_f$diabetes[idx_45_64], p_vec[idx_45_64], df_f$w_2023[idx_45_64]),
        auc_65_plus = weighted_auc_23(df_f$diabetes[idx_65_pl], p_vec[idx_65_pl], df_f$w_2023[idx_65_pl])
      )
      
      run_records[[length(run_records) + 1]] <- tibble::as_tibble_row(
        c(list(territory = terr_label, repeat_id = r, model = m_nm), as.list(c(m_all, auc_strata)))
      )
    }
  }
  
  raw_cv <- bind_rows(run_records)
  summary_cv <- raw_cv %>%
    pivot_longer(cols = -c(territory, repeat_id, model), names_to = "metric", values_to = "val") %>%
    group_by(territory, model, metric) %>%
    summarise(
      mean_est = mean(val, na.rm = TRUE),
      sd_est   = sd(val, na.rm = TRUE),
      ci_low   = quantile(val, 0.025, na.rm = TRUE),
      ci_high  = quantile(val, 0.975, na.rm = TRUE),
      .groups  = "drop"
    )
  
  list(raw = raw_cv, summary = summary_cv, last_oof = last_oof)
}

cv_usvi_23 <- run_2023_repeated_cv(df_usvi_23, "U.S. Virgin Islands", base_seed = 202301L)
cv_pr_23   <- run_2023_repeated_cv(df_pr_23,   "Puerto Rico",         base_seed = 202302L)

cv_summary_23 <- bind_rows(cv_usvi_23$summary, cv_pr_23$summary)
readr::write_csv(cv_summary_23, file.path(OUT_DIR, "brfss_2023_usvi_pr_repeated_cv_summary.csv"))

# ------------------------------------------------------------------------------
# 5. Survey-Weighted Bayesian Hierarchical GLMM (brms) on 2023 Cohort
# ------------------------------------------------------------------------------
fit_brms_2023 <- function(df, terr_label, seed = 202303L) {
  message("Fitting survey-weighted Bayesian GLMM (brms) for ", terr_label, " (", TARGET_YEAR, ")...")
  kish_ess <- (sum(df$w_2023)^2) / sum(df$w_2023^2)
  df_b <- df %>%
    mutate(w_ess = w_2023 * (kish_ess / sum(w_2023)))
  
  fml_b <- brms::bf(
    diabetes | weights(w_ess) ~ age_group_f + sex_f + htn_f + chol_f + pa_f + edu_f + income_f + bmi_z + (1 | psu_uid)
  )
  
  priors_b <- c(
    brms::prior(normal(0, 1.5), class = "b"),
    brms::prior(normal(-2.0, 1.5), class = "Intercept"),
    brms::prior(exponential(1), class = "sd")
  )
  
  fit_b <- brms::brm(
    formula = fml_b,
    data    = df_b,
    family  = brms::bernoulli(link = "logit"),
    prior   = priors_b,
    chains  = 4L,
    iter    = 2000L,
    warmup  = 1000L,
    cores   = N_CORES,
    seed    = seed,
    refresh = 0
  )
  
  epred_mat <- brms::posterior_epred(fit_b, newdata = df_b, re_formula = NULL)
  p_hat_b   <- colMeans(epred_mat)
  m_b       <- metrics_23(df_b$diabetes, p_hat_b, df_b$w_2023)
  
  list(
    fit     = fit_b,
    p_hat   = p_hat_b,
    metrics = tibble::as_tibble_row(c(list(territory = terr_label, model = "Survey-Weighted Bayesian GLMM (brms)"), as.list(m_b)))
  )
}

brms_usvi_23 <- fit_brms_2023(df_usvi_23, "U.S. Virgin Islands", seed = 202303L)
brms_pr_23   <- fit_brms_2023(df_pr_23,   "Puerto Rico",         seed = 202304L)

brms_metrics_23 <- bind_rows(brms_usvi_23$metrics, brms_pr_23$metrics)
readr::write_csv(brms_metrics_23, file.path(OUT_DIR, "brfss_2023_usvi_pr_brms_metrics.csv"))

# ------------------------------------------------------------------------------
# 6. Full-2023 Survey-Weighted Adjusted Odds Ratios (svyglm)
#    - Intercept included in exported CSV table; excluded from forest plot
#    - P-values < 0.001 formatted as "<0.001"; bordered forest plot
# ------------------------------------------------------------------------------
extract_2023_glm_ors <- function(df, terr_label) {
  des <- survey::svydesign(id = ~psu, strata = ~ststr, weights = ~w_2023, data = df, nest = TRUE)
  fml <- stats::as.formula(paste0("diabetes ~ ", paste(ALL_PREDS, collapse = " + ")))
  fit <- survey::svyglm(fml, design = des, family = stats::quasibinomial())
  sm  <- summary(fit)$coefficients
  ci  <- suppressMessages(confint(fit))
  
  p_num <- as.numeric(sm[, "Pr(>|t|)"])
  
  tibble(
    territory   = terr_label,
    term        = rownames(sm),
    log_or      = as.numeric(sm[, "Estimate"]),
    se          = as.numeric(sm[, "Std. Error"]),
    aor         = exp(as.numeric(sm[, "Estimate"])),
    ci_low      = exp(as.numeric(ci[, 1])),
    ci_high     = exp(as.numeric(ci[, 2])),
    p_value_num = p_num,
    p_value     = format_p_001(p_num)
  ) %>%
    mutate(
      label = dplyr::recode(term,
                            "(Intercept)"                    = "Intercept (Baseline Odds)",
                            "age_group_f45-64 yr"            = "Age: 45–64 yr (vs. 18–44 yr)",
                            "age_group_f65+ yr"              = "Age: 65+ yr (vs. 18–44 yr)",
                            "sex_fMale"                      = "Sex: Male (vs. Female)",
                            "htn_fYes"                       = "Hypertension: Yes (vs. No)",
                            "chol_fYes"                      = "High Cholesterol: Yes (vs. No)",
                            "pa_fInactive"                   = "Physical Activity: Inactive (vs. Active)",
                            "edu_fHigh School / GED"         = "Education: High School / GED (vs. < HS)",
                            "edu_fSome College"              = "Education: Some College (vs. < HS)",
                            "edu_fCollege Graduate"          = "Education: College Graduate (vs. < HS)",
                            "income_f$25,000–$49,999"        = "Income: $25,000–$49,999 (vs. < $25k)",
                            "income_f>= $50,000"             = "Income: >= $50,000 (vs. < $25k)",
                            "bmi"                            = "BMI (per 1 kg/m\u00b2 increase)"
      )
    )
}

ors_2023 <- bind_rows(
  extract_2023_glm_ors(df_usvi_23, "U.S. Virgin Islands"),
  extract_2023_glm_ors(df_pr_23,   "Puerto Rico")
)
readr::write_csv(ors_2023, file.path(OUT_DIR, "brfss_2023_usvi_pr_glm_odds_ratios.csv"))

p_forest_23 <- ggplot(
  ors_2023 %>% filter(term != "(Intercept)"),
  aes(x = aor, y = reorder(label, aor), color = territory)
) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "gray45") +
  geom_errorbarh(
    aes(xmin = ci_low, xmax = ci_high),
    height   = 0.22,
    position = position_dodge(width = 0.55)
  ) +
  geom_point(size = 2.4, position = position_dodge(width = 0.55)) +
  scale_x_log10(breaks = c(0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0)) +
  labs(
    title    = "Survey-Weighted Adjusted Odds Ratios for Diagnosed Diabetes: U.S. Virgin Islands vs. Puerto Rico (2023)",
    subtitle = "CDC BRFSS 2023; categorical age groups ('18-44 yr' reference); no collinear BMI category",
    x        = "Adjusted Odds Ratio (aOR, log10 scale, 95% CI)",
    y        = NULL,
    color    = "Territory"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title         = element_text(face = "bold", size = 12.5),
    plot.subtitle      = element_text(size = 10, color = "gray25"),
    legend.position    = "bottom",
    legend.direction   = "horizontal",
    panel.border       = element_rect(color = "#334155", fill = NA, linewidth = 0.8),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank()
  )

ggsave(
  file.path(OUT_DIR, "fig_2023_usvi_pr_glm_odds_ratios_forest.png"),
  p_forest_23,
  width  = 11.5,
  height = 5.8,
  dpi    = 300
)

# ------------------------------------------------------------------------------
# 7. Survey-Weighted SHAP Importance, Signed SHAP & BMI Dependence (2023 XGBoost)
# ------------------------------------------------------------------------------
compute_2023_shap <- function(df, terr_label, seed = 202305L) {
  w_norm <- df$w_2023 / mean(df$w_2023)
  mats   <- build_x_23(df, df)
  dmat   <- xgboost::xgb.DMatrix(data = mats$X_tr, label = df$diabetes, weight = w_norm)
  
  set.seed(seed)
  fit_xgb <- xgboost::xgb.train(
    params = list(
      objective        = "binary:logistic",
      eval_metric      = "logloss",
      max_depth        = 2L,
      eta              = 0.03,
      min_child_weight = 10,
      subsample        = 0.80,
      colsample_bytree = 0.80
    ),
    data    = dmat,
    nrounds = 100L,
    verbose = 0
  )
  
  shap_mat <- stats::predict(fit_xgb, dmat, predcontrib = TRUE)
  shap_df  <- as.data.frame(shap_mat)
  shap_df$BIAS <- NULL
  
  group_map <- list(
    "Age Group"                 = grep("^age_group_f", colnames(shap_df), value = TRUE),
    "Sex"                       = grep("^sex_f", colnames(shap_df), value = TRUE),
    "Hypertension Status"       = grep("^htn_f", colnames(shap_df), value = TRUE),
    "High Cholesterol"          = grep("^chol_f", colnames(shap_df), value = TRUE),
    "Leisure Physical Activity" = grep("^pa_f", colnames(shap_df), value = TRUE),
    "Educational Attainment"    = grep("^edu_f", colnames(shap_df), value = TRUE),
    "Household Income Tier"     = grep("^income_f", colnames(shap_df), value = TRUE),
    "BMI (kg/m\u00b2)"          = "bmi"
  )
  
  w_vec <- df$w_2023 / sum(df$w_2023)
  imp_tbl <- purrr::imap_dfr(group_map, function(cols, grp_nm) {
    cols_ok  <- intersect(cols, colnames(shap_df))
    grp_shap <- rowSums(as.matrix(shap_df[, cols_ok, drop = FALSE]))
    tibble(
      territory        = terr_label,
      feature          = grp_nm,
      mean_abs_shap    = sum(w_vec * abs(grp_shap)),
      mean_signed_shap = sum(w_vec * grp_shap)
    )
  }) %>%
    mutate(rel_importance_pct = 100 * mean_abs_shap / sum(mean_abs_shap)) %>%
    arrange(desc(mean_abs_shap))
  
  dep_tbl <- df %>%
    transmute(
      territory   = terr_label,
      w_2023      = w_2023,
      age_group_f = age_group_f,
      bmi         = bmi,
      shap_bmi    = as.numeric(shap_df$bmi)
    )
  
  list(importance = imp_tbl, dependence = dep_tbl)
}

shap_usvi_23 <- compute_2023_shap(df_usvi_23, "U.S. Virgin Islands", seed = 202305L)
shap_pr_23   <- compute_2023_shap(df_pr_23,   "Puerto Rico",         seed = 202306L)

shap_imp_23 <- bind_rows(shap_usvi_23$importance, shap_pr_23$importance) %>%
  group_by(territory) %>%
  arrange(mean_abs_shap, .by_group = TRUE) %>%
  mutate(
    feature_ordered = factor(
      paste0(territory, "___", feature),
      levels = paste0(territory, "___", feature)
    ),
    bar_label    = sprintf("%.4f (%.1f%%)", mean_abs_shap, rel_importance_pct),
    signed_label = sprintf("%+.4f", mean_signed_shap),
    dir_flag     = ifelse(mean_signed_shap >= 0, "Positive (+)", "Negative (-)")
  ) %>%
  ungroup()

shap_dep_23 <- bind_rows(shap_usvi_23$dependence, shap_pr_23$dependence)

readr::write_csv(
  shap_imp_23 %>% select(territory, feature, mean_abs_shap, mean_signed_shap, rel_importance_pct),
  file.path(OUT_DIR, "brfss_2023_usvi_pr_shap_importance.csv")
)
readr::write_csv(shap_dep_23, file.path(OUT_DIR, "brfss_2023_usvi_pr_shap_bmi_dependence.csv"))

max_shap_x <- max(shap_imp_23$mean_abs_shap, na.rm = TRUE)

p_shap_imp_23 <- ggplot(shap_imp_23, aes(x = mean_abs_shap, y = feature_ordered, fill = territory)) +
  geom_col(width = 0.72, show.legend = FALSE) +
  geom_text(
    aes(label = bar_label),
    hjust    = -0.06,
    size     = 3.1,
    fontface = "bold",
    color    = "gray15"
  ) +
  facet_wrap(~ territory, scales = "free_y") +
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  scale_x_continuous(
    limits = c(0, max_shap_x * 1.32),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_fill_manual(values = c("Puerto Rico" = "#F8766D", "U.S. Virgin Islands" = "#00BFC4")) +
  labs(
    title    = "Survey-Weighted Absolute SHAP Feature Importance: U.S. Virgin Islands vs. Puerto Rico (2023)",
    subtitle = "Categorical age groups ('18-44 yr' reference); intercept excluded; ordered descending per territory",
    x        = "Survey-Weighted Mean |SHAP| (Log-Odds)",
    y        = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title         = element_text(face = "bold", size = 12.5),
    plot.subtitle      = element_text(size = 10, color = "gray25"),
    strip.text         = element_text(face = "bold", size = 11),
    panel.border       = element_rect(color = "#334155", fill = NA, linewidth = 0.8),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank()
  )

ggsave(file.path(OUT_DIR, "fig_2023_usvi_pr_shap_importance.png"), p_shap_imp_23, width = 11.2, height = 5.4, dpi = 300)

x_lim_signed <- max(abs(shap_imp_23$mean_signed_shap), na.rm = TRUE) * 1.35

p_shap_signed_23 <- ggplot(
  shap_imp_23,
  aes(x = mean_signed_shap, y = feature_ordered, fill = dir_flag)
) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray35", linewidth = 0.7) +
  geom_col(width = 0.72) +
  geom_text(
    aes(
      label = signed_label,
      hjust = ifelse(mean_signed_shap >= 0, -0.08, 1.08)
    ),
    size     = 3.1,
    fontface = "bold",
    color    = "gray15"
  ) +
  facet_wrap(~ territory, scales = "free_y") +
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  scale_x_continuous(limits = c(-x_lim_signed, x_lim_signed)) +
  scale_fill_manual(
    values = c("Positive (+)" = "#B45309", "Negative (-)" = "#0F766E"),
    name   = "Mean Signed SHAP"
  ) +
  labs(
    title    = "Survey-Weighted Signed SHAP Attribution: U.S. Virgin Islands vs. Puerto Rico (2023)",
    subtitle = "Weighted Gradient Boosting (xgboost); ordered by absolute importance within territory; intercept excluded",
    x        = "Survey-Weighted Mean Signed SHAP (Log-Odds)",
    y        = NULL
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title         = element_text(face = "bold", size = 12.5),
    plot.subtitle      = element_text(size = 10, color = "gray25"),
    strip.text         = element_text(face = "bold", size = 11),
    legend.position    = "bottom",
    panel.border       = element_rect(color = "#334155", fill = NA, linewidth = 0.8),
    panel.grid.minor   = element_blank(),
    panel.grid.major.y = element_blank()
  )

ggsave(file.path(OUT_DIR, "fig_2023_usvi_pr_shap_signed.png"), p_shap_signed_23, width = 11.2, height = 5.4, dpi = 300)

p_shap_bmi_23 <- ggplot(shap_dep_23, aes(x = bmi, y = shap_bmi, color = age_group_f, weight = w_2023)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray45") +
  geom_point(alpha = 0.25, size = 1.1) +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 5), se = FALSE, linewidth = 1.1) +
  facet_wrap(~ territory, scales = "free_y") +
  labs(
    title    = "BMI SHAP Dependence Stratified by Age Group (CDC BRFSS 2023)",
    subtitle = "Survey-weighted GAM smooths across BMI by age group ('18-44 yr' reference)",
    x        = "Body Mass Index (BMI, kg/m\u00b2)",
    y        = "BMI SHAP Value (Log-Odds)",
    color    = "Age Group"
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave(file.path(OUT_DIR, "fig_2023_usvi_pr_shap_bmi_dependence.png"), p_shap_bmi_23, width = 11.2, height = 5.4, dpi = 300)

# ------------------------------------------------------------------------------
# 8. ROC Curves (with In-Panel AUC Box) & Decile Calibration (All 4 Models)
# ------------------------------------------------------------------------------
build_oof_curves <- function(oof_obj, terr_label, brms_p_hat) {
  model_display_order <- c(
    "Survey-Weighted GLM (svyglm)",
    "Survey-Weighted Bayesian GLMM (brms)",
    "Weighted Random Forest (ranger)",
    "Weighted Gradient Boosting (xgboost)"
  )
  
  df_f  <- oof_obj$df
  preds <- oof_obj$preds
  preds[["Survey-Weighted Bayesian GLMM (brms)"]] <- as.numeric(brms_p_hat)
  
  roc_list <- lapply(model_display_order, function(m_nm) {
    roc_curve_points_23(df_f$diabetes, preds[[m_nm]], df_f$w_2023, terr_label, m_nm)
  })
  
  auc_box_df <- purrr::map_dfr(model_display_order, function(m_nm) {
    tibble(
      territory = terr_label,
      model     = m_nm,
      auc_val   = weighted_auc_23(df_f$diabetes, preds[[m_nm]], df_f$w_2023)
    )
  })
  
  cal_list <- lapply(model_display_order, function(m_nm) {
    calibration_deciles_23(df_f$diabetes, preds[[m_nm]], df_f$w_2023, terr_label, m_nm)
  })
  
  list(roc = bind_rows(roc_list), auc_box = auc_box_df, cal = bind_rows(cal_list))
}

model_display_order <- c(
  "Survey-Weighted GLM (svyglm)",
  "Survey-Weighted Bayesian GLMM (brms)",
  "Weighted Random Forest (ranger)",
  "Weighted Gradient Boosting (xgboost)"
)

c_usvi_23 <- build_oof_curves(cv_usvi_23$last_oof, "U.S. Virgin Islands", brms_p_hat = brms_usvi_23$p_hat)
c_pr_23   <- build_oof_curves(cv_pr_23$last_oof,   "Puerto Rico",         brms_p_hat = brms_pr_23$p_hat)

roc_all_23 <- bind_rows(c_usvi_23$roc, c_pr_23$roc) %>%
  mutate(model = factor(model, levels = model_display_order))

cal_all_23 <- bind_rows(c_usvi_23$cal, c_pr_23$cal) %>%
  mutate(model = factor(model, levels = model_display_order))

readr::write_csv(cal_all_23, file.path(OUT_DIR, "brfss_2023_usvi_pr_calibration_deciles.csv"))

auc_boxes_23 <- bind_rows(c_usvi_23$auc_box, c_pr_23$auc_box) %>%
  mutate(model = factor(model, levels = model_display_order)) %>%
  arrange(territory, model) %>%
  group_by(territory) %>%
  summarise(
    box_label = paste(sprintf("%s: AUC = %.4f", model, auc_val), collapse = "\n"),
    x_pos     = 0.98,
    y_pos     = 0.05,
    .groups   = "drop"
  )

p_roc_23 <- ggplot(roc_all_23, aes(x = fpr, y = tpr, color = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray45") +
  geom_line(linewidth = 1.0) +
  geom_label(
    data          = auc_boxes_23,
    aes(x = x_pos, y = y_pos, label = box_label),
    inherit.aes   = FALSE,
    hjust         = 1,
    vjust         = 0,
    size          = 3.0,
    lineheight    = 1.15,
    fill          = alpha("white", 0.92),
    color         = "gray15",
    label.size    = 0.35,
    label.padding = unit(0.45, "lines")
  ) +
  facet_wrap(~ territory) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(
    title    = "Survey-Weighted ROC Curves for Diagnosed Diabetes: U.S. Virgin Islands vs. Puerto Rico (2023)",
    subtitle = "CDC BRFSS 2023; categorical age groups ('18-44 yr' reference); PSU-clustered out-of-fold predictions",
    x        = "1 - Specificity (Weighted FPR)",
    y        = "Sensitivity (Weighted TPR)",
    color    = "Model"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 12.5),
    plot.subtitle    = element_text(size = 10, color = "gray25"),
    strip.text       = element_text(face = "bold", size = 11),
    legend.position  = "bottom",
    panel.border     = element_rect(color = "#334155", fill = NA, linewidth = 0.8),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(OUT_DIR, "fig_2023_usvi_pr_roc_curves.png"), p_roc_23, width = 11.2, height = 5.4, dpi = 300)

p_cal_23 <- ggplot(cal_all_23, aes(x = mean_pred, y = mean_obs, color = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray45") +
  geom_line(linewidth = 0.95) +
  geom_point(size = 2.0) +
  facet_wrap(~ territory, scales = "free") +
  labs(
    title    = "Survey-Weighted Decile Calibration Curves: U.S. Virgin Islands vs. Puerto Rico (2023)",
    subtitle = "CDC BRFSS 2023; mean predicted diabetes probability vs. survey-weighted observed prevalence",
    x        = "Mean Predicted Probability",
    y        = "Survey-Weighted Observed Prevalence",
    color    = "Model"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title       = element_text(face = "bold", size = 12.5),
    plot.subtitle    = element_text(size = 10, color = "gray25"),
    strip.text       = element_text(face = "bold", size = 11),
    legend.position  = "bottom",
    panel.border     = element_rect(color = "#334155", fill = NA, linewidth = 0.8),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(OUT_DIR, "fig_2023_usvi_pr_calibration_curves.png"), p_cal_23, width = 11.2, height = 5.4, dpi = 300)

message("All 2023 comparison tables and figures saved to: ", OUT_DIR)

# ==============================================================================
# STROBE Participant Flow & Sequential Missing-Data Exclusion Counter (2023)
# ==============================================================================
suppressPackageStartupMessages({
  library(haven)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(tibble)
})

WORK_DIR <- "C:/Users/900130126/Videos/OFFICE WORK/OWEN NEW PUBLICATIONS/BRFSS_USVI_PR_Diabetes/brfss_xpt_cache"
OUT_DIR  <- file.path(WORK_DIR, "brfss_2023_usvi_pr_outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setwd(WORK_DIR)

# Point to raw 2023 CDC BRFSS XPT file (or raw 2023 RDS before complete-case filtering)
RAW_2023_PATH <- file.path(WORK_DIR, "LLCP2023.XPT")

raw_2023 <- if (grepl("\\.xpt$", RAW_2023_PATH, ignore.case = TRUE)) {
  haven::read_xpt(RAW_2023_PATH)
} else {
  readRDS(RAW_2023_PATH)
}

names(raw_2023) <- toupper(names(raw_2023))

# Filter to USVI (_STATE == 78) and Puerto Rico (_STATE == 72)
terr_raw <- raw_2023 %>%
  filter(`_STATE` %in% c(72, 78)) %>%
  mutate(
    territory = ifelse(`_STATE` == 78, "U.S. Virgin Islands", "Puerto Rico"),
    # Standardize raw BRFSS variables into valid vs. missing/refused flags
    valid_weight = !is.na(`_LLCPWT`) & `_LLCPWT` > 0 & !is.na(`_PSU`) & !is.na(`_STSTR`),
    valid_diab   = DIABETE4 %in% c(1, 2, 3, 4),
    valid_age    = `_AGE_G` %in% 1:6,
    valid_sex    = SEXVAR %in% c(1, 2),
    valid_htn    = `_RFHYPE6` %in% c(1, 2),
    valid_chol   = `_RFCHOL3` %in% c(1, 2),
    valid_pa     = `_TOTINDA` %in% c(1, 2),
    valid_edu    = `_EDUCAG` %in% 1:4,
    valid_income = `_INCOMG1` %in% 1:7,
    valid_bmi    = !is.na(`_BMI5`) & `_BMI5` > 0 & `_BMI5` < 9999
  )

# Compute sequential exclusion waterfall per territory
compute_strobe_steps <- function(df, terr_name) {
  d0 <- df %>% filter(territory == terr_name)
  n0 <- nrow(d0)
  
  d1 <- d0 %>% filter(valid_weight)
  d2 <- d1 %>% filter(valid_diab)
  d3 <- d2 %>% filter(valid_bmi)
  d4 <- d3 %>% filter(valid_htn & valid_chol)
  d5 <- d4 %>% filter(valid_age & valid_sex & valid_pa & valid_edu)
  d6 <- d5 %>% filter(valid_income)
  
  tibble::tribble(
    ~step_order, ~territory, ~stage,                                                ~n_remaining, ~n_excluded,
    1L,          terr_name,  "Total 2023 BRFSS respondents in territory",           n0,           0L,
    2L,          terr_name,  "Valid survey weight & design variables",              nrow(d1),     n0 - nrow(d1),
    3L,          terr_name,  "Known diabetes status (DIABETE4 = 1–4)",              nrow(d2),     nrow(d1) - nrow(d2),
    4L,          terr_name,  "Valid continuous BMI (_BMI5)",                        nrow(d3),     nrow(d2) - nrow(d3),
    5L,          terr_name,  "Known hypertension & cholesterol status",             nrow(d4),     nrow(d3) - nrow(d4),
    6L,          terr_name,  "Complete age, sex, physical activity & education",    nrow(d5),     nrow(d4) - nrow(d5),
    7L,          terr_name,  "Complete household income (Final analytic cohort)",   nrow(d6),     nrow(d5) - nrow(d6)
  )
}

strobe_tbl <- bind_rows(
  compute_strobe_steps(terr_raw, "U.S. Virgin Islands"),
  compute_strobe_steps(terr_raw, "Puerto Rico")
)

print(strobe_tbl)
readr::write_csv(strobe_tbl, file.path(OUT_DIR, "brfss_2023_strobe_exclusion_counts.csv"))

# Also export item-level (marginal) missingness counts for every variable
item_missing_tbl <- terr_raw %>%
  group_by(territory) %>%
  summarise(
    total_raw         = n(),
    miss_weight_design = sum(!valid_weight),
    miss_diabetes     = sum(!valid_diab),
    miss_bmi          = sum(!valid_bmi),
    miss_hypertension = sum(!valid_htn),
    miss_cholesterol  = sum(!valid_chol),
    miss_age          = sum(!valid_age),
    miss_sex          = sum(!valid_sex),
    miss_pa           = sum(!valid_pa),
    miss_education    = sum(!valid_edu),
    miss_income       = sum(!valid_income),
    .groups           = "drop"
  )

print(item_missing_tbl)
readr::write_csv(item_missing_tbl, file.path(OUT_DIR, "brfss_2023_item_missingness_summary.csv"))

# ------------------------------------------------------------------------------
# 2. Publication-Ready STROBE Flow Diagram (Side-by-Side USVI & Puerto Rico)
# ------------------------------------------------------------------------------
plot_df <- strobe_tbl %>%
  mutate(
    x_center = ifelse(territory == "U.S. Virgin Islands", 2.0, 6.2),
    y_center = 8.0 - step_order * 1.05,
    main_lbl = sprintf("%s\n(n = %s)", stage, format(n_remaining, big.mark = ",")),
    excl_lbl = ifelse(n_excluded > 0, sprintf("Excluded:\nn = %s", format(n_excluded, big.mark = ",")), NA_character_)
  )

main_boxes <- plot_df %>%
  transmute(
    territory, step_order,
    xmin = x_center - 1.15, xmax = x_center + 1.15,
    ymin = y_center - 0.34, ymax = y_center + 0.34,
    x_mid = x_center, y_mid = y_center,
    label = main_lbl,
    is_final = (step_order == 7L)
  )

excl_boxes <- plot_df %>%
  filter(step_order > 1L) %>%
  transmute(
    territory, step_order,
    xmin = x_center + 1.35, xmax = x_center + 2.45,
    ymin = y_center + 0.16, ymax = y_center + 0.72,
    x_mid = x_center + 1.90, y_mid = y_center + 0.44,
    x_stem = x_center,
    label = excl_lbl
  )

v_arrows <- plot_df %>%
  filter(step_order < 7L) %>%
  transmute(
    x = x_center, xend = x_center,
    y = y_center - 0.34, yend = y_center - 1.05 + 0.34
  )

p_strobe <- ggplot() +
  # Territory column headers
  annotate("text", x = 2.45, y = 7.75, label = "U.S. Virgin Islands (_STATE = 78)", fontface = "bold", size = 4.5, color = "#0F172A") +
  annotate("text", x = 6.65, y = 7.75, label = "Puerto Rico (_STATE = 72)", fontface = "bold", size = 4.5, color = "#0F172A") +
  # Vertical flow arrows
  geom_segment(
    data = v_arrows,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
    color = "#334155", linewidth = 0.7
  ) +
  # Horizontal exclusion arrows
  geom_segment(
    data = excl_boxes,
    aes(x = x_stem, y = y_mid, xend = xmin, yend = y_mid),
    arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
    color = "#B45309", linewidth = 0.65
  ) +
  # Main cohort boxes
  geom_rect(
    data = main_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = is_final),
    color = "#1E293B", linewidth = 0.75
  ) +
  scale_fill_manual(values = c("FALSE" = "#F8FAFC", "TRUE" = "#E0F2FE"), guide = "none") +
  geom_text(
    data = main_boxes,
    aes(x = x_mid, y = y_mid, label = label, fontface = ifelse(is_final, "bold", "plain")),
    size = 3.0, lineheight = 1.12, color = "#0F172A"
  ) +
  # Exclusion side boxes
  geom_rect(
    data = excl_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "#FFFBEB", color = "#B45309", linewidth = 0.65
  ) +
  geom_text(
    data = excl_boxes,
    aes(x = x_mid, y = y_mid, label = label),
    size = 2.75, lineheight = 1.1, color = "#78350F"
  ) +
  coord_cartesian(xlim = c(0.6, 8.9), ylim = c(0.1, 8.1)) +
  labs(
    title    = "STROBE Participant Selection Flow: 2023 CDC BRFSS Analytic Cohorts",
    subtitle = "Sequential complete-case exclusions from raw territory interviews to final analytic samples"
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.title    = element_text(face = "bold", size = 13, hjust = 0.5, margin = margin(t = 8, b = 3)),
    plot.subtitle = element_text(size = 10, color = "#475569", hjust = 0.5, margin = margin(b = 8)),
    plot.margin   = margin(10, 12, 10, 12)
  )

ggsave(file.path(OUT_DIR, "fig_2023_usvi_pr_strobe_flow.png"), p_strobe, width = 11.5, height = 7.2, dpi = 300)
ggsave(file.path(OUT_DIR, "fig_2023_usvi_pr_strobe_flow.pdf"), p_strobe, width = 11.5, height = 7.2, device = cairo_pdf)

############
# ==============================================================================
# Run Locally in R: Generates brms_oof_vs_insample_metrics.csv
# ==============================================================================
suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(readr)
  library(purrr)
})

WORK_DIR <- "C:/Users/900130126/Videos/OFFICE WORK/OWEN NEW PUBLICATIONS/BRFSS_USVI_PR_Diabetes"
OUT_DIR  <- file.path(WORK_DIR, "brfss_2023_usvi_pr_outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
setwd(WORK_DIR)

# 1. Load your harmonized RDS and filter to 2023 complete cases
harm <- readRDS(file.path(WORK_DIR, "brfss_2021_2023_2025_usvi_pr_diabetes_harmonized.rds"))
names(harm) <- tolower(names(harm))

# Adjust year/weight column name if needed (handles year == 2023 and llcpwt / w_2023)
if ("year" %in% names(harm)) harm <- harm %>% filter(year == 2023)
if (!"w_2023" %in% names(harm) && "llcpwt" %in% names(harm)) {
  harm$w_2023 <- as.numeric(harm$llcpwt)
}

req_cols <- c(
  "territory", "diabetes", "psu", "ststr", "w_2023", "bmi",
  "age_group_f", "sex_f", "htn_f", "chol_f", "pa_f", "edu_f", "income_f"
)

cc_2023 <- harm %>%
  filter(
    !is.na(diabetes), diabetes %in% c(0L, 1L),
    !is.na(w_2023), w_2023 > 0,
    !is.na(psu), !is.na(ststr),
    !is.na(bmi), is.finite(bmi),
    !is.na(age_group_f), !is.na(sex_f), !is.na(htn_f),
    !is.na(chol_f), !is.na(pa_f), !is.na(edu_f), !is.na(income_f)
  )

df_usvi <- cc_2023 %>% filter(grepl("Virgin", territory, ignore.case = TRUE))
df_pr   <- cc_2023 %>% filter(grepl("Puerto", territory, ignore.case = TRUE))

cat("Loaded 2023 complete cases -> USVI:", nrow(df_usvi), "| PR:", nrow(df_pr), "\n")

# 2. Helper functions
weighted_auc <- function(y, p, w) {
  w <- as.numeric(w); y <- as.integer(y); p <- as.numeric(p)
  pos <- which(y == 1L); neg <- which(y == 0L)
  grid_p_pos <- rep(p[pos], each = length(neg))
  grid_p_neg <- rep(p[neg], times = length(pos))
  grid_w     <- rep(w[pos], each = length(neg)) * rep(w[neg], times = length(pos))
  conc <- ifelse(grid_p_pos > grid_p_neg, 1.0, ifelse(grid_p_pos == grid_p_neg, 0.5, 0.0))
  sum(grid_w * conc) / sum(grid_w)
}

weighted_brier <- function(y, p, w) {
  sum(as.numeric(w) * (as.numeric(p) - as.numeric(y))^2) / sum(as.numeric(w))
}

fit_brms_territory <- function(df_terr, terr_name, k_folds = 5L, seed = 20261206L) {
  set.seed(seed)
  w_raw <- as.numeric(df_terr$w_2023)
  ess   <- (sum(w_raw)^2) / sum(w_raw^2)
  
  dat <- df_terr %>%
    mutate(
      y       = as.integer(diabetes),
      psu_chr = as.character(psu),
      w_ess   = w_raw * (ess / sum(w_raw)),
      bmi_z   = as.numeric(scale(bmi))
    )
  
  n <- nrow(dat)
  fold_id <- integer(n)
  for (cls in unique(dat$y)) {
    idx <- which(dat$y == cls)
    fold_id[idx] <- sample(rep(seq_len(k_folds), length.out = length(idx)))
  }
  dat$fold <- fold_id
  
  fml <- bf(
    y | weights(w_ess) ~ bmi_z + age_group_f + sex_f + htn_f + chol_f +
      pa_f + edu_f + income_f + (1 | psu_chr)
  )
  
  priors <- c(
    prior(normal(0, 1.5), class = "b"),
    prior(normal(-2, 1.5), class = "Intercept"),
    prior(exponential(1), class = "sd")
  )
  
  oof_pred <- numeric(n)
  for (k in seq_len(k_folds)) {
    cat(sprintf("[%s] Fitting brms fold %d/%d...\n", terr_name, k, k_folds))
    train_k <- dat[dat$fold != k, , drop = FALSE]
    test_k  <- dat[dat$fold == k, , drop = FALSE]
    
    mu_bmi <- mean(train_k$bmi, na.rm = TRUE)
    sd_bmi <- sd(train_k$bmi, na.rm = TRUE)
    train_k$bmi_z <- (train_k$bmi - mu_bmi) / sd_bmi
    test_k$bmi_z  <- (test_k$bmi  - mu_bmi) / sd_bmi
    
    fit_k <- brm(
      formula = fml, data = train_k, family = bernoulli(link = "logit"),
      prior = priors, chains = 4, iter = 2000, warmup = 1000,
      cores = min(4, parallel::detectCores()), seed = seed + k, refresh = 0
    )
    
    epred_k <- posterior_epred(fit_k, newdata = test_k, re_formula = NA, allow_new_levels = TRUE)
    oof_pred[dat$fold == k] <- colMeans(epred_k)
  }
  
  cat(sprintf("[%s] Fitting full-cohort brms model...\n", terr_name))
  fit_full <- brm(
    formula = fml, data = dat, family = bernoulli(link = "logit"),
    prior = priors, chains = 4, iter = 2000, warmup = 1000,
    cores = min(4, parallel::detectCores()), seed = seed + 100L, refresh = 0
  )
  
  insample_pred <- colMeans(posterior_epred(fit_full, newdata = dat, re_formula = NULL))
  
  p_prev   <- sum(dat$w_ess * dat$y) / sum(dat$w_ess)
  bss_null <- p_prev * (1 - p_prev)
  
  oof_auc   <- weighted_auc(dat$y, oof_pred, dat$w_ess)
  oof_brier <- weighted_brier(dat$y, oof_pred, dat$w_ess)
  oof_bss   <- 1 - (oof_brier / bss_null)
  
  ins_auc   <- weighted_auc(dat$y, insample_pred, dat$w_ess)
  ins_brier <- weighted_brier(dat$y, insample_pred, dat$w_ess)
  ins_bss   <- 1 - (ins_brier / bss_null)
  
  metrics_df <- tibble::tibble(
    territory = terr_name,
    eval_type = c("out_of_fold_5fold_no_re", "in_sample_full"),
    n_obs     = n,
    kish_ess  = ess,
    auc_w     = c(oof_auc, ins_auc),
    brier_w   = c(oof_brier, ins_brier),
    bss_w     = c(oof_bss, ins_bss)
  )
  
  post_draws <- as_draws_df(fit_full)
  b_cols <- grep("^b_", names(post_draws), value = TRUE)
  or_summary <- purrr::map_dfr(b_cols, function(col) {
    draws_or <- exp(post_draws[[col]])
    tibble::tibble(
      territory = terr_name,
      term      = col,
      post_or   = mean(draws_or),
      ci_low    = quantile(draws_or, 0.025),
      ci_high   = quantile(draws_or, 0.975),
      prob_gt_1 = mean(draws_or > 1.0)
    )
  })
  
  list(metrics = metrics_df, post_or = or_summary)
}

# 3. Execute and write CSVs
res_usvi <- fit_brms_territory(df_usvi, "U.S. Virgin Islands", k_folds = 5L, seed = 20261206L)
res_pr   <- fit_brms_territory(df_pr,   "Puerto Rico",         k_folds = 5L, seed = 20261207L)

out_metrics <- dplyr::bind_rows(res_usvi$metrics, res_pr$metrics)
out_or      <- dplyr::bind_rows(res_usvi$post_or, res_pr$post_or)

readr::write_csv(out_metrics, file.path(OUT_DIR, "brms_oof_vs_insample_metrics.csv"))
readr::write_csv(out_or,      file.path(OUT_DIR, "brms_posterior_odds_ratios.csv"))

print(out_metrics)


# ==============================================================================
# Fixed 2023 Complete-Case Filter + brms OOF & Posterior Export
# ==============================================================================
suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(readr)
  library(purrr)
})

WORK_DIR <- "C:/Users/900130126/Videos/OFFICE WORK/OWEN NEW PUBLICATIONS/BRFSS_USVI_PR_Diabetes"
OUT_DIR  <- file.path(WORK_DIR, "brfss_2023_usvi_pr_outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

harm <- readRDS(file.path(WORK_DIR, "brfss_2021_2023_2025_usvi_pr_diabetes_harmonized.rds"))
names(harm) <- tolower(names(harm))

# Match code/surv.R factor levels and 2023 complete-case selection
h23 <- harm %>%
  filter(year == 2023, !is.na(diabetes), !is.na(llcpwt), llcpwt > 0) %>%
  mutate(
    age_group_f = factor(age_group_f, levels = c("18-44 yr", "45-64 yr", "65+ yr")),
    sex_f       = factor(sex_f,       levels = c("Female", "Male")),
    htn_f       = factor(htn_f,       levels = c("No", "Yes")),
    chol_f      = factor(chol_f,      levels = c("No", "Yes")),
    pa_f        = factor(pa_f,        levels = c("Active", "Inactive")),
    edu_f       = factor(edu_f,       levels = c("< High School", "High School / GED", "Some College", "College Graduate")),
    income_f    = factor(income_f,    levels = c("< $25,000", "$25,000–$49,999", ">= $50,000")),
    w_2023      = as.numeric(llcpwt)
  )

vars <- c("bmi", "htn_f", "chol_f", "age_group_f", "sex_f", "pa_f", "edu_f", "income_f")

df_usvi <- h23 %>%
  filter(grepl("Virgin", territory, ignore.case = TRUE)) %>%
  filter(complete.cases(across(all_of(vars))))

df_pr <- h23 %>%
  filter(grepl("Puerto", territory, ignore.case = TRUE)) %>%
  filter(complete.cases(across(all_of(vars))))

cat("Complete cases -> USVI:", nrow(df_usvi), "| PR:", nrow(df_pr), "\n")
stopifnot(nrow(df_usvi) > 0, nrow(df_pr) > 0)

# Helpers
weighted_auc <- function(y, p, w) {
  w <- as.numeric(w); y <- as.integer(y); p <- as.numeric(p)
  pos <- which(y == 1L); neg <- which(y == 0L)
  grid_p_pos <- rep(p[pos], each = length(neg))
  grid_p_neg <- rep(p[neg], times = length(pos))
  grid_w     <- rep(w[pos], each = length(neg)) * rep(w[neg], times = length(pos))
  conc <- ifelse(grid_p_pos > grid_p_neg, 1.0, ifelse(grid_p_pos == grid_p_neg, 0.5, 0.0))
  sum(grid_w * conc) / sum(grid_w)
}

weighted_brier <- function(y, p, w) {
  sum(as.numeric(w) * (as.numeric(p) - as.numeric(y))^2) / sum(as.numeric(w))
}

fit_brms_territory <- function(df_terr, terr_name, k_folds = 5L, seed = 20261206L) {
  set.seed(seed)
  w_raw <- as.numeric(df_terr$w_2023)
  ess   <- (sum(w_raw)^2) / sum(w_raw^2)
  
  dat <- df_terr %>%
    mutate(
      y       = as.integer(diabetes),
      psu_chr = as.character(psu),
      w_ess   = w_raw * (ess / sum(w_raw)),
      bmi_z   = as.numeric(scale(bmi))
    )
  
  n <- nrow(dat)
  fold_id <- integer(n)
  for (cls in unique(dat$y)) {
    idx <- which(dat$y == cls)
    fold_id[idx] <- sample(rep(seq_len(k_folds), length.out = length(idx)))
  }
  dat$fold <- fold_id
  
  fml <- bf(
    y | weights(w_ess) ~ bmi_z + age_group_f + sex_f + htn_f + chol_f +
      pa_f + edu_f + income_f + (1 | psu_chr)
  )
  
  priors <- c(
    prior(normal(0, 1.5), class = "b"),
    prior(normal(-2, 1.5), class = "Intercept"),
    prior(exponential(1), class = "sd")
  )
  
  oof_pred <- numeric(n)
  for (k in seq_len(k_folds)) {
    cat(sprintf("[%s] Fitting brms fold %d/%d...\n", terr_name, k, k_folds))
    train_k <- dat[dat$fold != k, , drop = FALSE]
    test_k  <- dat[dat$fold == k, , drop = FALSE]
    
    mu_bmi <- mean(train_k$bmi, na.rm = TRUE)
    sd_bmi <- sd(train_k$bmi, na.rm = TRUE)
    train_k$bmi_z <- (train_k$bmi - mu_bmi) / sd_bmi
    test_k$bmi_z  <- (test_k$bmi  - mu_bmi) / sd_bmi
    
    fit_k <- brm(
      formula = fml, data = train_k, family = bernoulli(link = "logit"),
      prior = priors, chains = 4, iter = 2000, warmup = 1000,
      cores = min(4, parallel::detectCores()), seed = seed + k, refresh = 0
    )
    
    epred_k <- posterior_epred(fit_k, newdata = test_k, re_formula = NA, allow_new_levels = TRUE)
    oof_pred[dat$fold == k] <- colMeans(epred_k)
  }
  
  fit_full <- brm(
    formula = fml, data = dat, family = bernoulli(link = "logit"),
    prior = priors, chains = 4, iter = 2000, warmup = 1000,
    cores = min(4, parallel::detectCores()), seed = seed + 100L, refresh = 0
  )
  
  insample_pred <- colMeans(posterior_epred(fit_full, newdata = dat, re_formula = NULL))
  p_prev   <- sum(dat$w_ess * dat$y) / sum(dat$w_ess)
  bss_null <- p_prev * (1 - p_prev)
  
  metrics_df <- tibble::tibble(
    territory = terr_name,
    eval_type = c("out_of_fold_5fold_no_re", "in_sample_full"),
    n_obs     = n,
    kish_ess  = ess,
    auc_w     = c(weighted_auc(dat$y, oof_pred, dat$w_ess), weighted_auc(dat$y, insample_pred, dat$w_ess)),
    brier_w   = c(weighted_brier(dat$y, oof_pred, dat$w_ess), weighted_brier(dat$y, insample_pred, dat$w_ess)),
    bss_w     = c(1 - weighted_brier(dat$y, oof_pred, dat$w_ess) / bss_null,
                  1 - weighted_brier(dat$y, insample_pred, dat$w_ess) / bss_null)
  )
  
  post_draws <- as_draws_df(fit_full)
  b_cols <- grep("^b_", names(post_draws), value = TRUE)
  or_summary <- purrr::map_dfr(b_cols, function(col) {
    draws_or <- exp(post_draws[[col]])
    tibble::tibble(
      territory = terr_name,
      term      = col,
      post_or   = mean(draws_or),
      ci_low    = quantile(draws_or, 0.025),
      ci_high   = quantile(draws_or, 0.975),
      prob_gt_1 = mean(draws_or > 1.0)
    )
  })
  
  oof_df <- tibble::tibble(
    territory  = terr_name,
    fold       = dat$fold,
    ststr      = dat$ststr,
    psu        = dat$psu_chr,
    y          = dat$y,
    w_2023     = dat$w_2023,
    p_oof_brms = oof_pred
  )
  
  list(metrics = metrics_df, post_or = or_summary, oof_pred = oof_df)
}

res_usvi <- fit_brms_territory(df_usvi, "U.S. Virgin Islands", k_folds = 5L, seed = 20261206L)
res_pr   <- fit_brms_territory(df_pr,   "Puerto Rico",         k_folds = 5L, seed = 20261207L)

oof_preds_all <- dplyr::bind_rows(res_usvi$oof_pred, res_pr$oof_pred)
stopifnot(nrow(oof_preds_all) > 0, all(!is.na(oof_preds_all$p_oof_brms)))

readr::write_csv(dplyr::bind_rows(res_usvi$metrics, res_pr$metrics), file.path(OUT_DIR, "brms_oof_vs_insample_metrics.csv"))
readr::write_csv(dplyr::bind_rows(res_usvi$post_or, res_pr$post_or), file.path(OUT_DIR, "brms_posterior_odds_ratios.csv"))
readr::write_csv(oof_preds_all, file.path(OUT_DIR, "brms_oof_predictions.csv"))
cat("Wrote brms_oof_predictions.csv with rows:", nrow(oof_preds_all), "\n")

############
# ==============================================================================
# 10 x 5-Fold Repeated Cross-Validation for Survey-Weighted Bayesian GLMM (brms)
# ==============================================================================
suppressPackageStartupMessages({
  library(brms)
  library(dplyr)
  library(readr)
})

WORK_DIR <- "C:/Users/900130126/Videos/OFFICE WORK/OWEN NEW PUBLICATIONS/BRFSS_USVI_PR_Diabetes"
OUT_DIR  <- file.path(WORK_DIR, "brfss_2023_usvi_pr_outputs")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

harm <- readRDS(file.path(WORK_DIR, "brfss_2021_2023_2025_usvi_pr_diabetes_harmonized.rds"))
names(harm) <- tolower(names(harm))

# Match code/surv.R factor levels and 2023 complete-case cohort
h23 <- harm %>%
  filter(year == 2023, !is.na(diabetes), !is.na(llcpwt), llcpwt > 0) %>%
  mutate(
    age_group_f = factor(age_group_f, levels = c("18-44 yr", "45-64 yr", "65+ yr")),
    sex_f       = factor(sex_f,       levels = c("Female", "Male")),
    htn_f       = factor(htn_f,       levels = c("No", "Yes")),
    chol_f      = factor(chol_f,      levels = c("No", "Yes")),
    pa_f        = factor(pa_f,        levels = c("Active", "Inactive")),
    edu_f       = factor(edu_f,       levels = c("< High School", "High School / GED", "Some College", "College Graduate")),
    income_f    = factor(income_f,    levels = c("< $25,000", "$25,000–$49,999", ">= $50,000")),
    w_2023      = as.numeric(llcpwt)
  )

vars <- c("bmi", "htn_f", "chol_f", "age_group_f", "sex_f", "pa_f", "edu_f", "income_f")

df_usvi <- h23 %>%
  filter(grepl("Virgin", territory, ignore.case = TRUE)) %>%
  filter(complete.cases(across(all_of(vars))))

df_pr <- h23 %>%
  filter(grepl("Puerto", territory, ignore.case = TRUE)) %>%
  filter(complete.cases(across(all_of(vars))))

stopifnot(nrow(df_usvi) == 1415L, nrow(df_pr) == 3465L)

run_brms_10x5 <- function(df_terr, terr_name, n_repeats = 10L, k_folds = 5L, seed0 = 20261206L) {
  w_raw <- as.numeric(df_terr$w_2023)
  ess   <- (sum(w_raw)^2) / sum(w_raw^2)
  
  dat <- df_terr %>%
    mutate(
      y       = as.integer(diabetes),
      psu_chr = as.character(psu),
      w_ess   = w_raw * (ess / sum(w_raw)),
      bmi_z   = as.numeric(scale(bmi))
    )
  
  fml <- bf(
    y | weights(w_ess) ~ bmi_z + age_group_f + sex_f + htn_f + chol_f +
      pa_f + edu_f + income_f + (1 | psu_chr)
  )
  
  priors <- c(
    prior(normal(0, 1.5), class = "b"),
    prior(normal(-2, 1.5), class = "Intercept"),
    prior(exponential(1), class = "sd")
  )
  
  # Compile Stan model once on full territory data (chains = 0 avoids redundant sampling)
  cat(sprintf("[%s] Compiling brms Stan model once...\n", terr_name))
  base_fit <- brm(
    formula = fml,
    data    = dat,
    family  = bernoulli(link = "logit"),
    prior   = priors,
    chains  = 0,
    refresh = 0
  )
  
  n <- nrow(dat)
  all_repeats <- vector("list", n_repeats)
  
  for (r in seq_len(n_repeats)) {
    rep_seed <- seed0 + (r - 1L)
    set.seed(rep_seed)
    
    fold_id <- integer(n)
    for (cls in unique(dat$y)) {
      idx <- which(dat$y == cls)
      fold_id[idx] <- sample(rep(seq_len(k_folds), length.out = length(idx)))
    }
    
    oof_pred <- numeric(n)
    for (k in seq_len(k_folds)) {
      cat(sprintf("[%s] Repeat %d/%d | Fold %d/%d...\n", terr_name, r, n_repeats, k, k_folds))
      train_k <- dat[fold_id != k, , drop = FALSE]
      test_k  <- dat[fold_id == k, , drop = FALSE]
      
      mu_bmi <- mean(train_k$bmi, na.rm = TRUE)
      sd_bmi <- sd(train_k$bmi, na.rm = TRUE)
      train_k$bmi_z <- (train_k$bmi - mu_bmi) / sd_bmi
      test_k$bmi_z  <- (test_k$bmi  - mu_bmi) / sd_bmi
      
      fit_rk <- update(
        base_fit,
        newdata   = train_k,
        recompile = FALSE,
        chains    = 4,
        iter      = 2000,
        warmup    = 1000,
        cores     = min(4, parallel::detectCores()),
        seed      = rep_seed * 10L + k,
        refresh   = 0
      )
      
      epred_k <- posterior_epred(
        fit_rk,
        newdata          = test_k,
        re_formula       = NA,
        allow_new_levels = TRUE
      )
      oof_pred[fold_id == k] <- colMeans(epred_k)
    }
    
    all_repeats[[r]] <- tibble::tibble(
      territory  = terr_name,
      repeat_id  = r,
      fold       = fold_id,
      ststr      = dat$ststr,
      psu        = dat$psu_chr,
      y          = dat$y,
      w_2023     = dat$w_2023,
      p_oof_brms = oof_pred
    )
  }
  
  dplyr::bind_rows(all_repeats)
}

oof_usvi_10x5 <- run_brms_10x5(df_usvi, "U.S. Virgin Islands", n_repeats = 10L, k_folds = 5L, seed0 = 20261206L)
oof_pr_10x5   <- run_brms_10x5(df_pr,   "Puerto Rico",         n_repeats = 10L, k_folds = 5L, seed0 = 20261207L)

oof_10x5_all <- dplyr::bind_rows(oof_usvi_10x5, oof_pr_10x5)
stopifnot(nrow(oof_10x5_all) == 48800L, all(!is.na(oof_10x5_all$p_oof_brms)))

out_file <- file.path(OUT_DIR, "brms_oof_predictions_10x5.csv")
readr::write_csv(oof_10x5_all, out_file)
cat("Saved:", out_file, "| Rows:", nrow(oof_10x5_all), "\n")
