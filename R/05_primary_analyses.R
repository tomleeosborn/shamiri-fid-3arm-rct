# =============================================================================
# 05_primary_analyses.R — Shamiri FID 3-Arm RCT: Step 5 Primary Analyses (ITT)
# =============================================================================
# Depends on: 03_imputation.R → completed_datasets.rds, imp_mice_object.rds
# =============================================================================

source(file.path("R", "00_setup.R")) 

cat("=== Step 5: Primary Effectiveness Analyses (ITT) ===\n")

# ---- emmeans note ----
# With n > 3000, emmeans uses asymptotic (z-based) CIs instead of
# Satterthwaite df. At our sample size (n ≈ 5700) the results are
# functionally identical. Column names change from lower.CL/upper.CL
# to asymp.LCL/asymp.UCL, so we normalise them in EMM extraction.

# ---- Load imputed data ----
completed <- readRDS(file.path(DIR_OUTPUT, "completed_datasets.rds"))
imp       <- readRDS(file.path(DIR_OUTPUT, "imp_mice_object.rds"))
cat(sprintf("Loaded %d imputed datasets.\n", length(completed)))

# Outcome definitions
outcomes <- list(
  PHQ  = list(total = "PHQ_total",  baseline = "Baseline_PHQ",  direction = "lower_better"),
  GAD  = list(total = "GAD_total",  baseline = "Baseline_GAD",  direction = "lower_better"),
  SWEM = list(total = "SWEMWBS_total", baseline = "Baseline_SWEMWBS", direction = "higher_better")
)

time_weeks <- c("Baseline" = 0, "Midpoint" = 2, "Endpoint" = 4, "1-Month FU" = 8)

# =============================================================================
# 5.6 Pre-Model Collinearity Check (Age vs Form)
# =============================================================================
cat("\n=== 5.6 Pre-model collinearity check ===\n")

dat1 <- completed[[1]]
bl1  <- dat1 %>% filter(Time == "Baseline") %>% filter(!is.na(Age) & !is.na(Form))

# Point-biserial correlation (Form as numeric)
bl1 <- bl1 %>% mutate(Form_num = as.numeric(Form))
cor_age_form <- cor(bl1$Age, bl1$Form_num, use = "complete.obs")
cat(sprintf("Age–Form correlation: r = %.2f\n", cor_age_form))

# VIF from a model including both
tryCatch({
  mod_vif <- lmer(PHQ_total ~ Time * Condition + Baseline_PHQ + Age_c + Form + Gender +
                    (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name),
                  data = dat1, REML = FALSE)
  vif_vals <- performance::check_collinearity(mod_vif)
  cat("\nVIF values:\n")
  print(vif_vals)
}, error = function(e) {
  cat(sprintf("VIF check failed: %s\n", conditionMessage(e)))
})
# FIX TO TR COMMENT: high VIF on Time, Condition, and their interaction is
# expected here — it is an artefact of the unbalanced design (interaction terms
# are collinear with their main effects), not true predictor redundancy. TR
# suggested confirming this by also fitting the ADDITIVE model (Time + Condition,
# no interaction); we do that below and print its VIFs, which should drop to
# ~1–2, demonstrating the inflation was interaction-induced, not real redundancy.
tryCatch({
  mod_add <- lmer(PHQ_total ~ Time + Condition + Baseline_PHQ + Age_c + Form + Gender +
                    (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name),
                  data = dat1, REML = FALSE)
  cat("\nAdditive-model VIFs (Time + Condition, no interaction) — TR robustness check:\n")
  print(performance::check_collinearity(mod_add))
}, error = function(e) {
  cat(sprintf("Additive-model VIF check failed: %s\n", conditionMessage(e)))
})

# =============================================================================
# 5.1–5.2 Fit primary models and pool
# =============================================================================
cat("\n=== 5.1–5.2 Primary mixed-effects models ===\n")

# Storage for results
primary_results <- list()

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n--- Fitting %s models across %d imputations ---\n",
              out_name, length(completed)))

  formula_str <- sprintf(
    "%s ~ Time * Condition + %s + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
    out_info$total, out_info$baseline
  )
  form <- as.formula(formula_str)
  cat(sprintf("Formula: %s\n", formula_str))
  # FIX TO TR COMMENT: with the Time * Condition interaction, individual raw coefficients
  # (e.g. a specific Condition at a specific Time) are PARTIAL effects and must
  # be read together with the corresponding main effects — do not interpret an
  # interaction coefficient standalone. Interpretation below is done on the
  # estimated marginal means / contrasts (emmeans), which handle this correctly.

  # Fit model in each imputed dataset
  fits <- lapply(seq_along(completed), function(m) {
    tryCatch({
      lmer(form, data = completed[[m]], REML = TRUE,
           control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) {
      cat(sprintf("  Imputation %d: model failed (%s)\n", m, conditionMessage(e)))
      NULL
    })
  })

  # Remove any NULLs
  n_failed <- sum(sapply(fits, is.null))
  if (n_failed > 0) cat(sprintf("  %d models failed to converge.\n", n_failed))
  fits <- Filter(Negate(is.null), fits)

  # Pool via Rubin's rules
  mira_obj <- mice::as.mira(fits)
  pooled   <- mice::pool(mira_obj)
  pooled_summary <- summary(pooled, conf.int = TRUE, conf.level = 0.95)

  cat(sprintf("\n%s: Pooled fixed effects:\n", out_name))
  print(pooled_summary)

  # FMI
  cat(sprintf("\n%s: Fraction of missing information:\n", out_name))
  print(pooled$pooled[, c("term", "fmi")])

  # ---- 5.3 Estimated Marginal Means ----
  cat(sprintf("\n--- %s: Computing EMMs ---\n", out_name))

  emm_list <- lapply(fits, function(fit) {
    tryCatch({
      em <- emmeans(fit, ~ Time | Condition)
      emdf <- as.data.frame(em)
      # Normalise CI column names (emmeans uses lower.CL/upper.CL with df,
      # but asymp.LCL/asymp.UCL when df are disabled)
      if ("asymp.LCL" %in% names(emdf)) {
        emdf <- emdf %>% rename(lower.CL = asymp.LCL, upper.CL = asymp.UCL)
      }
      emdf
    }, error = function(e) NULL)
  })
  emm_list <- Filter(Negate(is.null), emm_list)

  # Pool EMMs across imputations using full Rubin's rules
  # (replaces the previous mean-of-means / mean-of-CIs averaging).
  # Produces SE = sqrt(within + (1+1/m)*between); df via Barnard-Rubin if
  # per-imputation df is available, else asymptotic approximation.
  emm_long <- bind_rows(emm_list)
  emm_has_df <- "df" %in% names(emm_long) &&
                any(!is.na(emm_long$df)) &&
                any(is.finite(emm_long$df))
  emm_pooled <- emm_long %>%
    group_by(Time, Condition) %>%
    group_modify(~ pool_rubin(
      estimates = .x$emmean,
      ses       = .x$SE,
      dfs       = if (emm_has_df) .x$df else NULL
    )) %>%
    ungroup() %>%
    rename(emmean   = estimate,
           SE       = se,
           lower.CL = lower,
           upper.CL = upper)

  cat(sprintf("\n%s: Pooled EMMs:\n", out_name))
  print(emm_pooled)

  # ---- Pairwise contrasts at each post-baseline timepoint ----
  cat(sprintf("\n--- %s: Pairwise contrasts ---\n", out_name))

  contrast_list <- lapply(fits, function(fit) {
    tryCatch({
      em <- emmeans(fit, ~ Condition | Time)
      contr <- pairs(em, adjust = "none")  # FDR applied after pooling
      as.data.frame(contr)
    }, error = function(e) NULL)
  })
  contrast_list <- Filter(Negate(is.null), contrast_list)

  # Pool pairwise contrasts across imputations using full Rubin's rules.
  # Per-imputation df (from emmeans::pairs) feeds the Barnard-Rubin
  # combination, removing the previous hardcoded df = 1000 approximation.
  contr_long <- bind_rows(contrast_list)
  contr_has_df <- "df" %in% names(contr_long) &&
                  any(!is.na(contr_long$df)) &&
                  any(is.finite(contr_long$df))
  contrasts_pooled <- contr_long %>%
    group_by(contrast, Time) %>%
    group_modify(~ pool_rubin(
      estimates = .x$estimate,
      ses       = .x$SE,
      dfs       = if (contr_has_df) .x$df else NULL
    )) %>%
    ungroup() %>%
    rename(SE       = se,
           t_stat   = t,
           p_value  = p,
           ci_lower = lower,
           ci_upper = upper) %>%
    mutate(p_fdr = p.adjust(p_value, method = "fdr"))

  cat(sprintf("\n%s: Pairwise contrasts (FDR-adjusted):\n", out_name))
  print(contrasts_pooled)

  # FIX TO TR COMMENT: imputation-pooling quality check via the between/within variance
  # ratio r = (1+1/m)*b / ubar, recovered here from the fmi returned by
  # pool_rubin (r = fmi/(1-fmi)). r >> 1 means between-imputation variability
  # dominates within-imputation sampling variance — a sign the imputation is
  # unstable and/or m is too small. At this sample size it should be small.
  if ("fmi" %in% names(contrasts_pooled)) {
    bw_ratio <- with(contrasts_pooled, fmi / (1 - fmi))
    cat(sprintf("%s: B/W variance ratio (r) — max %.3f, median %.3f (fmi max %.3f)\n",
                out_name, max(bw_ratio, na.rm = TRUE),
                median(bw_ratio, na.rm = TRUE),
                max(contrasts_pooled$fmi, na.rm = TRUE)))
    if (any(bw_ratio > 1, na.rm = TRUE))
      cat("  NOTE: r > 1 for some contrasts — inspect imputation stability.\n")
  }

  # ---- 5.4 Effect sizes ----
  cat(sprintf("\n--- %s: Effect sizes ---\n", out_name))

  # Within-arm pre-post effect sizes (SAP §5.7: (M_t − M_BL) / SD_BL)
  # Now records a per-imputation analytic SE so that pooling combines
  # within-imputation sampling variance with between-imputation variance
  # under Rubin's rules. SE uses the Hedges-Olkin large-sample
  # approximation sqrt(1/n + d^2 / (2n)); n is the per-arm sample size
  # (constant across imputations after MICE).
  within_es <- lapply(seq_along(completed), function(m) {
    dat <- completed[[m]]
    results <- list()
    for (cond in c("Centralized", "Decentralized", "TAU")) {
      bl_scores <- dat %>% filter(Time == "Baseline", Condition == cond) %>%
        pull(!!sym(out_info$total))
      sd_bl <- sd(bl_scores, na.rm = TRUE)
      n_bl  <- sum(!is.na(bl_scores))

      for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
        tp_scores <- dat %>% filter(Time == tp, Condition == cond) %>%
          pull(!!sym(out_info$total))
        n_tp <- sum(!is.na(tp_scores))

        if (out_info$direction == "lower_better") {
          d <- (mean(bl_scores, na.rm = TRUE) - mean(tp_scores, na.rm = TRUE)) / sd_bl
        } else {
          d <- (mean(tp_scores, na.rm = TRUE) - mean(bl_scores, na.rm = TRUE)) / sd_bl
        }

        n_eff <- min(n_bl, n_tp)
        d_se  <- if (!is.na(d) && n_eff > 1) sqrt(1/n_eff + d^2 / (2 * n_eff)) else NA_real_

        results[[paste(cond, tp, sep = "_")]] <- tibble(
          Condition = cond, Timepoint = tp,
          d = d, d_se = d_se, n = n_eff, imp = m
        )
      }
    }
    bind_rows(results)
  })

  # Pool within-arm d via Rubin's rules (within + between imputation variance)
  within_es_pooled <- bind_rows(within_es) %>%
    group_by(Condition, Timepoint) %>%
    group_modify(~ pool_rubin(estimates = .x$d, ses = .x$d_se)) %>%
    ungroup() %>%
    rename(d_mean  = estimate,
           d_se    = se,
           d_lower = lower,
           d_upper = upper)

  cat(sprintf("\n%s: Within-arm pre-post effect sizes (d):\n", out_name))
  print(within_es_pooled)

  # Between-arm controlled effect sizes (dppc2; Morris 2008)
  # Now records a per-imputation analytic SE for proper Rubin pooling.
  # SE uses the standard Hedges-Olkin form for between-groups standardised
  # change: sqrt((n1+n2)/(n1*n2) + d^2 / (2*(n1+n2))).
  dppc2_list <- lapply(seq_along(completed), function(m) {
    dat <- completed[[m]]
    bl_all <- dat %>% filter(Time == "Baseline") %>% pull(!!sym(out_info$total))
    sd_pooled_bl <- sd(bl_all, na.rm = TRUE)

    results <- list()
    for (cond in c("Centralized", "Decentralized")) {
      for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
        # Delta intervention
        bl_int <- dat %>% filter(Time == "Baseline", Condition == cond) %>%
          pull(!!sym(out_info$total))
        tp_int <- dat %>% filter(Time == tp, Condition == cond) %>%
          pull(!!sym(out_info$total))
        delta_int <- mean(tp_int, na.rm = TRUE) - mean(bl_int, na.rm = TRUE)
        n_int <- min(sum(!is.na(bl_int)), sum(!is.na(tp_int)))

        # Delta TAU
        bl_tau <- dat %>% filter(Time == "Baseline", Condition == "TAU") %>%
          pull(!!sym(out_info$total))
        tp_tau <- dat %>% filter(Time == tp, Condition == "TAU") %>%
          pull(!!sym(out_info$total))
        delta_tau <- mean(tp_tau, na.rm = TRUE) - mean(bl_tau, na.rm = TRUE)
        n_tau <- min(sum(!is.na(bl_tau)), sum(!is.na(tp_tau)))

        # dppc2 (sign: positive = intervention better)
        if (out_info$direction == "lower_better") {
          dppc2 <- (delta_tau - delta_int) / sd_pooled_bl
        } else {
          dppc2 <- (delta_int - delta_tau) / sd_pooled_bl
        }

        dppc2_se <- if (!is.na(dppc2) && n_int > 1 && n_tau > 1) {
          sqrt((n_int + n_tau) / (n_int * n_tau) + dppc2^2 / (2 * (n_int + n_tau)))
        } else NA_real_

        results[[paste(cond, tp, sep = "_")]] <- tibble(
          Comparison = paste(cond, "vs TAU"),
          Timepoint  = tp,
          dppc2      = dppc2,
          dppc2_se   = dppc2_se,
          n_int      = n_int,
          n_tau      = n_tau,
          imp        = m
        )
      }
    }
    bind_rows(results)
  })

  # Pool dppc2 via Rubin's rules
  dppc2_pooled <- bind_rows(dppc2_list) %>%
    group_by(Comparison, Timepoint) %>%
    group_modify(~ pool_rubin(estimates = .x$dppc2, ses = .x$dppc2_se)) %>%
    ungroup() %>%
    rename(dppc2_mean  = estimate,
           dppc2_se    = se,
           dppc2_lower = lower,
           dppc2_upper = upper)

  cat(sprintf("\n%s: Between-arm controlled effect sizes (dppc2):\n", out_name))
  print(dppc2_pooled)

  # Store everything
  primary_results[[out_name]] <- list(
    pooled_summary   = pooled_summary,
    pooled_obj       = pooled,
    emm_pooled       = emm_pooled,
    contrasts_pooled = contrasts_pooled,
    within_es        = within_es_pooled,
    dppc2            = dppc2_pooled,
    fits             = fits
  )
}

# =============================================================================
# 5.8 Manuscript Key Coefficients Extraction
# =============================================================================
cat("\n=== 5.8 Manuscript key coefficients ===\n")

manuscript_coefficients <- list()

for (out_name in names(outcomes)) {
  ps <- primary_results[[out_name]]$pooled_summary

  # Extract all Time×Condition interaction terms
  interactions <- ps %>%
    filter(grepl("Time.*:.*Condition|Condition.*:.*Time", term))

  cat(sprintf("\n--- %s: Time × Condition interactions ---\n", out_name))
  print(interactions)

  manuscript_coefficients[[out_name]] <- interactions
}

# Combined EMM table: 3 outcomes × 4 timepoints × 3 arms = 36 rows
cat("\n--- Combined EMM table (supplement) ---\n")

emm_combined <- bind_rows(
  lapply(names(primary_results), function(out_name) {
    primary_results[[out_name]]$emm_pooled %>%
      mutate(Outcome = out_name)
  })
) %>%
  mutate(
    Outcome = recode(Outcome, PHQ = "PHQ-8", GAD = "GAD-7", SWEM = "SWEMWBS"),
    Outcome = factor(Outcome, levels = c("PHQ-8", "GAD-7", "SWEMWBS")),
    Time = factor(Time, levels = c("Baseline", "Midpoint", "Endpoint", "1-Month FU"))
  ) %>%
  arrange(Outcome, Time, Condition) %>%
  select(Outcome, Time, Condition, EMM = emmean, SE, CI_lower = lower.CL, CI_upper = upper.CL)

cat("Full-sample EMM table (36 rows):\n")
print(emm_combined, n = 36)

manuscript_coefficients[["emm_combined"]] <- emm_combined

# Specific extraction: GAD FU × Decentralized coefficient (for manuscript)
cat("\n--- GAD 1-Month FU × Decentralized (manuscript) ---\n")
gad_pooled <- primary_results[["GAD"]]$pooled_summary
gad_fu_dec <- gad_pooled %>%
  filter(grepl("1-Month FU", term) & grepl("Decentralized", term))

if (nrow(gad_fu_dec) == 1) {
  cat(sprintf(
    "GAD Time(1-Month FU) × Condition(Decentralized): b = %.2f, SE = %.2f, t = %.2f, p = %.3f, 95%% CI [%.2f, %.2f]\n",
    gad_fu_dec$estimate, gad_fu_dec$std.error,
    gad_fu_dec$statistic, gad_fu_dec$p.value,
    gad_fu_dec$estimate - 1.96 * gad_fu_dec$std.error,
    gad_fu_dec$estimate + 1.96 * gad_fu_dec$std.error
  ))
  manuscript_coefficients[["GAD_FU_Decentralized"]] <- gad_fu_dec
} else {
  cat("WARNING: Could not isolate GAD FU × Decentralized term. Check term names:\n")
  print(gad_pooled$term)
}

# =============================================================================
# 5.5 Trajectory Visualization (EMMs from imputed data)
# =============================================================================
cat("\n=== 5.5 EMM trajectory plots ===\n")

for (out_name in names(outcomes)) {
  emm_data <- primary_results[[out_name]]$emm_pooled %>%
    mutate(Week = time_weeks[as.character(Time)])

  p <- ggplot(emm_data, aes(x = Week, y = emmean, color = Condition, group = Condition)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                  width = 0.3, linewidth = 0.5) +
    scale_color_shamiri +
    scale_x_continuous(breaks = c(0, 2, 4, 8),
                       labels = c("0\n(Baseline)", "2\n(Midpoint)",
                                  "4\n(Endpoint)", "8\n(1-Mo FU)")) +
    labs(title = sprintf("%s: Estimated Marginal Means by Condition (ITT)",
                         gsub("_total", "", outcomes[[out_name]]$total)),
         subtitle = sprintf("Pooled across %d imputations (Rubin's rules)", length(completed)),
         x = "Weeks Since Baseline",
         y = "Estimated Marginal Mean",
         color = "Condition")

  save_plot(sprintf("05_emm_trajectory_%s.png", out_name), p,
            width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)
}
cat("EMM trajectory plots saved.\n")

# Combined 3-panel trajectory figure (manuscript Figure 2)
cat("\n--- Combined trajectory figure (3-panel) ---\n")
combined_emm <- bind_rows(lapply(names(outcomes), function(out_name) {
  primary_results[[out_name]]$emm_pooled %>%
    mutate(Outcome = gsub("_total", "", outcomes[[out_name]]$total),
           Week = time_weeks[as.character(Time)])
}))

combined_emm$Outcome <- factor(combined_emm$Outcome,
                                levels = c("PHQ", "GAD", "SWEMWBS"))

p_combined <- ggplot(combined_emm,
                      aes(x = Week, y = emmean, color = Condition, group = Condition)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                width = 0.3, linewidth = 0.4) +
  facet_wrap(~ Outcome, scales = "free_y", ncol = 3) +
  scale_color_shamiri +
  scale_x_continuous(breaks = c(0, 2, 4, 8),
                     labels = c("BL", "Mid", "End", "FU")) +
  labs(title = "Estimated Marginal Means by Condition and Outcome",
       subtitle = sprintf("Pooled across %d imputations (Rubin's rules)", length(completed)),
       x = "Weeks Since Baseline", y = "Estimated Marginal Mean",
       color = "Condition")

save_plot("05_emm_combined_3panel.png", p_combined,
          width = FIG_WIDTH_WIDE * 1.2, height = FIG_HEIGHT_WIDE)
cat("Combined 3-panel trajectory figure saved.\n")

# Forest plot of pooled fixed effects
cat("\n--- Forest plots ---\n")
for (out_name in names(outcomes)) {
  coefs <- primary_results[[out_name]]$pooled_summary %>%
    filter(grepl("Time|Condition", term)) %>%
    mutate(
      ci_lower = estimate - 1.96 * std.error,
      ci_upper = estimate + 1.96 * std.error,
      sig = ifelse(p.value < 0.05, "p < .05", "ns")
    )

  p <- ggplot(coefs, aes(x = estimate, y = reorder(term, estimate),
                          xmin = ci_lower, xmax = ci_upper, color = sig)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_pointrange(size = 0.4, linewidth = 0.6) +
    scale_color_manual(values = c("p < .05" = SHAMIRI_NAVY, "ns" = "grey60")) +
    labs(title = sprintf("%s: Pooled Fixed Effects",
                         gsub("_total", "", outcomes[[out_name]]$total)),
         x = "Estimate (pooled)", y = NULL, color = "Significance") +
    theme(legend.position = "bottom")

  save_plot(sprintf("05_forest_%s.png", out_name), p)
}
cat("Forest plots saved.\n")

# Combined dppc2 forest plot (manuscript Figure 3)
cat("\n--- Combined dppc2 forest plot ---\n")
all_dppc2 <- bind_rows(lapply(names(outcomes), function(out_name) {
  primary_results[[out_name]]$dppc2 %>%
    mutate(Outcome = gsub("_total", "", outcomes[[out_name]]$total))
}))

all_dppc2$Outcome <- factor(all_dppc2$Outcome, levels = c("PHQ", "GAD", "SWEMWBS"))
all_dppc2 <- all_dppc2 %>%
  mutate(Row = paste(Outcome, Comparison, Timepoint, sep = " | "))

p_dppc2 <- ggplot(all_dppc2,
                    aes(x = dppc2_mean, y = reorder(Row, dppc2_mean),
                        xmin = dppc2_lower, xmax = dppc2_upper,
                        color = Outcome)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_pointrange(size = 0.4, linewidth = 0.6) +
  scale_color_manual(values = c("PHQ" = SHAMIRI_NAVY, "GAD" = SHAMIRI_LILAC,
                                 "SWEMWBS" = SHAMIRI_MAGENTA)) +
  labs(title = "Between-Arm Effect Sizes (dppc2)",
       subtitle = "Positive = intervention better than TAU (PHQ/GAD: reversed; SWEMWBS: raw)",
       x = "dppc2", y = NULL, color = "Outcome") +
  theme(legend.position = "bottom") +
  # FIX TO TR COMMENT: facet the forest by outcome so PHQ / GAD / SWEMWBS each
  # get their own panel; free_y + space = "free" drops the empty rows TR noted.
  facet_grid(rows = vars(Outcome), scales = "free_y", space = "free")

save_plot("05_dppc2_forest_combined.png", p_dppc2,
          width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)
cat("Combined dppc2 forest plot saved.\n")

# =============================================================================
# 5.7 Model Diagnostics (on first imputed dataset)
# =============================================================================
cat("\n=== 5.7 Model diagnostics ===\n")

for (out_name in names(outcomes)) {
  fit1 <- primary_results[[out_name]]$fits[[1]]
  cat(sprintf("\n--- %s diagnostics ---\n", out_name))

  # R² and ICC
  tryCatch({
    r2_vals <- performance::r2(fit1)
    cat("R²:\n")
    print(r2_vals)
  }, error = function(e) cat(sprintf("R² failed: %s\n", conditionMessage(e))))

  tryCatch({
    icc_vals <- performance::icc(fit1)
    cat("ICC:\n")
    print(icc_vals)
  }, error = function(e) cat(sprintf("ICC failed: %s\n", conditionMessage(e))))

  # Random effects variance
  cat("\nRandom effects:\n")
  print(VarCorr(fit1))

  # Singular fit check
  if (isSingular(fit1)) {
    cat("WARNING: Model has singular fit (near-zero random effect variance).\n")
  } else {
    cat("No singular fit detected.\n")
  }

  # Collinearity
  tryCatch({
    vif_check <- performance::check_collinearity(fit1)
    cat("\nCollinearity (VIF):\n")
    print(vif_check)
  }, error = function(e) cat(sprintf("VIF check failed: %s\n", conditionMessage(e))))

  # Residual plots
  tryCatch({
    resid_df <- tibble(
      fitted = fitted(fit1),
      residuals = residuals(fit1)
    )

    p1 <- ggplot(resid_df, aes(x = fitted, y = residuals)) +
      geom_point(alpha = 0.1, size = 0.5, color = SHAMIRI_NAVY) +
      geom_hline(yintercept = 0, linetype = "dashed", color = SHAMIRI_MAGENTA) +
      geom_smooth(method = "loess", color = SHAMIRI_LILAC, se = FALSE, linewidth = 0.5) +
      labs(title = sprintf("%s: Residuals vs Fitted", out_name),
           x = "Fitted values", y = "Residuals")

    p2 <- ggplot(resid_df, aes(sample = residuals)) +
      stat_qq(alpha = 0.1, size = 0.5, color = SHAMIRI_NAVY) +
      stat_qq_line(color = SHAMIRI_MAGENTA) +
      labs(title = sprintf("%s: Q-Q Plot of Residuals", out_name))

    p_diag <- p1 + p2 + plot_layout(ncol = 2)
    save_plot(sprintf("05_diagnostics_%s.png", out_name), p_diag,
              width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)
  }, error = function(e) cat(sprintf("Residual plots failed: %s\n", conditionMessage(e))))
}
cat("Diagnostic plots saved.\n")

# =============================install.packages("broom.mixed")================================================
# Save all results
# =============================================================================
cat("\n=== Saving Step 5 outputs ===\n")

# Save everything except the model fits (too large)
primary_save <- lapply(primary_results, function(x) {
  x$fits <- NULL  # drop model objects to save space
  x
})
primary_save[["manuscript_coefficients"]] <- manuscript_coefficients
saveRDS(primary_save, file.path(DIR_OUTPUT, "step5_primary_results.rds"))

# Also save the model fits separately (for Step 6/7 if needed)
saveRDS(
  lapply(primary_results, function(x) x$fits),
  file.path(DIR_OUTPUT, "step5_model_fits.rds")
)

cat("Step 5 results saved.\n")
cat("\n=== Step 5 Complete ===\n")
