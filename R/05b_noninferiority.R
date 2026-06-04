# =============================================================================
# 05b_noninferiority.R — Shamiri FID 3-Arm RCT: Step 5b TOST Non-Inferiority
# =============================================================================
# Depends on: 05_primary_analyses.R → pooled_contrasts_full.rds
#             06_clinical_subsamples.R → pooled_contrasts_clinical.rds
#             (OR) 03_imputation.R → completed_datasets.rds (direct computation)
#
# Purpose: Formal non-inferiority and equivalence testing (H2) for
#          Decentralized vs. Centralized using TOST with 90% CIs.
#
# NI Margins (literature-aligned, COBRA 50%-of-MCID methodology):
#   PHQ-8:   Δ = 2.0 points  (~54% of MCID 3.7; cf. COBRA Δ=1.9, CALM Δ=2.0)
#   GAD-7:   Δ = 2.0 points  (~50% of MCID 4.0; Toussaint et al. 2020)
# Note: SWEMWBS is tested for superiority only (H4), not non-inferiority.
#
# References:
#   Richards et al. (2016) Lancet — COBRA trial margin methodology
#   Löwe et al. (2004) — PHQ-9 MCID ≈ 5 points (conservative); updated 3.7
#   Toussaint et al. (2020) J Affect Disord — GAD-7 MCID = 4.0
#   Schuirmann (1987) J Pharmacokinet Biopharm — TOST procedure
#   Lakens (2017) Soc Psych Personality Sci — equivalence testing tutorial
#   Mechler et al. (2022) Lancet Digital Health — Swedish NI trial, d = 0.30
#   Singla et al. (2024) Nature Medicine — SUMMIT task-sharing NI trial
# =============================================================================

source(file.path("R", "00_setup.R"))

cat("=== Step 5b: Non-Inferiority & Equivalence Testing (H2) ===\n")

# ---- Load imputed data ----
completed <- readRDS(file.path(DIR_OUTPUT, "completed_datasets.rds"))
cat(sprintf("Loaded %d imputed datasets.\n", length(completed)))

# =============================================================================
# NI MARGINS — Pre-specified, literature-aligned
# =============================================================================

NI_MARGINS <- tibble(
  outcome   = c("PHQ_total", "GAD_total"),
  label     = c("PHQ-8", "GAD-7"),
  delta     = c(2.0, 2.0),
  direction = c("lower_better", "lower_better"),
  mcid_ref  = c("3.7 (Löwe et al.)", "4.0 (Toussaint et al.)"),
  margin_pct_mcid = c("54%", "50%")
)
# Note: SWEMWBS excluded from NI — tested for superiority only (H4)

cat("\nPre-specified non-inferiority margins:\n")
print(NI_MARGINS)

# =============================================================================
# TOST Test Function
# =============================================================================

compute_ni_test <- function(contrast_est, contrast_se, df, delta,
                            direction = c("lower_better", "higher_better")) {
  # contrast_est: pooled estimate for (Decentralized - Centralized)
  # contrast_se:  pooled SE
  # df:           Barnard-Rubin adjusted df
  # delta:        pre-specified NI margin (positive value)
  # direction:    "lower_better" (PHQ, GAD) or "higher_better" (SWEMWBS)

  direction <- match.arg(direction)
  t_90 <- qt(0.95, df = df)   # 90% two-sided = one-sided 95%
  t_95 <- qt(0.975, df = df)  # 95% two-sided

  ci90_lo <- contrast_est - t_90 * contrast_se
  ci90_hi <- contrast_est + t_90 * contrast_se
  ci95_lo <- contrast_est - t_95 * contrast_se
  ci95_hi <- contrast_est + t_95 * contrast_se

  if (direction == "lower_better") {
    # For PHQ/GAD: lower = better, so Dec being HIGHER is bad
    # NI: upper 90% CI < +delta (Dec not meaningfully worse)
    NI  <- ci90_hi < delta
    EQ  <- ci90_lo > -delta & ci90_hi < delta
    # One-sided test: H0: (Dec - Cen) >= delta vs H1: (Dec - Cen) < delta
    t_stat <- (delta - contrast_est) / contrast_se
  } else {
    # For SWEMWBS: higher = better, so Dec being LOWER is bad
    # NI: lower 90% CI > -delta (Dec not meaningfully worse)
    NI  <- ci90_lo > -delta
    EQ  <- ci90_lo > -delta & ci90_hi < delta
    # One-sided test: H0: (Dec - Cen) <= -delta vs H1: (Dec - Cen) > -delta
    t_stat <- (contrast_est - (-delta)) / contrast_se
  }

  p_ni <- pt(t_stat, df = df, lower.tail = FALSE)

  list(
    est = contrast_est, se = contrast_se, df = df,
    ci90 = c(ci90_lo, ci90_hi),
    ci95 = c(ci95_lo, ci95_hi),
    delta = delta, direction = direction,
    p_ni = p_ni,
    NI_established = NI,
    EQ_established = EQ
  )
}

# =============================================================================
# Compute Contrasts from Imputed Data (Dec - Cen)
# =============================================================================

cat("\n=== Computing Decentralized vs. Centralized contrasts ===\n")

outcomes <- list(
  PHQ_total     = list(baseline = "Baseline_PHQ", direction = "lower_better", delta = 2.0),
  GAD_total     = list(baseline = "Baseline_GAD", direction = "lower_better", delta = 2.0)
)
# SWEMWBS excluded from NI testing — assessed for superiority only (H4)

timepoints <- c("Endpoint", "1-Month FU")

# Function to extract Dec-Cen contrast from a single imputed dataset
get_dec_vs_cen_contrast <- function(dat, outcome_var, baseline_var, tp) {
  # Filter to relevant timepoints (Baseline + target)
  sub <- dat %>% filter(Time %in% c("Baseline", tp))

  # Fit the LMM (same as Step 5)
  f <- as.formula(paste0(
    outcome_var, " ~ Time * Condition + ", baseline_var,
    " + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)"
  ))

  fit <- tryCatch(
    lme4::lmer(f, data = sub, REML = TRUE,
               control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000))),
    error = function(e) NULL
  )

  if (is.null(fit)) return(list(est = NA_real_, se = NA_real_, df = NA_real_))

  # Extract Dec vs Cen contrast at the target timepoint
  emm <- tryCatch(
    emmeans::emmeans(fit, ~ Condition | Time, at = list(Time = tp)),
    error = function(e) NULL
  )

  if (is.null(emm)) return(list(est = NA_real_, se = NA_real_, df = NA_real_))

  # Contrast: Decentralized - Centralized
  contr <- emmeans::contrast(emm, method = list("Dec - Cen" = c(-1, 1, 0)))
  s <- summary(contr)

  list(est = s$estimate, se = s$SE, df = s$df)
}

# Same for clinical subsample — OUTCOME-SPECIFIC subsamples
# PHQ_total → baseline PHQ ≥ 10; GAD_total → baseline GAD ≥ 10
get_dec_vs_cen_contrast_clinical <- function(dat, outcome_var, baseline_var, tp) {
  baseline_dat <- dat %>% filter(Time == "Baseline")

  # Outcome-specific subsample selection
  if (outcome_var == "PHQ_total") {
    elevated_ids <- baseline_dat$Participant_ID[
      baseline_dat$PHQ_total >= 10 & !is.na(baseline_dat$PHQ_total)
    ]
  } else if (outcome_var == "GAD_total") {
    elevated_ids <- baseline_dat$Participant_ID[
      baseline_dat$GAD_total >= 10 & !is.na(baseline_dat$GAD_total)
    ]
  } else {
    # Fallback: either-elevated (should not be reached for NI — only PHQ/GAD tested)
    elevated_ids <- baseline_dat$Participant_ID[
      (baseline_dat$PHQ_total >= 10 | baseline_dat$GAD_total >= 10) &
        (!is.na(baseline_dat$PHQ_total) | !is.na(baseline_dat$GAD_total))
    ]
  }

  sub <- dat %>%
    filter(Participant_ID %in% elevated_ids) %>%
    filter(Time %in% c("Baseline", tp))

  if (nrow(sub) < 50) return(list(est = NA_real_, se = NA_real_, df = NA_real_))

  # NOTE: Baseline score NOT included for clinical subsamples (range restriction
  # from elevation threshold makes baseline covariate partially collinear).
  f <- as.formula(paste0(
    outcome_var, " ~ Time * Condition",
    " + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)"
  ))

  fit <- tryCatch(
    lme4::lmer(f, data = sub, REML = TRUE,
               control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000))),
    error = function(e) NULL
  )

  if (is.null(fit)) return(list(est = NA_real_, se = NA_real_, df = NA_real_))

  emm <- tryCatch(
    emmeans::emmeans(fit, ~ Condition | Time, at = list(Time = tp)),
    error = function(e) NULL
  )

  if (is.null(emm)) return(list(est = NA_real_, se = NA_real_, df = NA_real_))

  contr <- emmeans::contrast(emm, method = list("Dec - Cen" = c(-1, 1, 0)))
  s <- summary(contr)

  list(est = s$estimate, se = s$SE, df = s$df)
}

# =============================================================================
# Pool contrasts via Rubin's rules and apply TOST
# =============================================================================

pool_and_tost <- function(contrast_list, delta, direction) {
  # Extract estimates and SEs
  ests <- sapply(contrast_list, function(x) x$est)
  ses  <- sapply(contrast_list, function(x) x$se)

  # Remove NAs
  valid <- !is.na(ests) & !is.na(ses)
  ests <- ests[valid]
  ses  <- ses[valid]
  m <- length(ests)

  if (m < 2) return(NULL)

  # Rubin's rules
  qbar <- mean(ests)                      # pooled estimate
  ubar <- mean(ses^2)                     # within-imputation variance
  b    <- var(ests)                        # between-imputation variance
  t_total <- ubar + (1 + 1/m) * b        # total variance
  se_pooled <- sqrt(t_total)

  # Barnard-Rubin df
  r <- (1 + 1/m) * b / ubar
  df_old <- (m - 1) * (1 + 1/r)^2
  # Simplified Barnard-Rubin
  df_obs <- mean(sapply(contrast_list[valid], function(x) x$df), na.rm = TRUE)
  if (is.na(df_obs) || df_obs <= 0) df_obs <- 100
  df_adj <- 1 / (1/df_old + 1/df_obs)

  # FMI
  fmi <- (b + b/m) / t_total

  # Run TOST
  ni <- compute_ni_test(qbar, se_pooled, df_adj, delta, direction)
  ni$fmi <- fmi
  ni$m_valid <- m
  ni
}

# =============================================================================
# Run TOST for both populations
# =============================================================================

ni_results <- list()

for (pop in c("full", "clinical")) {
  cat(sprintf("\n=== %s sample ===\n", tools::toTitleCase(pop)))

  for (out_name in names(outcomes)) {
    out_info <- outcomes[[out_name]]

    for (tp in timepoints) {
      cat(sprintf("  %s at %s... ", out_name, tp))

      # Get contrasts from each imputation
      contrasts <- lapply(completed, function(dat) {
        if (pop == "full") {
          get_dec_vs_cen_contrast(dat, out_name, out_info$baseline, tp)
        } else {
          get_dec_vs_cen_contrast_clinical(dat, out_name, out_info$baseline, tp)
        }
      })

      # Pool and test
      result <- pool_and_tost(contrasts, out_info$delta, out_info$direction)

      if (!is.null(result)) {
        cat(sprintf("Est = %.2f [90%% CI: %.2f, %.2f], NI = %s, EQ = %s\n",
                    result$est, result$ci90[1], result$ci90[2],
                    ifelse(result$NI_established, "YES", "no"),
                    ifelse(result$EQ_established, "YES", "no")))

        key <- paste(pop, out_name, tp, sep = "_")
        ni_results[[key]] <- tibble(
          Population = pop,
          Outcome = out_name,
          Label = NI_MARGINS$label[NI_MARGINS$outcome == out_name],
          Timepoint = tp,
          Estimate = result$est,
          SE = result$se,
          df = result$df,
          CI90_lo = result$ci90[1],
          CI90_hi = result$ci90[2],
          CI95_lo = result$ci95[1],
          CI95_hi = result$ci95[2],
          Delta = result$delta,
          Direction = result$direction,
          p_NI = result$p_ni,
          NI = result$NI_established,
          EQ = result$EQ_established,
          FMI = result$fmi
        )
      } else {
        cat("FAILED (insufficient valid imputations)\n")
      }
    }
  }
}

ni_table <- bind_rows(ni_results)

# =============================================================================
# NI Decision Table
# =============================================================================

cat("\n=== Non-Inferiority Decision Table ===\n")

decision_table <- ni_table %>%
  mutate(
    `Est (Dec−Cen)` = sprintf("%.2f", Estimate),
    `90% CI` = sprintf("[%.2f, %.2f]", CI90_lo, CI90_hi),
    `95% CI` = sprintf("[%.2f, %.2f]", CI95_lo, CI95_hi),
    `p (NI)` = sprintf("%.3f", p_NI),
    `NI?` = ifelse(NI, "YES", "no"),
    `EQ?` = ifelse(EQ, "YES", "no")
  ) %>%
  select(Population, Label, Timepoint, `Est (Dec−Cen)`, `90% CI`, `95% CI`,
         Delta, `p (NI)`, `NI?`, `EQ?`)

print(decision_table, n = Inf, width = Inf)

# =============================================================================
# Manuscript-Ready TOST Inline Text
# =============================================================================
cat("\n=== Manuscript inline TOST output ===\n")

ni_manuscript <- ni_table %>%
  mutate(
    inline_text = sprintf(
      "%s %s (%s): Dec\u2013Cen difference = %.2f, 90%% CI [%.2f, %.2f], \u0394 = %.1f, p(NI) = %.3f → %s%s",
      Label, Timepoint, Population,
      Estimate, CI90_lo, CI90_hi, Delta, p_NI,
      ifelse(NI, "NI established", "NI not established"),
      ifelse(EQ, " (equivalence also established)", "")
    )
  )

for (i in seq_len(nrow(ni_manuscript))) {
  cat(sprintf("  %s\n", ni_manuscript$inline_text[i]))
}

# Summary for full-sample primary NI results
cat("\n--- Full-sample NI summary for manuscript ---\n")
full_ni <- ni_table %>% filter(Population == "full")
all_ni_pass <- all(full_ni$NI)
cat(sprintf("All full-sample NI tests passed: %s\n", ifelse(all_ni_pass, "YES", "NO")))
cat(sprintf("Number of tests: %d | NI established: %d | EQ established: %d\n",
            nrow(full_ni), sum(full_ni$NI), sum(full_ni$EQ)))

# Maximum upper 90% CI (closest to margin)
worst_case <- full_ni %>% arrange(desc(CI90_hi)) %>% slice(1)
cat(sprintf("Tightest margin: %s at %s, upper 90%% CI = %.2f vs \u0394 = %.1f (headroom = %.2f)\n",
            worst_case$Label, worst_case$Timepoint,
            worst_case$CI90_hi, worst_case$Delta,
            worst_case$Delta - worst_case$CI90_hi))

# =============================================================================
# Equivalence Plot (Forest Plot with NI Zone)
# =============================================================================

cat("\n=== Generating equivalence plots ===\n")

for (pop in c("full", "clinical")) {
  plot_data <- ni_table %>% filter(Population == pop)

  if (nrow(plot_data) == 0) next

  plot_data <- plot_data %>%
    mutate(
      row_label = paste(Label, "—", Timepoint),
      row_label = factor(row_label, levels = rev(row_label)),
      verdict = case_when(
        EQ ~ "Equivalent",
        NI ~ "Non-inferior",
        TRUE ~ "Inconclusive"
      )
    )

  # Determine x-axis range
  x_min <- min(c(plot_data$CI95_lo, -max(plot_data$Delta))) - 0.5
  x_max <- max(c(plot_data$CI95_hi, max(plot_data$Delta))) + 0.5

  p <- ggplot(plot_data, aes(y = row_label)) +
    # Equivalence zone (shaded)
    geom_rect(
      aes(xmin = -Delta, xmax = Delta, ymin = -Inf, ymax = Inf),
      fill = "#E8F5E9", alpha = 0.3
    ) +
    # NI boundary lines
    geom_vline(xintercept = 0, linetype = "solid", color = "grey50", linewidth = 0.3) +
    # 95% CI (thin bar)
    geom_segment(
      aes(x = CI95_lo, xend = CI95_hi, y = row_label, yend = row_label),
      linewidth = 0.8, color = "grey60"
    ) +
    # 90% CI (thick bar)
    geom_segment(
      aes(x = CI90_lo, xend = CI90_hi, y = row_label, yend = row_label),
      linewidth = 2.5, color = SHAMIRI_LILAC
    ) +
    # Point estimate
    geom_point(aes(x = Estimate), size = 3, shape = 18, color = SHAMIRI_NAVY) +
    # Verdict label
    geom_text(aes(x = x_max - 0.3, label = verdict),
              size = 2.8, hjust = 1, fontface = "bold",
              color = ifelse(plot_data$EQ, "#2E7D32",
                             ifelse(plot_data$NI, "#1565C0", "#C62828"))) +
    # NI margin labels
    annotate("text", x = max(plot_data$Delta), y = 0.4,
             label = paste0("+Δ = ", max(plot_data$Delta)),
             size = 2.5, color = "grey40", vjust = -0.5) +
    annotate("text", x = -max(plot_data$Delta), y = 0.4,
             label = paste0("−Δ = −", max(plot_data$Delta)),
             size = 2.5, color = "grey40", vjust = -0.5) +
    labs(
      title = sprintf("Non-Inferiority: Decentralized vs. Centralized (%s sample)",
                      tools::toTitleCase(pop)),
      subtitle = "TOST procedure | Thick bar = 90% CI, Thin bar = 95% CI, Green zone = equivalence region",
      x = "Difference (Decentralized − Centralized)",
      y = NULL
    ) +
    coord_cartesian(xlim = c(x_min, x_max))

  save_plot(sprintf("05b_equivalence_%s.png", pop), p,
            width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)
}

cat("Equivalence plots saved.\n")

# =============================================================================
# Forest Plot Data Table (for export)
# =============================================================================
cat("\n=== Forest plot data table ===\n")

forest_plot_data <- ni_table %>%
  mutate(
    Row_Label = paste(Label, "\u2014", Timepoint),
    Verdict = case_when(
      EQ ~ "Equivalent",
      NI ~ "Non-inferior",
      TRUE ~ "Inconclusive"
    ),
    `Est (Dec-Cen)` = sprintf("%.2f", Estimate),
    `90% CI` = sprintf("[%.2f, %.2f]", CI90_lo, CI90_hi),
    `95% CI` = sprintf("[%.2f, %.2f]", CI95_lo, CI95_hi)
  ) %>%
  select(Population, Row_Label, Label, Timepoint,
         Estimate, CI90_lo, CI90_hi, CI95_lo, CI95_hi,
         Delta, Verdict,
         `Est (Dec-Cen)`, `90% CI`, `95% CI`)

cat("Forest plot data:\n")
print(forest_plot_data, n = Inf, width = Inf)

# =============================================================================
# Save all results
# =============================================================================

cat("\n=== Saving Step 5b outputs ===\n")

saveRDS(list(
  ni_table        = ni_table,
  decision_table  = decision_table,
  ni_margins      = NI_MARGINS,
  ni_manuscript   = ni_manuscript,
  forest_plot_data = forest_plot_data,
  ni_function     = compute_ni_test
), file.path(DIR_OUTPUT, "step5b_ni_results.rds"))

cat("Step 5b results saved.\n")
cat("\n=== Step 5b Complete ===\n")
