# =============================================================================
# 06_clinical_subsamples.R — Shamiri FID 3-Arm RCT: Step 6 Clinical Subsamples
# =============================================================================
# Depends on: 03_imputation.R → completed_datasets.rds, imp_mice_object.rds
# =============================================================================

source(file.path("R", "00_setup.R"))

cat("=== Step 6: Clinical Subsample Analyses ===\n")

# ---- emmeans note ----
# Asymptotic CIs used (n > 3000); column names normalised below.

# ---- Load imputed data ----
completed <- readRDS(file.path(DIR_OUTPUT, "completed_datasets.rds"))
imp       <- readRDS(file.path(DIR_OUTPUT, "imp_mice_object.rds"))
cat(sprintf("Loaded %d imputed datasets.\n", length(completed)))

time_weeks <- c("Baseline" = 0, "Midpoint" = 2, "Endpoint" = 4, "1-Month FU" = 8)

# =============================================================================
# 6.1 Subsample Definitions — OUTCOME-SPECIFIC
# =============================================================================
# Design note: Each outcome is analysed within its OWN clinically elevated
# subsample, not a single combined subsample applied uniformly.
#   PHQ-8 analyses  → participants with baseline PHQ-8 ≥ 10
#   GAD-7 analyses  → participants with baseline GAD-7 ≥ 10
#   SWEMWBS analyses → participants with baseline PHQ ≥ 10 OR GAD ≥ 10
# This ensures each analysis captures the population most relevant to that
# outcome and avoids diluting effects with non-symptomatic participants.
# =============================================================================

subsample_defs <- list(
  PHQ_elevated = list(
    criterion = function(dat) dat$PHQ_total[dat$Time == "Baseline"] >= 10,
    outcome   = "PHQ_total",
    baseline  = "Baseline_PHQ",
    label     = "PHQ ≥ 10 (outcome-specific)",
    direction = "lower_better"
  ),
  GAD_elevated = list(
    criterion = function(dat) dat$GAD_total[dat$Time == "Baseline"] >= 10,
    outcome   = "GAD_total",
    baseline  = "Baseline_GAD",
    label     = "GAD ≥ 10 (outcome-specific)",
    direction = "lower_better"
  ),
  Either_elevated_SWEMWBS = list(
    criterion = function(dat) {
      bl <- dat[dat$Time == "Baseline", ]
      (bl$PHQ_total >= 10) | (bl$GAD_total >= 10)
    },
    outcome   = "SWEMWBS_total",
    baseline  = "Baseline_SWEMWBS",
    label     = "PHQ ≥ 10 or GAD ≥ 10 (for wellbeing)",
    direction = "higher_better"
  )
)

# =============================================================================
# 6.2–6.3 Subsample Filtering + Model Fitting (lapply + as.mira)
# =============================================================================

subsample_results <- list()

for (sub_name in names(subsample_defs)) {
  sub_def <- subsample_defs[[sub_name]]
  cat(sprintf("\n\n========== %s (%s) ==========\n", sub_name, sub_def$label))

  # --- Track subsample sizes across imputations ---
  sub_sizes <- numeric(length(completed))

  for (m_idx in seq_along(completed)) {
    dat_m <- completed[[m_idx]]
    baseline_m <- dat_m %>% filter(Time == "Baseline")

    # Identify elevated participants
    elevated_flag <- sub_def$criterion(dat_m)
    elevated_ids  <- baseline_m$Participant_ID[elevated_flag & !is.na(elevated_flag)]
    sub_sizes[m_idx] <- length(elevated_ids)
  }

  cat(sprintf("Subsample size across imputations: median = %.0f, range = %d–%d, IQR = %.0f–%.0f\n",
              median(sub_sizes), min(sub_sizes), max(sub_sizes),
              quantile(sub_sizes, 0.25), quantile(sub_sizes, 0.75)))

  # --- Outcome-specific: each subsample models exactly one outcome ---
  out_key <- if (sub_name == "PHQ_elevated") "PHQ" else
    if (sub_name == "GAD_elevated") "GAD" else
      if (sub_name == "Either_elevated_SWEMWBS") "SWEM" else sub_name
  outcome_list <- list()
  outcome_list[[out_key]] <- list(
    total     = sub_def$outcome,
    baseline  = sub_def$baseline,
    direction = sub_def$direction
  )

  sub_result <- list(sub_sizes = sub_sizes)

  for (out_key in names(outcome_list)) {
    out_info <- outcome_list[[out_key]]
    cat(sprintf("\n--- %s: %s ---\n", sub_name, out_key))

    # NOTE: Baseline score NOT included as covariate in clinical subsamples.
    # The subsample is already restricted to elevated participants (e.g. PHQ >= 10),
    # so baseline has truncated variance and is partially collinear with selection.
    formula_str <- sprintf(
      "%s ~ Time * Condition + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
      out_info$total
    )
    form <- as.formula(formula_str)

    # Fit model per imputation using lapply
    fits <- lapply(seq_along(completed), function(m) {
      dat_m <- completed[[m]]
      baseline_m <- dat_m %>% filter(Time == "Baseline")

      # Filter to elevated participants
      elevated_flag <- sub_def$criterion(dat_m)
      elevated_ids  <- baseline_m$Participant_ID[elevated_flag & !is.na(elevated_flag)]
      sub_m <- dat_m %>% filter(Participant_ID %in% elevated_ids)

      tryCatch({
        lmer(form, data = sub_m, REML = TRUE,
             control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
      }, error = function(e) {
        cat(sprintf("  Imp %d: model failed (%s)\n", m, conditionMessage(e)))
        NULL
      })
    })

    fits <- Filter(Negate(is.null), fits)
    cat(sprintf("  Successful fits: %d / %d\n", length(fits), length(completed)))

    if (length(fits) < 5) {
      cat("  WARNING: Too few successful fits for reliable pooling.\n")
      next
    }

    # Pool via Rubin's rules
    mira_obj <- mice::as.mira(fits)
    pooled   <- mice::pool(mira_obj)
    pooled_summary <- summary(pooled, conf.int = TRUE, conf.level = 0.95)

    cat(sprintf("\n%s/%s: Pooled fixed effects:\n", sub_name, out_key))
    print(pooled_summary)

    # EMMs
    emm_list <- lapply(fits, function(fit) {
      tryCatch({
        em <- emmeans(fit, ~ Time | Condition)
        emdf <- as.data.frame(em)
        if ("asymp.LCL" %in% names(emdf)) {
          emdf <- emdf %>% rename(lower.CL = asymp.LCL, upper.CL = asymp.UCL)
        }
        emdf
      }, error = function(e) NULL)
    })
    emm_list <- Filter(Negate(is.null), emm_list)

    # Pool EMMs across imputations using full Rubin's rules
    # (replaces previous mean-of-means / mean-of-CIs averaging).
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

    cat(sprintf("\n%s/%s: Pooled EMMs:\n", sub_name, out_key))
    print(emm_pooled)

    # Pairwise contrasts
    contrast_list <- lapply(fits, function(fit) {
      tryCatch({
        em <- emmeans(fit, ~ Condition | Time)
        contr <- pairs(em, adjust = "none")
        as.data.frame(contr)
      }, error = function(e) NULL)
    })
    contrast_list <- Filter(Negate(is.null), contrast_list)

    # Pool pairwise contrasts via full Rubin's rules; df from per-imputation
    # emmeans output feeds the Barnard-Rubin combination (replaces the
    # previous hardcoded df = 500 approximation).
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

    cat(sprintf("\n%s/%s: Pairwise contrasts (FDR-adjusted):\n", sub_name, out_key))
    print(contrasts_pooled)

    # Within-arm pre-post effect sizes within the clinical subsample
    # (SAP §5.7: (M_t − M_BL) / SD_BL, computed per arm × timepoint per imp).
    # Per-imputation analytic SE (Hedges-Olkin) feeds Rubin's rules pooling
    # so CIs reflect both within-imputation sampling variance and
    # between-imputation variance.
    within_es <- lapply(seq_along(completed), function(m) {
      dat_m <- completed[[m]]
      baseline_m <- dat_m %>% filter(Time == "Baseline")
      elevated_flag <- sub_def$criterion(dat_m)
      elevated_ids  <- baseline_m$Participant_ID[elevated_flag & !is.na(elevated_flag)]
      sub_m <- dat_m %>% filter(Participant_ID %in% elevated_ids)

      results <- list()
      for (cond in c("Centralized", "Decentralized", "TAU")) {
        bl_scores <- sub_m %>%
          filter(Time == "Baseline", Condition == cond) %>%
          pull(!!sym(out_info$total))
        sd_bl <- sd(bl_scores, na.rm = TRUE)
        n_bl  <- sum(!is.na(bl_scores))
        if (is.na(sd_bl) || sd_bl == 0) next

        for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
          tp_scores <- sub_m %>%
            filter(Time == tp, Condition == cond) %>%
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

    # Pool d via Rubin's rules
    within_es_pooled <- bind_rows(within_es) %>%
      group_by(Condition, Timepoint) %>%
      group_modify(~ pool_rubin(estimates = .x$d, ses = .x$d_se)) %>%
      ungroup() %>%
      rename(d_mean  = estimate,
             d_se    = se,
             d_lower = lower,
             d_upper = upper)

    cat(sprintf("\n%s/%s: Within-arm effect sizes:\n", sub_name, out_key))
    print(within_es_pooled)

    # Between-arm controlled effect sizes (dppc2; Morris 2008) within the
    # outcome-specific clinical subsample. TAU is restricted to participants
    # who also meet the elevation criterion so the comparator is the same
    # elevated population. Pooled baseline SD is taken across all three arms
    # within the clinical subsample (truncated baseline variance is the
    # appropriate denominator for effect sizes interpreted within this
    # population). Per-imputation analytic SE feeds Rubin's rules pooling.
    dppc2_list <- lapply(seq_along(completed), function(m) {
      dat_m <- completed[[m]]
      baseline_m <- dat_m %>% filter(Time == "Baseline")
      elevated_flag <- sub_def$criterion(dat_m)
      elevated_ids  <- baseline_m$Participant_ID[elevated_flag & !is.na(elevated_flag)]
      sub_m <- dat_m %>% filter(Participant_ID %in% elevated_ids)

      bl_all <- sub_m %>% filter(Time == "Baseline") %>% pull(!!sym(out_info$total))
      sd_pooled_bl <- sd(bl_all, na.rm = TRUE)
      if (is.na(sd_pooled_bl) || sd_pooled_bl == 0) return(NULL)

      results <- list()
      for (cond in c("Centralized", "Decentralized")) {
        for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
          # Delta intervention (clinical subsample, this arm)
          bl_int <- sub_m %>% filter(Time == "Baseline", Condition == cond) %>%
            pull(!!sym(out_info$total))
          tp_int <- sub_m %>% filter(Time == tp, Condition == cond) %>%
            pull(!!sym(out_info$total))
          n_int  <- min(sum(!is.na(bl_int)), sum(!is.na(tp_int)))
          if (n_int < 2) next
          delta_int <- mean(tp_int, na.rm = TRUE) - mean(bl_int, na.rm = TRUE)

          # Delta TAU (clinical subsample, TAU)
          bl_tau <- sub_m %>% filter(Time == "Baseline", Condition == "TAU") %>%
            pull(!!sym(out_info$total))
          tp_tau <- sub_m %>% filter(Time == tp, Condition == "TAU") %>%
            pull(!!sym(out_info$total))
          n_tau  <- min(sum(!is.na(bl_tau)), sum(!is.na(tp_tau)))
          if (n_tau < 2) next
          delta_tau <- mean(tp_tau, na.rm = TRUE) - mean(bl_tau, na.rm = TRUE)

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
    dppc2_list <- Filter(Negate(is.null), dppc2_list)

    # Pool dppc2 via Rubin's rules; falls back to NA-filled tibble for any
    # cell where fewer than two imputations produced a valid estimate.
    dppc2_pooled <- if (length(dppc2_list) > 0) {
      bind_rows(dppc2_list) %>%
        group_by(Comparison, Timepoint) %>%
        group_modify(~ pool_rubin(estimates = .x$dppc2, ses = .x$dppc2_se)) %>%
        ungroup() %>%
        rename(dppc2_mean  = estimate,
               dppc2_se    = se,
               dppc2_lower = lower,
               dppc2_upper = upper)
    } else {
      tibble::tibble(
        Comparison = character(), Timepoint = character(),
        dppc2_mean = numeric(), dppc2_se = numeric(), df = numeric(),
        dppc2_lower = numeric(), dppc2_upper = numeric(),
        t = numeric(), p = numeric(), fmi = numeric(), m = integer()
      )
    }

    cat(sprintf("\n%s/%s: Between-arm controlled effect sizes (dppc2):\n",
                sub_name, out_key))
    print(dppc2_pooled)

    # Trajectory plot
    emm_plot_data <- emm_pooled %>%
      mutate(Week = time_weeks[as.character(Time)])

    p <- ggplot(emm_plot_data, aes(x = Week, y = emmean, color = Condition, group = Condition)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 2.5) +
      geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                    width = 0.3, linewidth = 0.5) +
      scale_color_shamiri +
      scale_x_continuous(breaks = c(0, 2, 4, 8),
                         labels = c("0\n(BL)", "2\n(Mid)", "4\n(End)", "8\n(FU)")) +
      labs(title = sprintf("%s: %s EMM Trajectories (%s)",
                           out_key, sub_def$label,
                           gsub("_total", "", out_info$total)),
           subtitle = sprintf("Clinical subsample (n ≈ %d)", round(median(sub_sizes))),
           x = "Weeks Since Baseline", y = "Estimated Marginal Mean",
           color = "Condition")

    save_plot(sprintf("06_emm_%s_%s.png", sub_name, out_key), p,
              width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)

    sub_result[[out_key]] <- list(
      pooled_summary   = pooled_summary,
      emm_pooled       = emm_pooled,
      contrasts_pooled = contrasts_pooled,
      within_es        = within_es_pooled,
      dppc2            = dppc2_pooled
    )
  }

  subsample_results[[sub_name]] <- sub_result
}

# =============================================================================
# 6.4 Clinical Significance Rates
# =============================================================================
cat("\n\n=== 6.4 Clinical significance rates ===\n")

# Definitions of clinically meaningful improvement
improvement_defs <- list(
  Standard    = list(reduction_pct = 0.50, max_final = 9, label = "≥50% reduction & final ≤ 9"),
  RCSC        = list(reduction_abs = 5,    max_final = 9, label = "≥5-point reduction & final ≤ 9"),
  Liberal_25  = list(reduction_pct = 0.25, max_final = 9, label = "≥25% reduction & final ≤ 9")
)

for (scale in c("PHQ", "GAD")) {
  total_var <- paste0(if (scale == "PHQ") "PHQ_total" else "GAD_total")
  bl_var    <- paste0("Baseline_", scale)

  cat(sprintf("\n--- %s clinical improvement rates ---\n", scale))

  for (def_name in names(improvement_defs)) {
    def <- improvement_defs[[def_name]]
    cat(sprintf("\n  %s (%s):\n", def_name, def$label))

    rates_per_imp <- lapply(seq_along(completed), function(m) {
      dat_m <- completed[[m]]
      baseline_m <- dat_m %>% filter(Time == "Baseline")

      # Identify elevated
      elev_ids <- baseline_m$Participant_ID[baseline_m[[total_var]] >= 10 &
                                              !is.na(baseline_m[[total_var]])]

      results <- list()
      for (tp in c("Endpoint", "1-Month FU")) {
        for (cond in c("Centralized", "Decentralized", "TAU")) {
          sub <- dat_m %>%
            filter(Participant_ID %in% elev_ids, Time == tp, Condition == cond)

          bl_scores <- baseline_m %>%
            filter(Participant_ID %in% sub$Participant_ID) %>%
            pull(!!sym(total_var))

          final_scores <- sub[[total_var]]
          n_sub <- length(final_scores)

          if (n_sub == 0) next

          # Match baseline to final
          bl_matched <- baseline_m %>%
            filter(Participant_ID %in% sub$Participant_ID) %>%
            arrange(Participant_ID) %>%
            pull(!!sym(total_var))
          final_matched <- sub %>%
            arrange(Participant_ID) %>%
            pull(!!sym(total_var))

          # Apply criterion
          if (!is.null(def$reduction_pct)) {
            improved <- (bl_matched - final_matched) >= (def$reduction_pct * bl_matched) &
              final_matched <= def$max_final
          } else {
            improved <- (bl_matched - final_matched) >= def$reduction_abs &
              final_matched <= def$max_final
          }

          results[[paste(cond, tp, sep = "_")]] <- tibble(
            Condition = cond, Timepoint = tp,
            n = n_sub, n_improved = sum(improved, na.rm = TRUE),
            rate = n_improved / n_sub, imp = m
          )
        }
      }
      bind_rows(results)
    })

    rates_pooled <- bind_rows(rates_per_imp) %>%
      group_by(Condition, Timepoint) %>%
      summarise(
        mean_n    = round(mean(n)),
        # Logit-transform pooling for proportions
        mean_rate = mean(rate, na.rm = TRUE),
        se_rate   = sd(rate, na.rm = TRUE),
        ci_lower  = pmax(0, mean_rate - 1.96 * se_rate),
        ci_upper  = pmin(1, mean_rate + 1.96 * se_rate),
        .groups   = "drop"
      ) %>%
      mutate(
        rate_pct = round(100 * mean_rate, 2),
        ci_lower_pct = round(100 * ci_lower, 2),
        ci_upper_pct = round(100 * ci_upper, 2)
      )

    print(rates_pooled %>% select(Condition, Timepoint, mean_n, rate_pct, ci_lower_pct, ci_upper_pct))
  }
}

# =============================================================================
# Save all results
# =============================================================================
cat("\n=== Saving Step 6 outputs ===\n")

saveRDS(subsample_results, file.path(DIR_OUTPUT, "step6_clinical_results.rds"))

# --- Also export human-readable CSVs of the key clinical effect sizes ---
# (within-arm pre-post d and between-arm dppc2), flattened across subsamples.
# These mirror the contents of step6_clinical_results.rds in plain text so the
# clinical H1 effect sizes can be inspected without loading the .rds in R.
within_export <- list()
dppc2_export  <- list()
for (sub_name in names(subsample_results)) {
  sub_result <- subsample_results[[sub_name]]
  for (out_key in setdiff(names(sub_result), "sub_sizes")) {
    res <- sub_result[[out_key]]
    if (!is.null(res$within_es) && nrow(res$within_es) > 0) {
      within_export[[paste(sub_name, out_key)]] <-
        res$within_es %>% mutate(Subsample = sub_name, Outcome = out_key, .before = 1)
    }
    if (!is.null(res$dppc2) && nrow(res$dppc2) > 0) {
      dppc2_export[[paste(sub_name, out_key)]] <-
        res$dppc2 %>% mutate(Subsample = sub_name, Outcome = out_key, .before = 1)
    }
  }
}
if (length(within_export) > 0) {
  write.csv(bind_rows(within_export),
            file.path(DIR_OUTPUT, "step6_within_es.csv"), row.names = FALSE)
  cat("Wrote step6_within_es.csv\n")
}
if (length(dppc2_export) > 0) {
  write.csv(bind_rows(dppc2_export),
            file.path(DIR_OUTPUT, "step6_dppc2.csv"), row.names = FALSE)
  cat("Wrote step6_dppc2.csv\n")
}

cat("Step 6 results saved.\n")
cat("\n=== Step 6 Complete ===\n")
