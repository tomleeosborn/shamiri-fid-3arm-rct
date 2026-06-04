# =============================================================================
# 07_sensitivity.R — Shamiri FID 3-Arm RCT: Step 7 Sensitivity & Robustness
# =============================================================================
# Depends on: 01_data_cleaning.R → AnansiTrial2_cleaned.rds
#             03_imputation.R     → completed_datasets.rds, imp_mice_object.rds
#             05_primary_analyses.R → step5_primary_results.rds
# =============================================================================

source(file.path("R", "00_setup.R"))

cat("=== Step 7: Sensitivity & Robustness Analyses ===\n")

# ---- emmeans note ----
# Asymptotic CIs used (n > 3000); column names normalised below.

# ---- Load data ----
df_clean  <- readRDS(file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.rds"))
completed <- readRDS(file.path(DIR_OUTPUT, "completed_datasets.rds"))
imp       <- readRDS(file.path(DIR_OUTPUT, "imp_mice_object.rds"))

# Load Step 5 results for comparison
primary_results <- readRDS(file.path(DIR_OUTPUT, "step5_primary_results.rds"))

cat(sprintf("Loaded cleaned data: %d rows\n", nrow(df_clean)))
cat(sprintf("Loaded %d imputed datasets\n", length(completed)))

# ---- Create baseline score columns in df_clean ----
# These are created during imputation (03) but don't exist in the cleaned data.
# Needed for complete-case and spillover analyses.
baseline_scores <- df_clean %>%
  filter(Time == "Baseline") %>%
  select(Participant_ID,
         Baseline_PHQ     = PHQ_total,
         Baseline_GAD     = GAD_total,
         Baseline_SWEMWBS = SWEMWBS_total)

df_clean <- df_clean %>%
  left_join(baseline_scores, by = "Participant_ID")

cat(sprintf("Added baseline score columns to df_clean.\n"))

time_weeks <- c("Baseline" = 0, "Midpoint" = 2, "Endpoint" = 4, "1-Month FU" = 8)

outcomes <- list(
  PHQ  = list(total = "PHQ_total",     baseline = "Baseline_PHQ",     direction = "lower_better"),
  GAD  = list(total = "GAD_total",     baseline = "Baseline_GAD",     direction = "lower_better"),
  SWEM = list(total = "SWEMWBS_total", baseline = "Baseline_SWEMWBS", direction = "higher_better")
)

sensitivity_results <- list()

# =============================================================================
# 7.1 Complete-Case Analysis (No Imputation)
# =============================================================================
cat("\n=== 7.1 Complete-case analysis ===\n")

cc_results <- list()

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n--- %s: Complete-case ---\n", out_name))

  # Filter to rows with non-missing outcome and all covariates
  cc_data <- df_clean %>%
    filter(!is.na(.data[[out_info$total]]),
           !is.na(.data[[out_info$baseline]]),
           !is.na(Age_c), !is.na(Gender))

  cat(sprintf("  Complete-case sample: %d rows (%d participants)\n",
              nrow(cc_data), n_distinct(cc_data$Participant_ID)))

  formula_str <- sprintf(
    "%s ~ Time * Condition + %s + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
    out_info$total, out_info$baseline
  )

  tryCatch({
    fit_cc <- lmer(as.formula(formula_str), data = cc_data, REML = TRUE,
                   control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))

    cc_summary <- summary(fit_cc)
    cat(sprintf("\n%s: Complete-case fixed effects:\n", out_name))
    print(coef(cc_summary))

    # EMMs
    emm_cc <- emmeans(fit_cc, ~ Time | Condition)
    emm_cc_df <- as.data.frame(emm_cc)
    if ("asymp.LCL" %in% names(emm_cc_df)) {
      emm_cc_df <- emm_cc_df %>% rename(lower.CL = asymp.LCL, upper.CL = asymp.UCL)
    }
    cat(sprintf("\n%s: Complete-case EMMs:\n", out_name))
    print(emm_cc_df)

    # Pairwise contrasts
    contr_cc <- pairs(emmeans(fit_cc, ~ Condition | Time), adjust = "fdr")
    contr_cc_df <- as.data.frame(contr_cc)
    cat(sprintf("\n%s: Complete-case contrasts:\n", out_name))
    print(contr_cc_df)

    # Trajectory plot
    emm_cc_plot <- emm_cc_df %>%
      mutate(Week = time_weeks[as.character(Time)])

    p <- ggplot(emm_cc_plot, aes(x = Week, y = emmean, color = Condition, group = Condition)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 2.5) +
      geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                    width = 0.3, linewidth = 0.5, color = "#555555") +
      scale_color_shamiri +
      scale_x_continuous(breaks = c(0, 2, 4, 8),
                         labels = c("0\n(BL)", "2\n(Mid)", "4\n(End)", "8\n(FU)")) +
      labs(title = sprintf("%s: Complete-Case EMM Trajectories",
                           gsub("_total", "", out_info$total)),
           subtitle = sprintf("n = %d participants (observed data only)",
                              n_distinct(cc_data$Participant_ID)),
           x = "Weeks Since Baseline", y = "Estimated Marginal Mean",
           color = "Condition")

    save_plot(sprintf("07_cc_trajectory_%s.png", out_name), p,
              width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)

    cc_results[[out_name]] <- list(
      fit         = fit_cc,
      summary     = cc_summary,
      emm         = emm_cc_df,
      contrasts   = contr_cc_df,
      n_rows      = nrow(cc_data),
      n_part      = n_distinct(cc_data$Participant_ID)
    )
  }, error = function(e) {
    cat(sprintf("  %s: model failed (%s)\n", out_name, conditionMessage(e)))
  })
}

# --- Side-by-side comparison table ---
cat("\n--- Complete-case vs. Imputed comparison ---\n")
for (out_name in names(outcomes)) {
  if (!is.null(cc_results[[out_name]]) && !is.null(primary_results[[out_name]])) {
    cat(sprintf("\n%s:\n", out_name))

    cc_emm <- cc_results[[out_name]]$emm %>%
      select(Time, Condition, cc_emmean = emmean, cc_SE = SE)
    imp_emm <- primary_results[[out_name]]$emm_pooled %>%
      select(Time, Condition, imp_emmean = emmean, imp_SE = SE)

    comparison <- cc_emm %>%
      left_join(imp_emm, by = c("Time", "Condition")) %>%
      mutate(diff = round(imp_emmean - cc_emmean, 3))

    print(comparison)
  }
}

sensitivity_results[["complete_case"]] <- cc_results

# =============================================================================
# 7.1b Complete-Case Analysis — Clinical Subsamples (Outcome-Specific)
# =============================================================================
cat("\n=== 7.1b Complete-case: Clinical subsamples (outcome-specific) ===\n")
# Design: PHQ → PHQ≥10, GAD → GAD≥10, SWEMWBS → Either≥10

cc_clinical_defs <- list(
  PHQ = list(
    total = "PHQ_total", baseline = "Baseline_PHQ", direction = "lower_better",
    criterion = function(bl) bl$PHQ_total >= 10 & !is.na(bl$PHQ_total),
    label = "PHQ ≥ 10"
  ),
  GAD = list(
    total = "GAD_total", baseline = "Baseline_GAD", direction = "lower_better",
    criterion = function(bl) bl$GAD_total >= 10 & !is.na(bl$GAD_total),
    label = "GAD ≥ 10"
  ),
  SWEM = list(
    total = "SWEMWBS_total", baseline = "Baseline_SWEMWBS", direction = "higher_better",
    criterion = function(bl) {
      (bl$PHQ_total >= 10 | bl$GAD_total >= 10) &
        (!is.na(bl$PHQ_total) | !is.na(bl$GAD_total))
    },
    label = "PHQ ≥ 10 or GAD ≥ 10"
  )
)

cc_clinical_results <- list()

for (out_name in names(cc_clinical_defs)) {
  out_info <- cc_clinical_defs[[out_name]]
  cat(sprintf("\n--- %s: Complete-case, %s subsample ---\n", out_name, out_info$label))

  # Identify elevated participants from baseline (observed data)
  bl_clean <- df_clean %>% filter(Time == "Baseline")
  elevated_flag <- out_info$criterion(bl_clean)
  elevated_ids <- bl_clean$Participant_ID[elevated_flag]

  cat(sprintf("  Elevated participants: %d\n", length(elevated_ids)))

  # Filter to elevated, non-missing outcome and covariates
  # NOTE: baseline score not required for clinical subsample filter (range restriction)
  cc_sub <- df_clean %>%
    filter(Participant_ID %in% elevated_ids) %>%
    filter(!is.na(.data[[out_info$total]]),
           !is.na(Age_c), !is.na(Gender))

  cat(sprintf("  Complete-case subsample: %d rows (%d participants)\n",
              nrow(cc_sub), n_distinct(cc_sub$Participant_ID)))

  # No baseline covariate — subsample already restricted to elevated participants
  formula_str <- sprintf(
    "%s ~ Time * Condition + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
    out_info$total
  )

  tryCatch({
    fit_cc <- lmer(as.formula(formula_str), data = cc_sub, REML = TRUE,
                   control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))

    # EMMs
    emm_cc <- emmeans(fit_cc, ~ Time | Condition)
    emm_cc_df <- as.data.frame(emm_cc)
    if ("asymp.LCL" %in% names(emm_cc_df)) {
      emm_cc_df <- emm_cc_df %>% rename(lower.CL = asymp.LCL, upper.CL = asymp.UCL)
    }

    cat(sprintf("\n  %s CC clinical EMMs:\n", out_name))
    print(emm_cc_df)

    # Pairwise contrasts
    contr_cc <- pairs(emmeans(fit_cc, ~ Condition | Time), adjust = "fdr")
    contr_cc_df <- as.data.frame(contr_cc)

    cat(sprintf("\n  %s CC clinical contrasts:\n", out_name))
    print(contr_cc_df)

    # Trajectory plot
    emm_cc_plot <- emm_cc_df %>%
      mutate(Week = time_weeks[as.character(Time)])

    p <- ggplot(emm_cc_plot, aes(x = Week, y = emmean, color = Condition, group = Condition)) +
      geom_line(linewidth = 0.8) +
      geom_point(size = 2.5) +
      geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                    width = 0.3, linewidth = 0.5, color = "#555555") +
      scale_color_shamiri +
      scale_x_continuous(breaks = c(0, 2, 4, 8),
                         labels = c("0\n(BL)", "2\n(Mid)", "4\n(End)", "8\n(FU)")) +
      labs(title = sprintf("%s: CC Clinical Subsample EMMs (%s)",
                           gsub("_total", "", out_info$total), out_info$label),
           subtitle = sprintf("n = %d participants (complete-case, observed data)",
                              n_distinct(cc_sub$Participant_ID)),
           x = "Weeks Since Baseline", y = "Estimated Marginal Mean",
           color = "Condition")

    save_plot(sprintf("07_cc_clinical_%s.png", out_name), p,
              width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)

    cc_clinical_results[[out_name]] <- list(
      emm       = emm_cc_df,
      contrasts = contr_cc_df,
      n_rows    = nrow(cc_sub),
      n_part    = n_distinct(cc_sub$Participant_ID),
      label     = out_info$label
    )
  }, error = function(e) {
    cat(sprintf("  %s CC clinical: model failed (%s)\n", out_name, conditionMessage(e)))
  })
}

# --- CC clinical vs imputed clinical comparison ---
cat("\n--- CC vs MI clinical subsample comparison ---\n")
clinical_res_loaded <- tryCatch(
  readRDS(file.path(DIR_OUTPUT, "step6_clinical_results.rds")),
  error = function(e) NULL
)

if (!is.null(clinical_res_loaded)) {
  # Map subsample names to outcome keys
  sub_map <- list(PHQ = "PHQ_elevated", GAD = "GAD_elevated", SWEM = "Either_elevated_SWEMWBS")

  for (out_name in names(cc_clinical_results)) {
    cc_res_out <- cc_clinical_results[[out_name]]
    sub_key <- sub_map[[out_name]]

    if (!is.null(clinical_res_loaded[[sub_key]]) &&
        !is.null(clinical_res_loaded[[sub_key]][[out_name]])) {
      mi_emm <- clinical_res_loaded[[sub_key]][[out_name]]$emm_pooled

      cc_emm <- cc_res_out$emm %>%
        select(Time, Condition, cc_emmean = emmean)
      imp_emm <- mi_emm %>%
        select(Time, Condition, mi_emmean = emmean)

      comp <- cc_emm %>%
        left_join(imp_emm, by = c("Time", "Condition")) %>%
        mutate(diff = round(mi_emmean - cc_emmean, 3))

      cat(sprintf("\n%s (%s):\n", out_name, cc_res_out$label))
      print(comp)
    }
  }
}

sensitivity_results[["complete_case_clinical"]] <- cc_clinical_results

# =============================================================================
# 7.2 Spillover Analyses (Layered Approach)
# =============================================================================
cat("\n\n=== 7.2 Spillover analyses ===\n")

spillover_results <- list()

# ---- 7.2.1 Dose-response within TAU at Endpoint ----
cat("\n--- 7.2.1 Dose-response within TAU at Endpoint ---\n")

dr_results <- list()

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n  %s:\n", out_name))

  fits_dr <- lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]]

    # Merge observed Spillover_Level (from cleaned data)
    spill_data <- df_clean %>%
      filter(Time == "Endpoint") %>%
      select(Participant_ID, Spillover_Level)

    tau_ep <- dat_m %>%
      filter(Time == "Endpoint", Condition == "TAU") %>%
      left_join(spill_data, by = "Participant_ID") %>%
      filter(!is.na(Spillover_Level))

    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Spillover_Level + %s + Age_c + Gender + (1 | School_Name)",
        out_info$total, out_info$baseline
      )), data = tau_ep, REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) {
      # Fallback to lm if random effects fail (small n)
      tryCatch({
        lm(as.formula(sprintf(
          "%s ~ Spillover_Level + %s + Age_c + Gender",
          out_info$total, out_info$baseline
        )), data = tau_ep)
      }, error = function(e2) NULL)
    })
  })

  fits_dr <- Filter(Negate(is.null), fits_dr)
  cat(sprintf("  Successful fits: %d / %d\n", length(fits_dr), length(completed)))

  if (length(fits_dr) >= 5) {
    # Pool
    mira_dr <- mice::as.mira(fits_dr)
    pooled_dr <- mice::pool(mira_dr)
    pooled_dr_summary <- summary(pooled_dr, conf.int = TRUE)

    cat(sprintf("\n  %s dose-response pooled:\n", out_name))
    print(pooled_dr_summary)

    dr_results[[out_name]] <- list(
      pooled_summary = pooled_dr_summary,
      n_fits = length(fits_dr)
    )
  }
}

spillover_results[["dose_response"]] <- dr_results

# ---- 7.2.1b Dose-response direction summary (manuscript) ----
cat("\n--- Dose-response direction summary (manuscript) ---\n")

dr_direction <- list()

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  if (!is.null(dr_results[[out_name]])) {
    dr_summ <- dr_results[[out_name]]$pooled_summary
    spill_coefs <- dr_summ %>% filter(grepl("Spillover", term))

    if (nrow(spill_coefs) > 0) {
      for (i in seq_len(nrow(spill_coefs))) {
        coef_row <- spill_coefs[i, ]
        # Interpret direction relative to "lower is better" or "higher is better"
        if (out_info$direction == "lower_better") {
          # Positive coefficient = higher scores (worse) with more spillover
          direction <- ifelse(coef_row$estimate > 0,
                              "higher scores (worse outcomes) with greater spillover",
                              "lower scores (better outcomes) with greater spillover")
        } else {
          # Higher is better (SWEMWBS)
          direction <- ifelse(coef_row$estimate > 0,
                              "higher scores (better outcomes) with greater spillover",
                              "lower scores (worse outcomes) with greater spillover")
        }

        sig_label <- ifelse(coef_row$p.value < 0.05, "significant",
                            ifelse(coef_row$p.value < 0.10, "trend-level", "non-significant"))

        inline <- sprintf(
          "%s %s: b = %.2f, SE = %.2f, p = %.3f (%s) → %s",
          out_name, coef_row$term,
          coef_row$estimate, coef_row$std.error, coef_row$p.value,
          sig_label, direction
        )
        cat(sprintf("  %s\n", inline))

        dr_direction[[paste(out_name, coef_row$term, sep = "_")]] <- tibble(
          Outcome = out_name,
          Term = coef_row$term,
          Estimate = coef_row$estimate,
          SE = coef_row$std.error,
          p_value = coef_row$p.value,
          Direction = direction,
          Significance = sig_label
        )
      }
    }
  } else {
    cat(sprintf("  %s: dose-response model not available\n", out_name))
  }
}

dr_direction_table <- bind_rows(dr_direction)
cat("\nDose-response direction summary table:\n")
print(dr_direction_table)

spillover_results[["dose_response_direction"]] <- dr_direction_table

# Dose-response visualization
cat("\n  Creating dose-response plots...\n")
for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]

  # Compute mean outcome by spillover level across imputations
  spill_data_clean <- df_clean %>%
    filter(Time == "Endpoint") %>%
    select(Participant_ID, Spillover_Level)

  dr_plot_data <- bind_rows(lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]]
    dat_m %>%
      filter(Time == "Endpoint", Condition == "TAU") %>%
      left_join(spill_data_clean, by = "Participant_ID") %>%
      filter(!is.na(Spillover_Level)) %>%
      group_by(Spillover_Level) %>%
      summarise(mean_val = mean(.data[[out_info$total]], na.rm = TRUE),
                .groups = "drop") %>%
      mutate(imp = m)
  })) %>%
    group_by(Spillover_Level) %>%
    summarise(
      mean_val = mean(mean_val),
      se_val   = sd(mean_val),
      .groups  = "drop"
    )

  p <- ggplot(dr_plot_data, aes(x = Spillover_Level, y = mean_val, fill = Spillover_Level)) +
    geom_col(width = 0.6, color = SHAMIRI_NAVY, linewidth = 0.3) +
    geom_errorbar(aes(ymin = mean_val - 1.96 * se_val,
                      ymax = mean_val + 1.96 * se_val),
                  width = 0.2, color = "#555555") +
    scale_fill_manual(values = c("None" = SHAMIRI_NAVY, "Sometimes" = SHAMIRI_LILAC,
                                  "Many times" = SHAMIRI_MAGENTA)) +
    labs(title = sprintf("%s by Spillover Level (TAU at Endpoint)",
                         gsub("_total", "", out_info$total)),
         subtitle = "Pooled across 50 imputations",
         x = "Self-Reported Spillover Level", y = sprintf("Mean %s", out_info$total)) +
    theme(legend.position = "none")

  save_plot(sprintf("07_spillover_dose_response_%s.png", out_name), p)
}

# ---- 7.2.2 Covariate-adjusted sensitivity analysis ----
cat("\n--- 7.2.2 Covariate-adjusted spillover analysis ---\n")

adj_results <- list()

# Construct Spillover_Time for each imputed dataset
spill_ep <- df_clean %>%
  filter(Time == "Endpoint") %>%
  select(Participant_ID, Spillover_EP)

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n  %s:\n", out_name))

  fits_adj <- lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]]

    # Restrict to Baseline and Endpoint
    dat_be <- dat_m %>%
      filter(Time %in% c("Baseline", "Endpoint")) %>%
      left_join(spill_ep, by = "Participant_ID") %>%
      mutate(
        Spillover_Time = case_when(
          Time == "Baseline" ~ 0,
          Time == "Endpoint" ~ Spillover_EP,
          TRUE ~ NA_real_
        )
      )

    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Time * Condition + Spillover_Time + %s + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
        out_info$total, out_info$baseline
      )), data = dat_be, REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) NULL)
  })

  fits_adj <- Filter(Negate(is.null), fits_adj)
  cat(sprintf("  Successful fits: %d / %d\n", length(fits_adj), length(completed)))

  if (length(fits_adj) >= 5) {
    mira_adj <- mice::as.mira(fits_adj)
    pooled_adj <- mice::pool(mira_adj)
    pooled_adj_summary <- summary(pooled_adj, conf.int = TRUE)

    cat(sprintf("\n  %s spillover-adjusted pooled:\n", out_name))
    print(pooled_adj_summary)

    # Extract Spillover_Time coefficient
    spill_coef <- pooled_adj_summary %>% filter(term == "Spillover_Time")
    cat(sprintf("\n  Spillover_Time coefficient: b = %.2f, SE = %.2f, p = %.3f\n",
                spill_coef$estimate, spill_coef$std.error, spill_coef$p.value))

    adj_results[[out_name]] <- list(
      pooled_summary = pooled_adj_summary,
      n_fits = length(fits_adj)
    )
  }
}

spillover_results[["covariate_adjusted"]] <- adj_results

# ---- 7.2.3 Quantitative bias analysis ----
cat("\n--- 7.2.3 Quantitative bias analysis ---\n")

# Use dose-response coefficients and spillover distribution to estimate bias
spill_dist <- df_clean %>%
  filter(Time == "Endpoint", Condition == "TAU", !is.na(Spillover_EP)) %>%
  count(Spillover_EP) %>%
  mutate(prop = n / sum(n))

cat("TAU spillover distribution at Endpoint:\n")
print(spill_dist)

# ---- 7.2.3a Spillover Prevalence Table (all arms) ----
cat("\n--- 7.2.3a Spillover prevalence by arm ---\n")

# Full prevalence table: proportion at each Spillover_EP level by arm
spill_prev_raw <- df_clean %>%
  filter(Time == "Endpoint", !is.na(Spillover_EP)) %>%
  count(Condition, Spillover_EP)

spill_prev <- spill_prev_raw %>%
  group_by(Condition) %>%
  mutate(
    N_arm = sum(n),
    pct = round(100 * n / N_arm, 1)
  ) %>%
  ungroup()

# Label Spillover_EP levels
spill_prev <- spill_prev %>%
  mutate(Spillover_Label = case_when(
    Spillover_EP == 0 ~ "None",
    Spillover_EP == 1 ~ "Sometimes",
    Spillover_EP == 2 ~ "Many times",
    TRUE ~ as.character(Spillover_EP)
  ))

cat("\nSpillover prevalence by arm:\n")
print(spill_prev %>% select(Condition, Spillover_Label, n, N_arm, pct))

# Wide format for manuscript table
spill_prev_wide <- spill_prev %>%
  mutate(cell = sprintf("%d (%.1f%%)", n, pct)) %>%
  select(Spillover_Label, Condition, cell) %>%
  pivot_wider(names_from = Condition, values_from = cell, values_fill = "0 (0.0%)")

cat("\nSpillover prevalence wide format:\n")
print(spill_prev_wide)

# Chi-square test: association between arm and spillover level
spill_chi_tab <- table(
  df_clean$Condition[df_clean$Time == "Endpoint" & !is.na(df_clean$Spillover_EP)],
  df_clean$Spillover_EP[df_clean$Time == "Endpoint" & !is.na(df_clean$Spillover_EP)]
)
spill_chi <- chisq.test(spill_chi_tab)
cat(sprintf("\nChi-square test (Condition × Spillover_EP): χ²(%d) = %.2f, p = %.3f\n",
            spill_chi$parameter, spill_chi$statistic, spill_chi$p.value))

# "Any spillover" prevalence by arm (headline number)
any_spill <- spill_prev %>%
  group_by(Condition) %>%
  summarise(
    N_arm = first(N_arm),
    n_any = sum(n[Spillover_EP > 0]),
    pct_any = round(100 * n_any / N_arm, 1),
    .groups = "drop"
  )
cat("\n'Any spillover' prevalence by arm:\n")
print(any_spill)

# Overall any spillover
overall_any <- df_clean %>%
  filter(Time == "Endpoint", !is.na(Spillover_EP)) %>%
  summarise(
    N = n(),
    n_any = sum(Spillover_EP > 0),
    pct_any = round(100 * n_any / N, 1)
  )
cat(sprintf("\nOverall any spillover: %d/%d (%.1f%%)\n",
            overall_any$n_any, overall_any$N, overall_any$pct_any))

spillover_results[["prevalence"]] <- list(
  by_arm = spill_prev,
  wide = spill_prev_wide,
  any_spillover = any_spill,
  overall_any = overall_any,
  chi_sq = tibble(
    statistic = spill_chi$statistic,
    df = spill_chi$parameter,
    p_value = spill_chi$p.value
  )
)

# ---- 7.2.3a figure: Spillover prevalence stacked bar ----
p_spill_prev <- ggplot(spill_prev,
                        aes(x = Condition, y = pct, fill = Spillover_Label)) +
  geom_col(position = "stack", width = 0.6) +
  scale_fill_manual(values = c("None" = "#E0E0E0",
                                "Sometimes" = SHAMIRI_LILAC,
                                "Many times" = SHAMIRI_MAGENTA)) +
  geom_text(aes(label = sprintf("%.0f%%", pct)),
            position = position_stack(vjust = 0.5),
            family = "Urbanist", size = 3.5, color = "white") +
  labs(title = "Self-Reported Spillover Prevalence by Condition",
       subtitle = "Endpoint assessment",
       x = NULL, y = "Percentage of arm (%)",
       fill = "Spillover Level") +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20))

save_plot("07_spillover_prevalence_by_arm.png", p_spill_prev)
cat("Spillover prevalence figure saved.\n")

bias_scenarios <- c(0.25, 0.50, 0.75)
bias_results <- list()

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n  %s: Bias analysis\n", out_name))

  # Get primary effect sizes (Centralized vs TAU, Decentralized vs TAU at Endpoint)
  primary_dppc2 <- primary_results[[out_name]]$dppc2 %>%
    filter(Timepoint == "Endpoint")

  # Get dose-response coefficient (Spillover_Level effect)
  dr_coef <- NULL
  if (!is.null(dr_results[[out_name]])) {
    dr_summ <- dr_results[[out_name]]$pooled_summary
    # Extract "Sometimes" and "Many times" coefficients
    spill_coefs <- dr_summ %>%
      filter(grepl("Spillover", term))
    if (nrow(spill_coefs) > 0) {
      dr_coef <- spill_coefs
    }
  }

  # Simulate decontaminated effect sizes
  for (scenario in bias_scenarios) {
    cat(sprintf("    Scenario: Spillover = %.0f%% of treatment effect\n", 100 * scenario))

    # Average spillover "dose" weighted by distribution
    # Assuming None=0, Sometimes=0.5, Many times=1.0 of the spillover potency
    avg_spill_dose <- sum(spill_dist$prop *
                            c(0, 0.5, 1.0)[match(spill_dist$Spillover_EP, c(0, 1, 2))])

    # Bias = avg_dose × scenario_potency × treatment_effect
    for (comp in unique(primary_dppc2$Comparison)) {
      obs_dppc2 <- primary_dppc2 %>% filter(Comparison == comp) %>% pull(dppc2_mean)
      # The observed effect is attenuated by spillover
      # True effect ≈ observed effect / (1 - avg_spill_dose × scenario)
      adjustment_factor <- 1 / (1 - avg_spill_dose * scenario)
      adjusted_dppc2 <- obs_dppc2 * adjustment_factor

      cat(sprintf("      %s: observed dppc2 = %.2f → adjusted = %.2f (factor = %.2f)\n",
                  comp, obs_dppc2, adjusted_dppc2, adjustment_factor))

      bias_results[[paste(out_name, comp, scenario, sep = "_")]] <- tibble(
        Outcome = out_name, Comparison = comp,
        Scenario = sprintf("%.0f%%", 100 * scenario),
        Observed_dppc2 = obs_dppc2, Adjusted_dppc2 = adjusted_dppc2,
        Adjustment_factor = adjustment_factor
      )
    }
  }
}

bias_table <- bind_rows(bias_results)
cat("\nBias analysis summary table:\n")
print(bias_table)

spillover_results[["bias_analysis"]] <- bias_table

# ---- 7.2.3b Manuscript-ready spillover sensitivity inline text ----
cat("\n--- Manuscript-ready spillover sensitivity ---\n")

spill_manuscript <- list()

# 1. Prevalence headline
spill_manuscript$prevalence_headline <- sprintf(
  "At Endpoint, %.1f%% of TAU participants reported any cross-arm contamination (n = %d/%d).",
  any_spill$pct_any[any_spill$Condition == "TAU"],
  any_spill$n_any[any_spill$Condition == "TAU"],
  any_spill$N_arm[any_spill$Condition == "TAU"]
)
cat(sprintf("  Prevalence: %s\n", spill_manuscript$prevalence_headline))

# 2. Dose-response summary
if (nrow(dr_direction_table) > 0) {
  n_sig <- sum(dr_direction_table$Significance == "significant")
  spill_manuscript$dose_response_summary <- sprintf(
    "Dose-response analysis found %d of %d spillover coefficients statistically significant (p < .05).",
    n_sig, nrow(dr_direction_table)
  )
  cat(sprintf("  Dose-response: %s\n", spill_manuscript$dose_response_summary))
}

# 3. Bias scenario results
cat("\n  Scenario results:\n")
for (sc in c("25%", "50%", "75%")) {
  sc_data <- bias_table %>% filter(Scenario == sc)
  if (nrow(sc_data) > 0) {
    lines <- sc_data %>%
      mutate(text = sprintf(
        "    %s %s: observed dppc2 = %.2f → adjusted = %.2f",
        Outcome, Comparison, Observed_dppc2, Adjusted_dppc2
      ))
    cat(sprintf("  Scenario %s:\n", sc))
    for (line in lines$text) cat(paste0(line, "\n"))
  }
}

# 4. Covariate-adjusted spillover coefficients
if (!is.null(spillover_results$covariate_adjusted)) {
  cat("\n  Covariate-adjusted Spillover_Time coefficients:\n")
  for (out_name in names(spillover_results$covariate_adjusted)) {
    adj_summ <- spillover_results$covariate_adjusted[[out_name]]$pooled_summary
    spill_coef <- adj_summ %>% filter(term == "Spillover_Time")
    if (nrow(spill_coef) > 0) {
      cat(sprintf("    %s: b = %.2f, 95%% CI [%.2f, %.2f], p = %.3f\n",
                  out_name, spill_coef$estimate,
                  spill_coef$`2.5 %`, spill_coef$`97.5 %`, spill_coef$p.value))
    }
  }
}

spillover_results[["manuscript_text"]] <- spill_manuscript

# ---- 7.2.3c Spillover bias scenario figure ----
if (nrow(bias_table) > 0) {
  p_bias <- ggplot(bias_table,
                    aes(x = Scenario, y = Adjusted_dppc2, fill = Comparison)) +
    geom_col(position = position_dodge(width = 0.7), width = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    facet_wrap(~ Outcome, scales = "free_y") +
    scale_fill_manual(values = c(SHAMIRI_NAVY, SHAMIRI_LILAC, SHAMIRI_MAGENTA)) +
    geom_text(aes(label = sprintf("%.2f", Adjusted_dppc2)),
              position = position_dodge(width = 0.7), vjust = -0.5,
              family = "Urbanist", size = 2.8) +
    labs(title = "Spillover Bias Analysis: Adjusted Effect Sizes",
         subtitle = "Scenarios: spillover accounts for 25%, 50%, or 75% of treatment effect",
         x = "Spillover Potency Scenario", y = "Adjusted dppc2",
         fill = "Comparison")

  save_plot("07_spillover_bias_scenarios.png", p_bias,
            width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)
  cat("Spillover bias scenario figure saved.\n")
}

sensitivity_results[["spillover"]] <- spillover_results

# =============================================================================
# 7.2c Spillover Analyses — Clinical Subsamples (Outcome-Specific)
# =============================================================================
cat("\n\n=== 7.2c Spillover analyses: Clinical subsamples ===\n")

# Outcome-specific clinical definitions (matching 06 and 7.1b)
spill_clinical_defs <- list(
  PHQ = list(
    total = "PHQ_total", baseline = "Baseline_PHQ", direction = "lower_better",
    criterion = function(bl) bl$PHQ_total >= 10 & !is.na(bl$PHQ_total),
    label = "PHQ >= 10"
  ),
  GAD = list(
    total = "GAD_total", baseline = "Baseline_GAD", direction = "lower_better",
    criterion = function(bl) bl$GAD_total >= 10 & !is.na(bl$GAD_total),
    label = "GAD >= 10"
  ),
  SWEM = list(
    total = "SWEMWBS_total", baseline = "Baseline_SWEMWBS", direction = "higher_better",
    criterion = function(bl) {
      (bl$PHQ_total >= 10 | bl$GAD_total >= 10) &
        (!is.na(bl$PHQ_total) | !is.na(bl$GAD_total))
    },
    label = "PHQ >= 10 or GAD >= 10"
  )
)

spillover_clinical_results <- list()

# ---- 7.2c.1 Dose-response within clinical TAU at Endpoint ----
cat("\n--- 7.2c.1 Clinical dose-response within TAU ---\n")

dr_clinical_results <- list()

for (out_name in names(spill_clinical_defs)) {
  out_info <- spill_clinical_defs[[out_name]]
  cat(sprintf("\n  %s (%s):\n", out_name, out_info$label))

  fits_dr_clin <- lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]]

    # Identify elevated participants from this imputation's baseline
    bl_m <- dat_m %>% filter(Time == "Baseline")
    elevated_ids <- bl_m$Participant_ID[out_info$criterion(bl_m)]

    # Merge observed Spillover_Level
    spill_data <- df_clean %>%
      filter(Time == "Endpoint") %>%
      select(Participant_ID, Spillover_Level)

    tau_ep_clin <- dat_m %>%
      filter(Time == "Endpoint", Condition == "TAU",
             Participant_ID %in% elevated_ids) %>%
      left_join(spill_data, by = "Participant_ID") %>%
      filter(!is.na(Spillover_Level))

    if (nrow(tau_ep_clin) < 10) return(NULL)

    # No baseline covariate — clinical subsample already restricted to elevated
    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Spillover_Level + Age_c + Gender + (1 | School_Name)",
        out_info$total
      )), data = tau_ep_clin, REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) {
      tryCatch({
        lm(as.formula(sprintf(
          "%s ~ Spillover_Level + Age_c + Gender",
          out_info$total
        )), data = tau_ep_clin)
      }, error = function(e2) NULL)
    })
  })

  fits_dr_clin <- Filter(Negate(is.null), fits_dr_clin)
  cat(sprintf("  Successful fits: %d / %d\n", length(fits_dr_clin), length(completed)))

  if (length(fits_dr_clin) >= 5) {
    mira_dr_clin <- mice::as.mira(fits_dr_clin)
    pooled_dr_clin <- mice::pool(mira_dr_clin)
    pooled_dr_clin_summary <- summary(pooled_dr_clin, conf.int = TRUE)

    cat(sprintf("\n  %s clinical dose-response pooled:\n", out_name))
    print(pooled_dr_clin_summary)

    dr_clinical_results[[out_name]] <- list(
      pooled_summary = pooled_dr_clin_summary,
      n_fits = length(fits_dr_clin)
    )
  } else {
    cat(sprintf("  %s: insufficient successful fits for clinical subsample\n", out_name))
  }
}

spillover_clinical_results[["dose_response"]] <- dr_clinical_results

# ---- 7.2c.1b Clinical dose-response direction summary ----
cat("\n--- 7.2c.1b Clinical dose-response direction ---\n")

dr_clin_direction <- list()

for (out_name in names(spill_clinical_defs)) {
  out_info <- spill_clinical_defs[[out_name]]
  if (!is.null(dr_clinical_results[[out_name]])) {
    dr_summ <- dr_clinical_results[[out_name]]$pooled_summary
    spill_coefs <- dr_summ %>% filter(grepl("Spillover", term))

    if (nrow(spill_coefs) > 0) {
      for (i in seq_len(nrow(spill_coefs))) {
        coef_row <- spill_coefs[i, ]
        if (out_info$direction == "lower_better") {
          direction <- ifelse(coef_row$estimate > 0,
                              "higher scores (worse) with greater spillover",
                              "lower scores (better) with greater spillover")
        } else {
          direction <- ifelse(coef_row$estimate > 0,
                              "higher scores (better) with greater spillover",
                              "lower scores (worse) with greater spillover")
        }
        sig_label <- ifelse(coef_row$p.value < 0.05, "significant",
                            ifelse(coef_row$p.value < 0.10, "trend-level", "non-significant"))

        cat(sprintf("  %s %s: b = %.2f, SE = %.2f, p = %.3f (%s)\n",
                    out_name, coef_row$term, coef_row$estimate,
                    coef_row$std.error, coef_row$p.value, sig_label))

        dr_clin_direction[[paste(out_name, coef_row$term, sep = "_")]] <- tibble(
          Outcome = out_name, Term = coef_row$term,
          Estimate = coef_row$estimate, SE = coef_row$std.error,
          p_value = coef_row$p.value, Direction = direction,
          Significance = sig_label, Population = "Clinical"
        )
      }
    }
  }
}

dr_clin_direction_table <- bind_rows(dr_clin_direction)
if (nrow(dr_clin_direction_table) > 0) {
  cat("\nClinical dose-response direction summary:\n")
  print(dr_clin_direction_table)
}
spillover_clinical_results[["dose_response_direction"]] <- dr_clin_direction_table

# ---- 7.2c.2 Covariate-adjusted spillover — clinical subsamples ----
cat("\n--- 7.2c.2 Covariate-adjusted spillover: clinical ---\n")

adj_clinical_results <- list()

for (out_name in names(spill_clinical_defs)) {
  out_info <- spill_clinical_defs[[out_name]]
  cat(sprintf("\n  %s (%s):\n", out_name, out_info$label))

  fits_adj_clin <- lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]]

    bl_m <- dat_m %>% filter(Time == "Baseline")
    elevated_ids <- bl_m$Participant_ID[out_info$criterion(bl_m)]

    dat_be_clin <- dat_m %>%
      filter(Time %in% c("Baseline", "Endpoint"),
             Participant_ID %in% elevated_ids) %>%
      left_join(spill_ep, by = "Participant_ID") %>%
      mutate(
        Spillover_Time = case_when(
          Time == "Baseline" ~ 0,
          Time == "Endpoint" ~ Spillover_EP,
          TRUE ~ NA_real_
        )
      )

    if (n_distinct(dat_be_clin$Participant_ID) < 20) return(NULL)

    # No baseline covariate — clinical subsample already restricted to elevated
    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Time * Condition + Spillover_Time + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
        out_info$total
      )), data = dat_be_clin, REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) NULL)
  })

  fits_adj_clin <- Filter(Negate(is.null), fits_adj_clin)
  cat(sprintf("  Successful fits: %d / %d\n", length(fits_adj_clin), length(completed)))

  if (length(fits_adj_clin) >= 5) {
    mira_adj_clin <- mice::as.mira(fits_adj_clin)
    pooled_adj_clin <- mice::pool(mira_adj_clin)
    pooled_adj_clin_summary <- summary(pooled_adj_clin, conf.int = TRUE)

    spill_coef_clin <- pooled_adj_clin_summary %>% filter(term == "Spillover_Time")
    if (nrow(spill_coef_clin) > 0) {
      cat(sprintf("  Spillover_Time (clinical): b = %.2f, SE = %.2f, p = %.3f\n",
                  spill_coef_clin$estimate, spill_coef_clin$std.error, spill_coef_clin$p.value))
    }

    adj_clinical_results[[out_name]] <- list(
      pooled_summary = pooled_adj_clin_summary,
      n_fits = length(fits_adj_clin)
    )
  }
}

spillover_clinical_results[["covariate_adjusted"]] <- adj_clinical_results

# ---- 7.2c.3 Quantitative bias analysis — clinical subsamples ----
cat("\n--- 7.2c.3 Bias analysis: clinical subsamples ---\n")

# Load clinical results for dppc2 values
clinical_res_loaded_bias <- tryCatch(
  readRDS(file.path(DIR_OUTPUT, "step6_clinical_results.rds")),
  error = function(e) NULL
)

bias_clinical_results <- list()

if (!is.null(clinical_res_loaded_bias)) {
  sub_map_bias <- list(PHQ = "PHQ_elevated", GAD = "GAD_elevated", SWEM = "Either_elevated_SWEMWBS")

  for (out_name in names(spill_clinical_defs)) {
    out_info <- spill_clinical_defs[[out_name]]
    sub_key <- sub_map_bias[[out_name]]

    cat(sprintf("\n  %s (%s): Clinical bias analysis\n", out_name, out_info$label))

    # Get clinical dppc2 values
    clin_dppc2 <- NULL
    if (!is.null(clinical_res_loaded_bias[[sub_key]]) &&
        !is.null(clinical_res_loaded_bias[[sub_key]][[out_name]])) {
      clin_dppc2 <- clinical_res_loaded_bias[[sub_key]][[out_name]]$dppc2
      if (!is.null(clin_dppc2)) {
        clin_dppc2 <- clin_dppc2 %>% filter(Timepoint == "Endpoint")
      }
    }

    if (is.null(clin_dppc2) || nrow(clin_dppc2) == 0) {
      cat(sprintf("  %s: No clinical dppc2 available; skipping bias analysis\n", out_name))
      next
    }

    for (scenario in bias_scenarios) {
      avg_spill_dose <- sum(spill_dist$prop *
                              c(0, 0.5, 1.0)[match(spill_dist$Spillover_EP, c(0, 1, 2))])

      for (comp in unique(clin_dppc2$Comparison)) {
        obs_dppc2 <- clin_dppc2 %>% filter(Comparison == comp) %>% pull(dppc2_mean)
        if (length(obs_dppc2) == 0) next
        adjustment_factor <- 1 / (1 - avg_spill_dose * scenario)
        adjusted_dppc2 <- obs_dppc2 * adjustment_factor

        cat(sprintf("      %s %s (%.0f%%): obs = %.2f, adj = %.2f\n",
                    out_name, comp, 100 * scenario, obs_dppc2, adjusted_dppc2))

        bias_clinical_results[[paste(out_name, comp, scenario, sep = "_")]] <- tibble(
          Outcome = out_name, Comparison = comp,
          Scenario = sprintf("%.0f%%", 100 * scenario),
          Observed_dppc2 = obs_dppc2, Adjusted_dppc2 = adjusted_dppc2,
          Adjustment_factor = adjustment_factor,
          Population = "Clinical"
        )
      }
    }
  }
}

bias_clinical_table <- bind_rows(bias_clinical_results)
if (nrow(bias_clinical_table) > 0) {
  cat("\nClinical bias analysis summary:\n")
  print(bias_clinical_table)
}
spillover_clinical_results[["bias_analysis"]] <- bias_clinical_table

sensitivity_results[["spillover_clinical"]] <- spillover_clinical_results

# =============================================================================
# 7.3 Additional Sensitivity Analyses (Lower Priority)
# =============================================================================
cat("\n\n=== 7.3 Additional sensitivity analyses ===\n")

additional_results <- list()

# ---- 7.3.1 Alternative random effects: Random slopes ----
cat("\n--- 7.3.1 Random slopes model ---\n")
for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n  %s: Random slopes (first imputed dataset)...\n", out_name))

  dat1 <- completed[[1]]

  tryCatch({
    fit_rs <- lmer(as.formula(sprintf(
      "%s ~ Time * Condition + %s + Age_c + Gender + (Time | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
      out_info$total, out_info$baseline
    )), data = dat1, REML = TRUE,
    control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 30000)))

    cat("    Converged. AIC/BIC comparison:\n")
    # Compare with random-intercepts-only
    fit_ri <- lmer(as.formula(sprintf(
      "%s ~ Time * Condition + %s + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
      out_info$total, out_info$baseline
    )), data = dat1, REML = FALSE)

    fit_rs_ml <- update(fit_rs, REML = FALSE)

    cat(sprintf("    Random intercepts: AIC = %.2f, BIC = %.2f\n",
                AIC(fit_ri), BIC(fit_ri)))
    cat(sprintf("    Random slopes:     AIC = %.2f, BIC = %.2f\n",
                AIC(fit_rs_ml), BIC(fit_rs_ml)))

    # LRT
    lr_test <- anova(fit_ri, fit_rs_ml)
    cat(sprintf("    LR test: χ² = %.2f, df = %d, p = %.3f\n",
                lr_test$Chisq[2], lr_test$Df[2], lr_test$`Pr(>Chisq)`[2]))

    if (isSingular(fit_rs)) cat("    WARNING: Random slopes model is singular.\n")

    additional_results[[paste0("random_slopes_", out_name)]] <- list(
      aic_ri = AIC(fit_ri), bic_ri = BIC(fit_ri),
      aic_rs = AIC(fit_rs_ml), bic_rs = BIC(fit_rs_ml),
      singular = isSingular(fit_rs)
    )
  }, error = function(e) {
    cat(sprintf("    Failed: %s\n", conditionMessage(e)))
  })
}

# ---- 7.3.2 Form as alternative developmental covariate ----
cat("\n--- 7.3.2 Form as developmental covariate ---\n")
for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n  %s:\n", out_name))

  fits_form <- lapply(seq_along(completed), function(m) {
    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Time * Condition + %s + Form + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
        out_info$total, out_info$baseline
      )), data = completed[[m]], REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) NULL)
  })

  fits_form <- Filter(Negate(is.null), fits_form)
  if (length(fits_form) >= 5) {
    pooled_form <- mice::pool(mice::as.mira(fits_form))
    pooled_form_summary <- summary(pooled_form, conf.int = TRUE)

    cat(sprintf("\n  %s: Form-based model pooled effects:\n", out_name))
    # Just show the key interaction terms
    key_terms <- pooled_form_summary %>%
      filter(grepl("Time|Condition|Form", term))
    print(key_terms)

    additional_results[[paste0("form_", out_name)]] <- pooled_form_summary
  }
}

# ---- 7.3.3 Baseline clinical elevation as covariate ----
cat("\n--- 7.3.3 Baseline elevation as covariate ---\n")
for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n  %s:\n", out_name))

  fits_elev <- lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]]
    # Create either_elevated flag
    bl_m <- dat_m %>% filter(Time == "Baseline")
    elev_ids <- bl_m$Participant_ID[
      (bl_m$PHQ_total >= 10 | bl_m$GAD_total >= 10) &
        (!is.na(bl_m$PHQ_total) | !is.na(bl_m$GAD_total))
    ]
    dat_m <- dat_m %>%
      mutate(either_elevated = as.integer(Participant_ID %in% elev_ids))

    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Time * Condition + Time * either_elevated + %s + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
        out_info$total, out_info$baseline
      )), data = dat_m, REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) NULL)
  })

  fits_elev <- Filter(Negate(is.null), fits_elev)
  if (length(fits_elev) >= 5) {
    pooled_elev <- mice::pool(mice::as.mira(fits_elev))
    pooled_elev_summary <- summary(pooled_elev, conf.int = TRUE)

    cat(sprintf("\n  %s: Elevation-covariate model:\n", out_name))
    key_terms <- pooled_elev_summary %>%
      filter(grepl("elevated|Time|Condition", term))
    print(key_terms)

    additional_results[[paste0("elevation_", out_name)]] <- pooled_elev_summary
  }
}

# ---- 7.3.4 Attention check sensitivity ----
cat("\n--- 7.3.4 Attention check exclusion ---\n")

# Identify participants who failed attention check at ANY timepoint
attn_fail_ids <- df_clean %>%
  filter(GAD_Check != 0 & !is.na(GAD_Check)) %>%
  pull(Participant_ID) %>%
  unique()

cat(sprintf("  Participants with any attention check failure: %d (%.2f%%)\n",
            length(attn_fail_ids), 100 * length(attn_fail_ids) / 1426))

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n  %s:\n", out_name))

  fits_attn <- lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]] %>%
      filter(!Participant_ID %in% attn_fail_ids)

    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Time * Condition + %s + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
        out_info$total, out_info$baseline
      )), data = dat_m, REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) NULL)
  })

  fits_attn <- Filter(Negate(is.null), fits_attn)
  if (length(fits_attn) >= 5) {
    pooled_attn <- mice::pool(mice::as.mira(fits_attn))
    pooled_attn_summary <- summary(pooled_attn, conf.int = TRUE)

    cat(sprintf("\n  %s: Attention-filtered model:\n", out_name))
    key_terms <- pooled_attn_summary %>%
      filter(grepl("Time|Condition", term))
    print(key_terms)

    additional_results[[paste0("attention_", out_name)]] <- pooled_attn_summary
  }
}

sensitivity_results[["additional"]] <- additional_results

# =============================================================================
# 7.3c Additional Sensitivity — Clinical Subsamples (Outcome-Specific)
# =============================================================================
cat("\n\n=== 7.3c Additional sensitivity: Clinical subsamples ===\n")

# Reuse spill_clinical_defs from 7.2c (same outcome-specific definitions)
additional_clinical_results <- list()

# ---- 7.3c.1 Random slopes — clinical subsamples ----
cat("\n--- 7.3c.1 Random slopes: clinical subsamples ---\n")
for (out_name in names(spill_clinical_defs)) {
  out_info <- spill_clinical_defs[[out_name]]
  cat(sprintf("\n  %s (%s): Random slopes clinical...\n", out_name, out_info$label))

  dat1 <- completed[[1]]
  bl1 <- dat1 %>% filter(Time == "Baseline")
  elev_ids <- bl1$Participant_ID[out_info$criterion(bl1)]
  dat1_clin <- dat1 %>% filter(Participant_ID %in% elev_ids)

  cat(sprintf("  Clinical subsample: %d participants\n", n_distinct(dat1_clin$Participant_ID)))

  # No baseline covariate — clinical subsample already restricted to elevated
  tryCatch({
    fit_rs_clin <- lmer(as.formula(sprintf(
      "%s ~ Time * Condition + Age_c + Gender + (Time | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
      out_info$total
    )), data = dat1_clin, REML = TRUE,
    control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 30000)))

    fit_ri_clin <- lmer(as.formula(sprintf(
      "%s ~ Time * Condition + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
      out_info$total
    )), data = dat1_clin, REML = FALSE)

    fit_rs_clin_ml <- update(fit_rs_clin, REML = FALSE)

    cat(sprintf("    RI: AIC = %.2f, BIC = %.2f\n", AIC(fit_ri_clin), BIC(fit_ri_clin)))
    cat(sprintf("    RS: AIC = %.2f, BIC = %.2f\n", AIC(fit_rs_clin_ml), BIC(fit_rs_clin_ml)))

    lr_test <- anova(fit_ri_clin, fit_rs_clin_ml)
    cat(sprintf("    LR: chi2 = %.2f, df = %d, p = %.3f\n",
                lr_test$Chisq[2], lr_test$Df[2], lr_test$`Pr(>Chisq)`[2]))

    if (isSingular(fit_rs_clin)) cat("    WARNING: Singular model.\n")

    additional_clinical_results[[paste0("random_slopes_", out_name)]] <- list(
      aic_ri = AIC(fit_ri_clin), bic_ri = BIC(fit_ri_clin),
      aic_rs = AIC(fit_rs_clin_ml), bic_rs = BIC(fit_rs_clin_ml),
      singular = isSingular(fit_rs_clin),
      population = "Clinical",
      label = out_info$label
    )
  }, error = function(e) {
    cat(sprintf("    Failed: %s\n", conditionMessage(e)))
  })
}

# ---- 7.3c.2 Form as developmental covariate — clinical ----
cat("\n--- 7.3c.2 Form covariate: clinical subsamples ---\n")
for (out_name in names(spill_clinical_defs)) {
  out_info <- spill_clinical_defs[[out_name]]
  cat(sprintf("\n  %s (%s):\n", out_name, out_info$label))

  fits_form_clin <- lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]]
    bl_m <- dat_m %>% filter(Time == "Baseline")
    elev_ids <- bl_m$Participant_ID[out_info$criterion(bl_m)]
    dat_m_clin <- dat_m %>% filter(Participant_ID %in% elev_ids)

    if (n_distinct(dat_m_clin$Participant_ID) < 20) return(NULL)

    # No baseline covariate — clinical subsample already restricted to elevated
    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Time * Condition + Form + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
        out_info$total
      )), data = dat_m_clin, REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) NULL)
  })

  fits_form_clin <- Filter(Negate(is.null), fits_form_clin)
  if (length(fits_form_clin) >= 5) {
    pooled_form_clin <- mice::pool(mice::as.mira(fits_form_clin))
    pooled_form_clin_summary <- summary(pooled_form_clin, conf.int = TRUE)

    cat(sprintf("  %s clinical Form model: %d fits pooled\n", out_name, length(fits_form_clin)))
    key_terms <- pooled_form_clin_summary %>% filter(grepl("Time|Condition|Form", term))
    print(key_terms)

    additional_clinical_results[[paste0("form_", out_name)]] <- list(
      pooled_summary = pooled_form_clin_summary,
      population = "Clinical",
      label = out_info$label
    )
  }
}

# ---- 7.3c.3 Attention check exclusion — clinical ----
cat("\n--- 7.3c.3 Attention check: clinical subsamples ---\n")
for (out_name in names(spill_clinical_defs)) {
  out_info <- spill_clinical_defs[[out_name]]
  cat(sprintf("\n  %s (%s):\n", out_name, out_info$label))

  fits_attn_clin <- lapply(seq_along(completed), function(m) {
    dat_m <- completed[[m]] %>%
      filter(!Participant_ID %in% attn_fail_ids)

    bl_m <- dat_m %>% filter(Time == "Baseline")
    elev_ids <- bl_m$Participant_ID[out_info$criterion(bl_m)]
    dat_m_clin <- dat_m %>% filter(Participant_ID %in% elev_ids)

    if (n_distinct(dat_m_clin$Participant_ID) < 20) return(NULL)

    # No baseline covariate — clinical subsample already restricted to elevated
    tryCatch({
      lmer(as.formula(sprintf(
        "%s ~ Time * Condition + Age_c + Gender + (1 | Participant_ID) + (1 | Group_Leader_ID_full) + (1 | School_Name)",
        out_info$total
      )), data = dat_m_clin, REML = TRUE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 20000)))
    }, error = function(e) NULL)
  })

  fits_attn_clin <- Filter(Negate(is.null), fits_attn_clin)
  if (length(fits_attn_clin) >= 5) {
    pooled_attn_clin <- mice::pool(mice::as.mira(fits_attn_clin))
    pooled_attn_clin_summary <- summary(pooled_attn_clin, conf.int = TRUE)

    cat(sprintf("  %s clinical attn-filtered: %d fits pooled\n", out_name, length(fits_attn_clin)))
    key_terms <- pooled_attn_clin_summary %>% filter(grepl("Time|Condition", term))
    print(key_terms)

    additional_clinical_results[[paste0("attention_", out_name)]] <- list(
      pooled_summary = pooled_attn_clin_summary,
      population = "Clinical",
      label = out_info$label
    )
  }
}

# ---- 7.3c.4 Clinical sensitivity comparison table ----
cat("\n--- 7.3c.4 Clinical sensitivity: EMM comparison across specifications ---\n")

clin_sens_comparison <- list()

# Extract Time × Condition interaction terms from each specification
spec_labels <- c("form" = "Form covariate", "attention" = "Attn-check excluded")

for (out_name in names(spill_clinical_defs)) {
  for (spec in c("form", "attention")) {
    key <- paste0(spec, "_", out_name)
    if (!is.null(additional_clinical_results[[key]])) {
      ps <- additional_clinical_results[[key]]$pooled_summary
      interaction_terms <- ps %>%
        filter(grepl("Time.*Condition|Condition.*Time", term)) %>%
        mutate(
          Outcome = out_name,
          Specification = spec_labels[spec],
          Estimate = round(estimate, 3),
          SE = round(std.error, 3),
          p = round(p.value, 4)
        ) %>%
        select(Outcome, Specification, term, Estimate, SE, p)

      if (nrow(interaction_terms) > 0) {
        clin_sens_comparison[[key]] <- interaction_terms
      }
    }
  }
}

clin_sens_table <- bind_rows(clin_sens_comparison)
if (nrow(clin_sens_table) > 0) {
  cat("\nClinical sensitivity comparison (interaction terms):\n")
  print(clin_sens_table)
}

additional_clinical_results[["comparison_table"]] <- clin_sens_table

sensitivity_results[["additional_clinical"]] <- additional_clinical_results

# =============================================================================
# Save all results
# =============================================================================
cat("\n=== Saving Step 7 outputs ===\n")

saveRDS(sensitivity_results, file.path(DIR_OUTPUT, "step7_sensitivity_results.rds"))

cat("Step 7 results saved.\n")
cat("\n=== Step 7 Complete ===\n")
