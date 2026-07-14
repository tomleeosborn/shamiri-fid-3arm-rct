# =============================================================================
# 04_descriptives.R — Shamiri FID 3-Arm RCT: Step 4 Descriptive Statistics
# =============================================================================
# Depends on: 01_data_cleaning.R → AnansiTrial2_cleaned.rds
#             03_imputation.R     → completed_datasets.rds (for 4.7 only)
# =============================================================================

source(file.path("R", "00_setup.R"))

cat("=== Step 4: Descriptive Statistics ===\n")

# ---- Load data ----
df <- readRDS(file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.rds"))
cat(sprintf("Loaded cleaned data: %d rows × %d columns\n", nrow(df), ncol(df)))

baseline <- df %>% filter(Time == "Baseline")
cat(sprintf("Baseline subset: %d participants\n", nrow(baseline)))

# =============================================================================
# 4.1 Table 1: Baseline Sample Characteristics by Arm
# =============================================================================
cat("\n=== 4.1 Table 1 ===\n")

# Demographics helper
describe_continuous <- function(x) {
  n_obs <- sum(!is.na(x))
  sprintf("%.2f (%.2f) [n=%d]", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE), n_obs)
}

describe_categorical <- function(x) {
  tbl <- table(x, useNA = "no")
  n_total <- sum(tbl)
  paste(sapply(names(tbl), function(lev) {
    sprintf("%s: %d (%.2f%%)", lev, tbl[lev], 100 * tbl[lev] / n_total)
  }), collapse = "; ")
}

# Panel A: Demographics
cat("\n--- Panel A: Demographics ---\n")
demo_summary <- baseline %>%
  group_by(Condition) %>%
  summarise(
    n = n(),
    Age = describe_continuous(Age),
    Gender_Female_n = sum(Gender == "Female", na.rm = TRUE),
    Gender_Female_pct = round(100 * mean(Gender == "Female", na.rm = TRUE), 2),
    .groups = "drop"
  )
print(demo_summary)

# Full Table 1 via tidy approach
cat("\nBuilding full Table 1...\n")

# Collapse rare tribes into "Other"
baseline <- baseline %>%
  mutate(
    Tribe_collapsed = fct_lump_min(Tribe, min = 20, other_level = "Other"),
    Religion_collapsed = fct_lump_min(Religion, min = 20, other_level = "Other")
  )

# Continuous variables
cont_vars <- c("Age", "Siblings")
# Categorical variables
cat_vars <- c("Gender", "Form", "Tribe_collapsed", "Home", "Religion_collapsed",
              "Parents_Home", "Parents_Dead", "Fathers_Education", "Mothers_Education",
              "School_Name", "School_type", "School_county", "School_demographic",
              "School_classification", "Co_Curricular", "Sports",
              "Perceived_Academic_Abilities")

# Build Table 1 manually
table1_rows <- list()

for (v in cont_vars) {
  row_data <- baseline %>%
    group_by(Condition) %>%
    summarise(
      val = describe_continuous(.data[[v]]),
      .groups = "drop"
    ) %>%
    pivot_wider(names_from = Condition, values_from = val) %>%
    mutate(Variable = v, .before = 1)

  # Overall
  overall <- describe_continuous(baseline[[v]])
  row_data$Total <- overall

  # Balance test (ANOVA)
  tryCatch({
    fit <- aov(as.formula(paste(v, "~ Condition")), data = baseline)
    pval <- summary(fit)[[1]]["Condition", "Pr(>F)"]
    row_data$p <- sprintf("%.3f", pval)
  }, error = function(e) {
    row_data$p <<- "—"
  })

  table1_rows[[v]] <- row_data
}

# FIX TO TR COMMENT (interpretation): these baseline balance tests are run across many
# variables. At alpha = 0.05 we expect ~5% of them (roughly 1 in 17) to be
# "significant" by chance even under perfect balance. So a single significant
# result does not by itself indicate imbalance — read the set as a whole.
for (v in cat_vars) {
  counts <- baseline %>%
    filter(!is.na(.data[[v]])) %>%
    count(Condition, .data[[v]]) %>%
    group_by(Condition) %>%
    mutate(pct = round(100 * n / sum(n), 2),
           label = sprintf("%d (%.2f%%)", n, pct)) %>%
    ungroup()

  # Balance test (chi-square)
  tryCatch({
    tab <- table(baseline[[v]], baseline$Condition)
    test <- chisq.test(tab, simulate.p.value = any(tab < 5))
    pval <- sprintf("%.3f", test$p.value)
  }, error = function(e) {
    pval <<- "—"
  })

  cat(sprintf("\n%s: p = %s\n", v, pval))
  # Print a summary
  print(counts %>% select(Condition, 2, label) %>%
          pivot_wider(names_from = Condition, values_from = label))
}

# Panel D: Baseline clinical scores
cat("\n--- Panel D: Baseline Clinical Scores ---\n")
# FIX TO TR COMMENT: the elevated-symptom counts previously read PHQ_total /
# GAD_total AFTER those names had been reassigned to formatted strings by
# describe_continuous() earlier in the SAME summarise() — so the >= 10 tests ran
# on a scalar string, producing the spurious "1 (100%)" TR flagged. The M(SD)
# summaries are now written to distinct *_MSD columns so the elevation counts
# operate on the original numeric vectors within each Condition group.
clinical_summary <- baseline %>%
  group_by(Condition) %>%
  summarise(
    PHQ_MSD       = describe_continuous(PHQ_total),
    GAD_MSD       = describe_continuous(GAD_total),
    SWEMWBS_MSD   = describe_continuous(SWEMWBS_total),
    PHQ_elevated  = sprintf("%d (%.2f%%)",
                             sum(PHQ_total >= 10, na.rm = TRUE),
                             100 * mean(PHQ_total >= 10, na.rm = TRUE)),
    GAD_elevated  = sprintf("%d (%.2f%%)",
                             sum(GAD_total >= 10, na.rm = TRUE),
                             100 * mean(GAD_total >= 10, na.rm = TRUE)),
    Either_elevated = sprintf("%d (%.2f%%)",
                               sum(PHQ_total >= 10 | GAD_total >= 10, na.rm = TRUE),
                               100 * mean(PHQ_total >= 10 | GAD_total >= 10, na.rm = TRUE)),
    .groups = "drop"
  )
print(clinical_summary)

# Panel E: Missing data at baseline
cat("\n--- Panel E: Baseline Missingness ---\n")
all_table1_vars <- c(cont_vars, cat_vars, "PHQ_total", "GAD_total", "SWEMWBS_total")
miss_bl <- tibble(
  Variable = all_table1_vars,
  n_missing = sapply(all_table1_vars, function(v) sum(is.na(baseline[[v]]))),
  pct_missing = round(100 * n_missing / nrow(baseline), 2)
) %>%
  filter(n_missing > 0) %>%
  arrange(desc(pct_missing))
print(miss_bl)

# =============================================================================
# 4.2 Outcome Score Summaries by Condition × Timepoint
# =============================================================================
cat("\n=== 4.2 Outcome trajectories (observed) ===\n")

outcome_vars <- c("PHQ_total", "GAD_total", "SWEMWBS_total")

obs_summary <- df %>%
  group_by(Condition, Time) %>%
  summarise(
    across(all_of(outcome_vars),
           list(
             n    = ~sum(!is.na(.x)),
             mean = ~mean(.x, na.rm = TRUE),
             sd   = ~sd(.x, na.rm = TRUE)
           ),
           .names = "{.col}_{.fn}"),
    .groups = "drop"
  )

print(obs_summary, width = Inf)

# Save for later comparison with imputed
saveRDS(obs_summary, file.path(DIR_OUTPUT, "04_observed_outcome_summary.rds"))

# =============================================================================
# 4.3 Retention and Attrition
# =============================================================================
cat("\n=== 4.3 Retention ===\n")

# Define "present" as having at least one non-missing outcome item
phq_items  <- paste0("PHQ_", 1:8)
gad_items  <- paste0("GAD_", 1:7)
swem_items <- paste0("SWEMBS_", 1:7)
all_items  <- c(phq_items, gad_items, swem_items)

retention <- df %>%
  mutate(has_any_data = rowSums(!is.na(pick(all_of(all_items)))) > 0) %>%
  group_by(Condition, Time) %>%
  summarise(
    n_total = n(),
    n_present = sum(has_any_data),
    pct_present = round(100 * n_present / n_total, 2),
    .groups = "drop"
  )

print(retention)

# Differential attrition chi-square tests at each post-baseline timepoint
cat("\nDifferential attrition tests:\n")
for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
  sub <- df %>%
    filter(Time == tp) %>%
    mutate(missing = rowSums(!is.na(pick(all_of(all_items)))) == 0)
  tab <- table(sub$Condition, sub$missing)
  test <- chisq.test(tab)
  cat(sprintf("  %s: χ² = %.2f, df = %d, p = %.4f\n",
              tp, test$statistic, test$parameter, test$p.value))
}

# Cumulative retention: participants with data at all 4 timepoints
cat("\nComplete data across all 4 timepoints:\n")
complete_all4 <- df %>%
  mutate(has_any_data = rowSums(!is.na(pick(all_of(all_items)))) > 0) %>%
  group_by(Participant_ID, Condition) %>%
  summarise(n_timepoints = sum(has_any_data), .groups = "drop")

complete_summary <- complete_all4 %>%
  group_by(Condition) %>%
  summarise(
    n_total = n(),
    n_all4 = sum(n_timepoints == 4),
    pct_all4 = round(100 * n_all4 / n_total, 1),
    mean_timepoints = round(mean(n_timepoints), 2),
    .groups = "drop"
  )
print(complete_summary)

# Distribution of number of observed timepoints
cat("\nDistribution of observed timepoints:\n")
tp_dist <- complete_all4 %>%
  count(Condition, n_timepoints) %>%
  group_by(Condition) %>%
  mutate(pct = round(100 * n / sum(n), 2)) %>%
  ungroup()
print(tp_dist)

# =============================================================================
# 4.4 Distributional Checks
# =============================================================================
cat("\n=== 4.4 Distributional checks ===\n")

# Skewness and kurtosis
dist_stats <- df %>%
  group_by(Condition, Time) %>%
  summarise(
    across(all_of(outcome_vars),
           list(
             skew = ~psych::skew(.x, na.rm = TRUE),
             kurt = ~psych::kurtosi(.x, na.rm = TRUE),
             floor = ~mean(.x == 0, na.rm = TRUE),  # PHQ/GAD min = 0
             ceiling_phq = ~NA_real_,
             ceiling_gad = ~NA_real_
           ),
           .names = "{.col}_{.fn}"),
    .groups = "drop"
  )

# Floor/ceiling for each scale
floor_ceiling <- df %>%
  group_by(Condition, Time) %>%
  summarise(
    PHQ_floor   = round(100 * mean(PHQ_total == 0, na.rm = TRUE), 2),
    PHQ_ceiling = round(100 * mean(PHQ_total == 24, na.rm = TRUE), 2),
    GAD_floor   = round(100 * mean(GAD_total == 0, na.rm = TRUE), 2),
    GAD_ceiling = round(100 * mean(GAD_total == 21, na.rm = TRUE), 2),
    SWEM_floor  = round(100 * mean(SWEMWBS_total == 7, na.rm = TRUE), 2),
    SWEM_ceiling = round(100 * mean(SWEMWBS_total == 35, na.rm = TRUE), 2),
    .groups = "drop"
  )
cat("Floor/ceiling effects (%):\n")
print(floor_ceiling, width = Inf)

# Histograms by outcome × timepoint × condition
for (outcome in outcome_vars) {
  p <- df %>%
    filter(!is.na(.data[[outcome]])) %>%
    ggplot(aes(x = .data[[outcome]], fill = Condition)) +
    geom_histogram(bins = 20, alpha = 0.85, position = "identity",
                   color = "white", linewidth = 0.2) +
    facet_grid(Condition ~ Time) +
    scale_fill_shamiri +
    labs(title = sprintf("Distribution of %s by Condition and Timepoint", outcome),
         x = outcome, y = "Count") +
    theme(legend.position = "none")

  save_plot(sprintf("04_hist_%s.png", outcome), p,
            width = FIG_WIDTH_WIDE, height = FIG_HEIGHT)
}
cat("Histograms saved.\n")

# Q-Q plots at baseline
for (outcome in outcome_vars) {
  p <- df %>%
    filter(Time == "Baseline", !is.na(.data[[outcome]])) %>%
    ggplot(aes(sample = .data[[outcome]], color = Condition)) +
    stat_qq(alpha = 0.5, size = 1) +
    stat_qq_line(linewidth = 0.5) +
    facet_wrap(~Condition, nrow = 1) +
    scale_color_shamiri +
    labs(title = sprintf("Q-Q Plot: %s at Baseline", outcome),
         x = "Theoretical Quantiles", y = "Sample Quantiles") +
    theme(legend.position = "none")

  save_plot(sprintf("04_qq_%s_baseline.png", outcome), p)
}
cat("Q-Q plots saved.\n")

# =============================================================================
# 4.5 Clinical Elevation at Baseline
# =============================================================================
cat("\n=== 4.5 Clinical elevation at baseline ===\n")

elev <- baseline %>%
  filter(!is.na(PHQ_total) | !is.na(GAD_total)) %>%
  mutate(
    PHQ_elevated = PHQ_total >= 10,
    GAD_elevated = GAD_total >= 10,
    Either_elevated = PHQ_elevated | GAD_elevated
  )

for (elev_var in c("PHQ_elevated", "GAD_elevated", "Either_elevated")) {
  cat(sprintf("\n%s:\n", elev_var))
  tbl <- elev %>%
    filter(!is.na(.data[[elev_var]])) %>%
    group_by(Condition) %>%
    summarise(
      n_total = n(),
      n_elev  = sum(.data[[elev_var]], na.rm = TRUE),
      pct     = round(100 * n_elev / n_total, 2),
      .groups = "drop"
    )
  print(tbl)

  # Chi-square test
  tab <- table(elev[[elev_var]], elev$Condition)
  test <- chisq.test(tab)
  cat(sprintf("  χ² = %.2f, df = %d, p = %.4f\n",
              test$statistic, test$parameter, test$p.value))
}

# =============================================================================
# 4.6 Attention Check Summary
# =============================================================================
cat("\n=== 4.6 Attention check summary ===\n")

attn <- df %>%
  filter(!is.na(GAD_Check)) %>%
  mutate(Attention_Fail = as.integer(GAD_Check != 0))

attn_summary <- attn %>%
  group_by(Condition, Time) %>%
  summarise(
    n_total = n(),
    n_fail = sum(Attention_Fail),
    pct_fail = round(100 * n_fail / n_total, 2),
    .groups = "drop"
  )
print(attn_summary)

# Chi-square at each timepoint
for (tp in levels(df$Time)) {
  sub <- attn %>% filter(Time == tp)
  tab <- table(sub$Attention_Fail, sub$Condition)
  tryCatch({
    test <- chisq.test(tab)
    cat(sprintf("  %s: χ² = %.2f, p = %.4f\n",
                tp, test$statistic, test$p.value))
  }, error = function(e) {
    cat(sprintf("  %s: test failed (%s)\n", tp, conditionMessage(e)))
  })
}

# =============================================================================
# 4.7 Supplementary: Imputed vs. Observed Outcome Means
# =============================================================================
cat("\n=== 4.7 Imputed vs. observed comparison ===\n")

# Load completed datasets (from Step 3)
imp_file <- file.path(DIR_OUTPUT, "completed_datasets.rds")
if (file.exists(imp_file)) {
  completed <- readRDS(imp_file)
  cat(sprintf("Loaded %d imputed datasets.\n", length(completed)))

  # Compute mean across all imputations
  imp_means <- bind_rows(
    lapply(seq_along(completed), function(m) {
      completed[[m]] %>%
        group_by(Condition, Time) %>%
        summarise(
          across(all_of(outcome_vars),
                 list(mean = ~mean(.x, na.rm = TRUE)),
                 .names = "{.col}_{.fn}"),
          .groups = "drop"
        ) %>%
        mutate(imp = m)
    })
  ) %>%
    group_by(Condition, Time) %>%
    summarise(
      across(ends_with("_mean"), ~mean(.x, na.rm = TRUE)),
      .groups = "drop"
    )

  cat(sprintf("\nImputed outcome means (averaged across %d imputations):\n", length(completed)))
  print(imp_means, width = Inf)

  # Side-by-side comparison
  comparison <- obs_summary %>%
    select(Condition, Time,
           PHQ_obs = PHQ_total_mean,
           GAD_obs = GAD_total_mean,
           SWEM_obs = SWEMWBS_total_mean) %>%
    left_join(
      imp_means %>%
        rename(PHQ_imp = PHQ_total_mean,
               GAD_imp = GAD_total_mean,
               SWEM_imp = SWEMWBS_total_mean),
      by = c("Condition", "Time")
    ) %>%
    mutate(
      PHQ_diff  = round(PHQ_imp - PHQ_obs, 2),
      GAD_diff  = round(GAD_imp - GAD_obs, 2),
      SWEM_diff = round(SWEM_imp - SWEM_obs, 2)
    )

  cat("\nObserved vs. Imputed mean differences:\n")
  print(comparison, width = Inf)

  saveRDS(comparison, file.path(DIR_OUTPUT, "04_imputed_vs_observed.rds"))
} else {
  cat("Imputed datasets not yet available. Run 03_imputation.R first.\n")
  cat("Skipping Section 4.7.\n")
}

# =============================================================================
# 4.8 Spillover Distribution in TAU
# =============================================================================
cat("\n=== 4.8 Spillover distribution ===\n")

# Spillover_Level is at participant level — take one row per participant
spillover_summary <- df %>%
  filter(Time == "Endpoint") %>%
  group_by(Condition) %>%
  count(Spillover_Level) %>%
  mutate(pct = round(100 * n / sum(n), 2)) %>%
  ungroup()

cat("Spillover distribution by condition (at Endpoint):\n")
print(spillover_summary)

# TAU only
cat("\nTAU only:\n")
tau_spillover <- spillover_summary %>% filter(Condition == "TAU")
print(tau_spillover)

# =============================================================================
# 4.9 Trajectory Visualization (Observed)
# =============================================================================
cat("\n=== 4.9 Observed trajectory plots ===\n")

# Map Time to numeric weeks for x-axis
time_weeks <- c("Baseline" = 0, "Midpoint" = 2, "Endpoint" = 4, "1-Month FU" = 8)

for (outcome in outcome_vars) {
  plot_data <- df %>%
    filter(!is.na(.data[[outcome]])) %>%
    mutate(Week = time_weeks[as.character(Time)]) %>%
    group_by(Condition, Week) %>%
    summarise(
      mean_val = mean(.data[[outcome]], na.rm = TRUE),
      se_val   = sd(.data[[outcome]], na.rm = TRUE) / sqrt(sum(!is.na(.data[[outcome]]))),
      ci_lower = mean_val - 1.96 * se_val,
      ci_upper = mean_val + 1.96 * se_val,
      .groups  = "drop"
    )

  p <- ggplot(plot_data, aes(x = Week, y = mean_val, color = Condition, group = Condition)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                  width = 0.3, linewidth = 0.5) +
    scale_color_shamiri +
    scale_x_continuous(breaks = c(0, 2, 4, 8),
                       labels = c("0\n(Baseline)", "2\n(Midpoint)",
                                  "4\n(Endpoint)", "8\n(1-Mo FU)")) +
    labs(title = sprintf("Observed %s Trajectories by Condition",
                         gsub("_total", "", outcome)),
         x = "Weeks Since Baseline", y = sprintf("Mean %s", outcome),
         color = "Condition")

  save_plot(sprintf("04_trajectory_%s_observed.png", outcome), p,
            width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)
}
cat("Trajectory plots saved.\n")

# =============================================================================
# Save all results
# =============================================================================
cat("\n=== Saving Step 4 outputs ===\n")

saveRDS(list(
  retention       = retention,
  complete_all4   = complete_summary,
  floor_ceiling   = floor_ceiling,
  obs_summary     = obs_summary,
  attn_summary    = attn_summary,
  spillover       = spillover_summary
), file.path(DIR_OUTPUT, "step4_descriptives_results.rds"))

cat("Step 4 results saved.\n")
cat("\n=== Step 4 Complete ===\n")

impX <- readRDS("output/imp_mice_object.rds")
nrow(impX$loggedEvents)
table(impX$loggedEvents$meth)   # which imputation method is logging
table(impX$loggedEvents$out)    # what's being dropped (usually collinear cols)
head(impX$loggedEvents, 20)
