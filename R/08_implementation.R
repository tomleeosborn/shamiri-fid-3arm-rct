# =============================================================================
# 08_implementation.R — Shamiri FID 3-Arm RCT: Step 8 Implementation Outcomes
# =============================================================================
# Depends on: 01_data_cleaning.R → AnansiTrial2_cleaned.rds
# Note: Acceptability (8.3) and Fidelity (8.4) are calculated separately.
#       This script covers Penetration (8.1) and Retention (8.2) only.
# =============================================================================

source(file.path("R", "00_setup.R"))

cat("=== Step 8: Implementation Outcomes ===\n")

# ---- Load data ----
df <- readRDS(file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.rds"))
cat(sprintf("Loaded cleaned data: %d rows × %d columns\n", nrow(df), ncol(df)))

baseline <- df %>% filter(Time == "Baseline")

# Item names for "has any data" definition
phq_items  <- paste0("PHQ_", 1:8)
gad_items  <- paste0("GAD_", 1:7)
swem_items <- paste0("SWEMBS_", 1:7)
all_items  <- c(phq_items, gad_items, swem_items)

# =============================================================================
# 8.1 Penetration
# =============================================================================
cat("\n=== 8.1 Penetration ===\n")
cat("NOTE: Penetration requires session attendance data (not in AnansiTrial2_long.csv).\n")
cat("If attendance data is available, load it here and compute penetration rates.\n")
cat("For now, this section provides the framework.\n\n")

# Wilson score CI function
wilson_ci <- function(x, n, conf.level = 0.95) {
  z <- qnorm(1 - (1 - conf.level) / 2)
  p_hat <- x / n
  denom <- 1 + z^2 / n
  center <- (p_hat + z^2 / (2 * n)) / denom
  margin <- z * sqrt((p_hat * (1 - p_hat) + z^2 / (4 * n)) / n) / denom
  list(estimate = p_hat, lower = max(0, center - margin), upper = min(1, center + margin))
}

# Framework: compute penetration if attendance data exists
attendance_file <- file.path(DIR_DATA, "session_attendance.csv")
if (file.exists(attendance_file)) {
  cat("Session attendance data found. Computing penetration...\n")
  attendance <- read_csv(attendance_file, show_col_types = FALSE)

  # Penetration: proportion attending ≥ 1 session among those randomized to intervention
  for (cond in c("Centralized", "Decentralized")) {
    n_randomized <- sum(baseline$Condition == cond)
    # Adjust this logic based on actual attendance data structure
    n_attended <- attendance %>%
      filter(Condition == cond) %>%
      group_by(Participant_ID) %>%
      summarise(sessions = n(), .groups = "drop") %>%
      filter(sessions >= 1) %>%
      nrow()

    ci <- wilson_ci(n_attended, n_randomized)
    cat(sprintf("  %s: %d / %d = %.2f%% [95%% CI: %.2f%%–%.2f%%]\n",
                cond, n_attended, n_randomized,
                100 * ci$estimate, 100 * ci$lower, 100 * ci$upper))
  }
} else {
  cat("Session attendance file not found at:\n  ", attendance_file, "\n")
  cat("Skipping penetration calculation. Add attendance data and re-run.\n")

  # Report randomized counts for reference
  cat("\nRandomized participants per arm:\n")
  print(baseline %>% count(Condition))
}

# =============================================================================
# 8.2 Retention
# =============================================================================
cat("\n=== 8.2 Retention ===\n")

# Define "present" as having at least one non-missing outcome item
df <- df %>%
  mutate(has_any_data = rowSums(!is.na(pick(all_of(all_items)))) > 0)

# ---- 8.2.1 Retention rates by arm × timepoint ----
retention <- df %>%
  group_by(Condition, Time) %>%
  summarise(
    n_total   = n(),
    n_present = sum(has_any_data),
    pct       = round(100 * n_present / n_total, 2),
    .groups   = "drop"
  )

cat("\nRetention rates:\n")
print(retention)

# Wilson CIs for retention rates
retention_ci <- retention %>%
  rowwise() %>%
  mutate(
    ci = list(wilson_ci(n_present, n_total)),
    ci_lower = round(100 * ci$lower, 2),
    ci_upper = round(100 * ci$upper, 2)
  ) %>%
  ungroup() %>%
  select(-ci)

cat("\nRetention with 95% Wilson CIs:\n")
print(retention_ci)

# ---- 8.2.2 Differential attrition tests ----
cat("\n--- Differential attrition tests ---\n")

for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
  sub <- df %>% filter(Time == tp)
  tab <- table(sub$Condition, sub$has_any_data)

  # Omnibus chi-square
  test <- chisq.test(tab)
  cat(sprintf("\n%s: χ²(2) = %.2f, p = %.3f", tp, test$statistic, test$p.value))

  if (test$p.value < 0.05) {
    cat(" *\n")
    # Pairwise comparisons
    conds <- levels(sub$Condition)
    for (i in 1:(length(conds) - 1)) {
      for (j in (i + 1):length(conds)) {
        pair_sub <- sub %>% filter(Condition %in% c(conds[i], conds[j]))
        pair_tab <- table(pair_sub$Condition, pair_sub$has_any_data)
        pair_test <- chisq.test(pair_tab)
        cat(sprintf("  %s vs %s: χ² = %.2f, p = %.3f\n",
                    conds[i], conds[j], pair_test$statistic, pair_test$p.value))
      }
    }
  } else {
    cat("\n")
  }
}

# ---- 8.2.3 Supplementary: Retention by school, gender, form ----
cat("\n--- Retention by school ---\n")
retention_school <- df %>%
  filter(Time != "Baseline") %>%
  group_by(School_Name, Time) %>%
  summarise(
    n = n(),
    n_present = sum(has_any_data),
    pct = round(100 * n_present / n, 2),
    .groups = "drop"
  ) %>%
  pivot_wider(names_from = Time, values_from = c(n_present, pct),
              names_glue = "{Time}_{.value}")
print(retention_school)

cat("\n--- Retention by gender ---\n")
retention_gender <- df %>%
  filter(Time != "Baseline", !is.na(Gender)) %>%
  group_by(Gender, Time) %>%
  summarise(
    n = n(),
    n_present = sum(has_any_data),
    pct = round(100 * n_present / n, 2),
    .groups = "drop"
  )
print(retention_gender)

cat("\n--- Retention by form ---\n")
retention_form <- df %>%
  filter(Time != "Baseline", !is.na(Form)) %>%
  group_by(Form, Time) %>%
  summarise(
    n = n(),
    n_present = sum(has_any_data),
    pct = round(100 * n_present / n, 2),
    .groups = "drop"
  )
print(retention_form)

# ---- 8.2.4 Cumulative retention ----
cat("\n--- Cumulative retention patterns ---\n")

participant_tp <- df %>%
  group_by(Participant_ID, Condition) %>%
  summarise(
    n_timepoints_present = sum(has_any_data),
    .groups = "drop"
  )

# Distribution of timepoints with data
tp_dist <- participant_tp %>%
  count(Condition, n_timepoints_present) %>%
  group_by(Condition) %>%
  mutate(pct = round(100 * n / sum(n), 2)) %>%
  ungroup()

cat("Distribution of timepoints with data:\n")
print(tp_dist)

# ---- 8.2.5 CONSORT flow table ----
cat("\n--- CONSORT flow data ---\n")

consort <- df %>%
  group_by(Time) %>%
  summarise(
    Total           = n(),
    Total_present   = sum(has_any_data),
    Centralized     = sum(has_any_data & Condition == "Centralized"),
    Decentralized   = sum(has_any_data & Condition == "Decentralized"),
    TAU             = sum(has_any_data & Condition == "TAU"),
    .groups = "drop"
  )

cat("CONSORT flow:\n")
print(consort)

# ---- 8.2.5b CONSORT attrition — manuscript-ready numbers ----
cat("\n--- CONSORT attrition (manuscript-ready) ---\n")

# Build attrition table: N randomized, N analyzed, N lost, % retained per arm × timepoint
baseline_n <- baseline %>% count(Condition, name = "N_randomized")

consort_manuscript <- df %>%
  filter(Time != "Baseline") %>%
  group_by(Condition, Time) %>%
  summarise(
    N_analyzed = sum(has_any_data),
    N_missing  = sum(!has_any_data),
    .groups = "drop"
  ) %>%
  left_join(baseline_n, by = "Condition") %>%
  mutate(
    N_lost     = N_randomized - N_analyzed,
    Pct_retained = round(100 * N_analyzed / N_randomized, 1),
    Pct_attrition = round(100 * N_lost / N_randomized, 1)
  ) %>%
  select(Condition, Time, N_randomized, N_analyzed, N_lost, Pct_retained, Pct_attrition)

cat("\nCONSORT attrition table:\n")
print(consort_manuscript, n = Inf)

# Overall attrition at each timepoint (all arms combined)
consort_overall <- consort_manuscript %>%
  group_by(Time) %>%
  summarise(
    N_randomized = sum(N_randomized),
    N_analyzed   = sum(N_analyzed),
    N_lost       = sum(N_lost),
    Pct_retained = round(100 * N_analyzed / N_randomized, 1),
    .groups = "drop"
  )
cat("\nOverall attrition:\n")
print(consort_overall)

# ---- 8.2.5c Full retention table: N with data per outcome × arm × timepoint ----
cat("\n--- Full retention by outcome × arm × timepoint ---\n")

phq_items  <- paste0("PHQ_", 1:8)
gad_items  <- paste0("GAD_", 1:7)
swem_items <- paste0("SWEMBS_", 1:7)

retention_by_outcome <- df %>%
  mutate(
    has_PHQ  = rowSums(!is.na(pick(all_of(phq_items)))) > 0,
    has_GAD  = rowSums(!is.na(pick(all_of(gad_items)))) > 0,
    has_SWEM = rowSums(!is.na(pick(all_of(swem_items)))) > 0
  ) %>%
  group_by(Condition, Time) %>%
  summarise(
    N = n(),
    PHQ_n   = sum(has_PHQ),
    PHQ_pct = round(100 * PHQ_n / N, 1),
    GAD_n   = sum(has_GAD),
    GAD_pct = round(100 * GAD_n / N, 1),
    SWEM_n  = sum(has_SWEM),
    SWEM_pct = round(100 * SWEM_n / N, 1),
    Any_n   = sum(has_any_data),
    Any_pct = round(100 * Any_n / N, 1),
    .groups = "drop"
  )

cat("\nRetention by outcome × arm × timepoint:\n")
print(retention_by_outcome, n = Inf, width = Inf)

# Manuscript inline text
cat("\n--- Manuscript inline numbers ---\n")
for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
  cat(sprintf("\n%s:\n", tp))
  tp_data <- consort_manuscript %>% filter(Time == tp)
  for (i in seq_len(nrow(tp_data))) {
    row <- tp_data[i, ]
    cat(sprintf("  %s: %d/%d (%.1f%%) retained, %d lost\n",
                row$Condition, row$N_analyzed, row$N_randomized,
                row$Pct_retained, row$N_lost))
  }
  overall_tp <- consort_overall %>% filter(Time == tp)
  cat(sprintf("  Overall: %d/%d (%.1f%%) retained\n",
              overall_tp$N_analyzed, overall_tp$N_randomized, overall_tp$Pct_retained))
}

# ---- 8.2.6 Retention figure ----
cat("\n--- Retention figure ---\n")

p_retention <- retention %>%
  filter(Time != "Baseline") %>%
  ggplot(aes(x = Time, y = pct, fill = Condition)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_shamiri +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20)) +
  geom_text(aes(label = sprintf("%.0f%%", pct)),
            position = position_dodge(width = 0.8), vjust = -0.5,
            family = "Urbanist", size = 3) +
  labs(title = "Data Availability by Condition and Timepoint",
       subtitle = "% of participants with ≥ 1 non-missing outcome item",
       x = NULL, y = "% with outcome data",
       fill = "Condition")

save_plot("08_retention_by_condition.png", p_retention)
cat("Retention figure saved.\n")

# ---- 8.2.7 Retention by school figure ----
retention_school_long <- df %>%
  filter(Time != "Baseline") %>%
  group_by(School_Name, Time) %>%
  summarise(
    pct = round(100 * mean(has_any_data), 2),
    .groups = "drop"
  )

p_school <- ggplot(retention_school_long,
                   aes(x = Time, y = pct, group = School_Name, color = School_Name)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2) +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20)) +
  labs(title = "Retention by School and Timepoint",
       x = NULL, y = "% with outcome data",
       color = "School") +
  theme(legend.position = "right")

save_plot("08_retention_by_school.png", p_school, width = FIG_WIDTH_WIDE)
cat("School retention figure saved.\n")

# =============================================================================
# Save results
# =============================================================================
cat("\n=== Saving Step 8 outputs ===\n")

saveRDS(list(
  retention           = retention,
  retention_ci        = retention_ci,
  tp_dist             = tp_dist,
  consort             = consort,
  consort_manuscript  = consort_manuscript,
  consort_overall     = consort_overall,
  retention_by_outcome = retention_by_outcome,
  retention_school    = retention_school_long,
  retention_gender    = retention_gender,
  retention_form      = retention_form
), file.path(DIR_OUTPUT, "step8_implementation_results.rds"))

cat("Step 8 results saved.\n")
cat("\n=== Step 8 Complete ===\n")
