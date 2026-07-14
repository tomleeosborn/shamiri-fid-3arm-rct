# =============================================================================
# 02_missingness.R — Shamiri FID 3-Arm RCT: Step 2
# =============================================================================
# Implements Step 2 of the Analytical Plan: Missingness Characterization
#   2.1 Tabulate item-level missingness
#   2.2 Whole-scale vs. partial missingness
#   2.3 Missingness by school
#   2.4 Missingness patterns across timepoints
#   2.5 Demographic and covariate missingness
#   2.6 Visualize missingness patterns
#   2.7 Assess missingness mechanism
#   2.8 Auxiliary variable screening for imputation
# =============================================================================

# ---- Source setup ----
source(file.path("R", "00_setup.R"))

# ---- Load cleaned data ----
df <- readRDS(file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.rds"))
cat("Loaded cleaned data:", nrow(df), "rows x", ncol(df), "columns\n")

# ---- Item references ----
phq_items  <- paste0("PHQ_", 1:8)
gad_items  <- paste0("GAD_", 1:7)
swem_items <- paste0("SWEMBS_", 1:7)
all_outcome_items <- c(phq_items, gad_items, swem_items)

# =============================================================================
# 2.1 Tabulate Item-Level Missingness
# =============================================================================
cat("\n=== 2.1 Item-level missingness ===\n")

# Per item × timepoint
item_miss_by_time <- df %>%
  pivot_longer(cols = all_of(all_outcome_items), names_to = "item", values_to = "value") %>%
  group_by(item, Time) %>%
  summarise(
    n_total   = n(),
    n_missing = sum(is.na(value)),
    pct_missing = round(100 * n_missing / n_total, 1),
    .groups = "drop"
  ) %>%
  pivot_wider(
    names_from  = Time,
    values_from = c(n_missing, pct_missing),
    names_glue  = "{Time}_{.value}"
  )

# Per item × condition × timepoint
item_miss_by_cond_time <- df %>%
  pivot_longer(cols = all_of(all_outcome_items), names_to = "item", values_to = "value") %>%
  group_by(item, Condition, Time) %>%
  summarise(
    n_total   = n(),
    n_missing = sum(is.na(value)),
    pct_missing = round(100 * n_missing / n_total, 1),
    .groups = "drop"
  )

cat("Item-level missingness summary (overall range):\n")
overall_item_miss <- df %>%
  summarise(across(all_of(all_outcome_items), ~round(100 * mean(is.na(.)), 1)))
print(t(overall_item_miss))

# =============================================================================
# 2.1b Scale-Total Missingness by Arm × Timepoint (Manuscript Table)
# =============================================================================
cat("\n=== 2.1b Scale-total missingness by arm × timepoint ===\n")

scale_miss <- df %>%
  group_by(Condition, Time) %>%
  summarise(
    N = n(),
    PHQ_n_obs     = sum(!is.na(PHQ_total)),
    PHQ_n_miss    = sum(is.na(PHQ_total)),
    PHQ_pct_miss  = round(100 * PHQ_n_miss / N, 1),
    GAD_n_obs     = sum(!is.na(GAD_total)),
    GAD_n_miss    = sum(is.na(GAD_total)),
    GAD_pct_miss  = round(100 * GAD_n_miss / N, 1),
    SWEM_n_obs    = sum(!is.na(SWEMWBS_total)),
    SWEM_n_miss   = sum(is.na(SWEMWBS_total)),
    SWEM_pct_miss = round(100 * SWEM_n_miss / N, 1),
    .groups = "drop"
  )

cat("\nScale-total missingness:\n")
print(scale_miss, n = Inf, width = Inf)

# Overall (all arms combined) by timepoint
scale_miss_overall <- df %>%
  group_by(Time) %>%
  summarise(
    N = n(),
    PHQ_n_miss   = sum(is.na(PHQ_total)),
    PHQ_pct_miss = round(100 * PHQ_n_miss / N, 1),
    GAD_n_miss   = sum(is.na(GAD_total)),
    GAD_pct_miss = round(100 * GAD_n_miss / N, 1),
    SWEM_n_miss  = sum(is.na(SWEMWBS_total)),
    SWEM_pct_miss = round(100 * SWEM_n_miss / N, 1),
    .groups = "drop"
  )

cat("\nOverall missingness by timepoint:\n")
print(scale_miss_overall)

# Tidy long-format version for export (observed vs missing by condition × timepoint)
scale_miss_long <- df %>%
  select(Participant_ID, Condition, Time, PHQ_total, GAD_total, SWEMWBS_total) %>%
  pivot_longer(cols = c(PHQ_total, GAD_total, SWEMWBS_total),
               names_to = "Outcome", values_to = "value") %>%
  mutate(Outcome = recode(Outcome,
    PHQ_total = "PHQ-8", GAD_total = "GAD-7", SWEMWBS_total = "SWEMWBS")) %>%
  group_by(Outcome, Condition, Time) %>%
  summarise(
    N = n(),
    n_observed = sum(!is.na(value)),
    n_missing  = sum(is.na(value)),
    pct_missing = round(100 * n_missing / N, 1),
    .groups = "drop"
  )

cat("\nLong-format missingness table (for export):\n")
print(scale_miss_long, n = 40)

# =============================================================================
# 2.2 Whole-Scale vs. Partial Missingness
# =============================================================================
cat("\n=== 2.2 Whole-scale vs. partial missingness ===\n")

classify_missingness <- function(data, items, scale_name) {
  data %>%
    mutate(
      n_obs_scale = rowSums(!is.na(pick(all_of(items)))),
      n_items     = length(items),
      miss_type   = case_when(
        n_obs_scale == n_items ~ "Complete",
        n_obs_scale == 0       ~ "Whole-scale missing",
        TRUE                   ~ "Partial"
      )
    ) %>%
    group_by(Condition, Time, miss_type) %>%
    summarise(n = n(), .groups = "drop") %>%
    mutate(scale = scale_name)
}

miss_pattern_phq  <- classify_missingness(df, phq_items,  "PHQ-8")
miss_pattern_gad  <- classify_missingness(df, gad_items,  "GAD-7")
miss_pattern_swem <- classify_missingness(df, swem_items, "SWEMWBS")

miss_patterns_all <- bind_rows(miss_pattern_phq, miss_pattern_gad, miss_pattern_swem)

# Summary
cat("Whole-scale vs. partial summary (aggregated across conditions):\n")
miss_patterns_all %>%
  group_by(scale, Time, miss_type) %>%
  summarise(n = sum(n), .groups = "drop") %>%
  pivot_wider(names_from = miss_type, values_from = n, values_fill = 0) %>%
  print(n = 50)

# =============================================================================
# 2.3 Missingness by School
# =============================================================================
cat("\n=== 2.3 Missingness by school ===\n")

# For each school × timepoint: proportion of participants with any outcome missing
school_miss <- df %>%
  mutate(any_outcome_miss = rowSums(is.na(pick(all_of(all_outcome_items)))) > 0) %>%
  group_by(School_Name, Time) %>%
  summarise(
    n_total = n(),
    n_miss  = sum(any_outcome_miss),
    pct_miss = round(100 * n_miss / n_total, 1),
    .groups = "drop"
  )

cat("Missingness by school × timepoint:\n")
school_miss %>%
  pivot_wider(names_from = Time, values_from = c(n_miss, pct_miss),
              names_glue = "{Time}_{.value}") %>%
  print(n = 20)

# =============================================================================
# 2.4 Missingness Patterns Across Timepoints
# =============================================================================
cat("\n=== 2.4 Missingness patterns ===\n")

# Define "present" = at least one outcome item non-missing at that timepoint
presence <- df %>%
  mutate(present = as.integer(rowSums(!is.na(pick(all_of(all_outcome_items)))) > 0)) %>%
  select(Participant_ID, Condition, Time, present) %>%
  pivot_wider(names_from = Time, values_from = present,
              names_sort = TRUE) %>%
  mutate(
    pattern = paste0(Baseline, Midpoint, Endpoint, `1-Month FU`),
    # Classify as monotone or non-monotone
    is_monotone = case_when(
      pattern == "1111" ~ TRUE,   # Complete
      pattern == "1000" ~ TRUE,   # Baseline only
      pattern == "1100" ~ TRUE,   # Dropout after midpoint
      pattern == "1110" ~ TRUE,   # Dropout after endpoint
      TRUE ~ FALSE                # Non-monotone (intermittent)
    )
  )

# Pattern frequencies
pattern_freq <- presence %>%
  count(pattern, sort = TRUE) %>%
  mutate(pct = round(100 * n / sum(n), 1))

cat("Most common patterns:\n")
print(head(pattern_freq, 15))

# By condition
pattern_by_cond <- presence %>%
  group_by(Condition) %>%
  summarise(
    n_total      = n(),
    n_monotone   = sum(is_monotone),
    pct_monotone = round(100 * n_monotone / n_total, 1),
    n_complete   = sum(pattern == "1111"),
    pct_complete = round(100 * n_complete / n_total, 1),
    n_baseline_only = sum(pattern == "1000"),
    .groups = "drop"
  )
cat("\nPattern summary by condition:\n")
print(pattern_by_cond)

# =============================================================================
# 2.5 Demographic and Covariate Missingness
# =============================================================================
cat("\n=== 2.5 Demographic/covariate missingness ===\n")

demo_vars <- c("Age", "Gender", "Form", "Home", "Religion", "Siblings",
               "Parents_Home", "Parents_Dead", "Fathers_Education",
               "Mothers_Education", "Co_Curricular", "Sports",
               "Perceived_Academic_Abilities", "Tribe", "County",
               "GAD_Check", "PHQ_Functioning", "GAD_Functioning")

# At baseline only
baseline <- df %>% filter(Time == "Baseline")

demo_miss <- tibble(
  Variable = demo_vars,
  n_total  = nrow(baseline),
  n_missing = sapply(demo_vars, function(v) sum(is.na(baseline[[v]]))),
  pct_missing = round(100 * n_missing / n_total, 1)
) %>%
  arrange(desc(pct_missing))

cat("Covariate missingness at baseline:\n")
print(demo_miss, n = 25)

# =============================================================================
# 2.6 Visualize Missingness Patterns
# =============================================================================
cat("\n=== 2.6 Creating missingness visualizations ===\n")

# Missingness heatmap: items × timepoints
miss_heatmap_data <- df %>%
  select(Participant_ID, Condition, Time, all_of(all_outcome_items)) %>%
  pivot_longer(cols = all_of(all_outcome_items),
               names_to = "item", values_to = "value") %>%
  mutate(
    is_missing = is.na(value),
    item = factor(item, levels = all_outcome_items)
  )

p_heatmap <- miss_heatmap_data %>%
  group_by(item, Time) %>%
  summarise(pct_miss = 100 * mean(is_missing), .groups = "drop") %>%
  ggplot(aes(x = Time, y = item, fill = pct_miss)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient(low = SHAMIRI_OFFWHITE, high = SHAMIRI_NAVY,
                      name = "% Missing") +
  labs(title = "Item-Level Missingness by Timepoint",
       x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot("02_missingness_heatmap.png", p_heatmap, width = 8, height = 7)

# Missingness by condition × timepoint (bar chart)
retention_data <- df %>%
  mutate(all_miss = rowSums(is.na(pick(all_of(all_outcome_items)))) == length(all_outcome_items)) %>%
  group_by(Condition, Time) %>%
  summarise(
    n_total = n(),
    n_present = sum(!all_miss),
    pct_present = 100 * n_present / n_total,
    .groups = "drop"
  )

p_retention <- ggplot(retention_data, aes(x = Time, y = pct_present, fill = Condition)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_shamiri +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20)) +
  labs(title = "Data Availability by Condition and Timepoint",
       y = "% with outcome data", x = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot("02_retention_by_condition.png", p_retention)

# =============================================================================
# 2.7 Assess Missingness Mechanism
# =============================================================================
cat("\n=== 2.7 Missingness mechanism assessment ===\n")

# Create binary "missing at timepoint T" for each post-baseline timepoint
# Definition: ALL outcome items are NA at that timepoint
baseline_chars <- df %>%
  filter(Time == "Baseline") %>%
  select(Participant_ID, Condition, School_Name, School_county,
         Age, Gender, Form, GAD_Check,
         all_of(phq_items), all_of(gad_items), all_of(swem_items)) %>%
  # Compute baseline mean item scores as summary
  mutate(
    PHQ_mean_bl  = rowMeans(pick(all_of(phq_items)), na.rm = TRUE),
    GAD_mean_bl  = rowMeans(pick(all_of(gad_items)), na.rm = TRUE),
    SWEM_mean_bl = rowMeans(pick(all_of(swem_items)), na.rm = TRUE)
  ) %>%
  select(Participant_ID, Condition, School_Name, School_county, GAD_Check,
         Age, Gender, Form, PHQ_mean_bl, GAD_mean_bl, SWEM_mean_bl)

# Missingness indicators at each post-baseline timepoint
miss_indicators <- df %>%
  filter(Time != "Baseline") %>%
  mutate(
    all_missing = rowSums(is.na(pick(all_of(all_outcome_items)))) == length(all_outcome_items)
  ) %>%
  select(Participant_ID, Time, all_missing)

# Merge baseline characteristics with missingness
miss_analysis <- miss_indicators %>%
  left_join(baseline_chars, by = "Participant_ID")

# Logistic regressions predicting missingness
cat("\nLogistic regression: predictors of missingness\n")
for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
  cat(sprintf("\n--- %s ---\n", tp))
  sub <- miss_analysis %>%
    filter(Time == tp) %>%
    mutate(miss_bin = as.integer(all_missing))

  # Model: Condition + baseline severity + demographics
  tryCatch({
    mod <- glm(miss_bin ~ Condition + PHQ_mean_bl + GAD_mean_bl + Age + Gender + Form,
               data = sub, family = binomial)
    s <- summary(mod)
    cat("Key predictors (p < 0.10):\n")
    coefs <- as.data.frame(s$coefficients)
    sig_rows <- coefs[coefs[, 4] < 0.10, , drop = FALSE]
    if (nrow(sig_rows) > 0) {
      print(round(sig_rows, 4))
    } else {
      cat("  None\n")
    }
  }, error = function(e) {
    cat("  Model failed:", conditionMessage(e), "\n")
  })
}

# Little's MCAR test (if naniar is available)
mcar_result_saved <- NULL
tryCatch({
  library(naniar)
  mcar_data <- df %>% select(all_of(all_outcome_items))
  mcar_result <- mcar_test(mcar_data)
  cat(sprintf("\nLittle's MCAR test: statistic=%.2f, df=%d, p=%.6f\n",
    mcar_result$statistic, mcar_result$df, mcar_result$p.value))
  if (mcar_result$p.value < 0.05) {
    cat("  -> MCAR rejected. Proceed under MAR assumption.\n")
  } else {
    cat("  -> MCAR not rejected.\n")
  }
  mcar_result_saved <- tibble(
    Test = "Little's MCAR",
    Statistic = round(mcar_result$statistic, 2),
    df = mcar_result$df,
    p_value = mcar_result$p.value,
    Conclusion = ifelse(mcar_result$p.value < 0.05,
                        "MCAR rejected → proceed under MAR",
                        "MCAR not rejected")
  )
}, error = function(e) {
  cat("naniar not available; skipping Little's MCAR test\n")
})

# ---- 2.7b Manuscript-ready missingness mechanism summary ----
cat("\n--- Manuscript missingness mechanism summary ---\n")

# Refit logistic regressions and capture coefficients in a table
miss_mechanism_table <- list()

for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
  sub <- miss_analysis %>%
    filter(Time == tp) %>%
    mutate(miss_bin = as.integer(all_missing))

  tryCatch({
    mod <- glm(miss_bin ~ Condition + PHQ_mean_bl + GAD_mean_bl + Age + Gender + Form,
               data = sub, family = binomial)
    s <- summary(mod)
    coefs_df <- as.data.frame(s$coefficients) %>%
      tibble::rownames_to_column("Term") %>%
      mutate(
        Timepoint = tp,
        OR = round(exp(Estimate), 2),
        p = `Pr(>|z|)`,
        sig = ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ifelse(p < 0.10, "+", "")))
      ) %>%
      select(Timepoint, Term, Estimate, SE = `Std. Error`, OR, p, sig)
    miss_mechanism_table[[tp]] <- coefs_df
  }, error = function(e) NULL)
}

miss_mechanism_df <- bind_rows(miss_mechanism_table)

cat("\nLogistic regression coefficients (predicting all-missing):\n")
# Show only key predictors (Condition, baseline severity)
key_predictors <- miss_mechanism_df %>%
  filter(grepl("Condition|PHQ_mean_bl|GAD_mean_bl", Term))
print(as.data.frame(key_predictors))

cat("\nManuscript summary:\n")
# Check if Condition predicts missingness (differential attrition)
cond_sig <- key_predictors %>% filter(grepl("Condition", Term) & p < 0.05)
if (nrow(cond_sig) > 0) {
  cat("  WARNING: Condition significantly predicts missingness at some timepoints (differential attrition).\n")
  print(as.data.frame(cond_sig))
} else {
  cat("  Condition does NOT significantly predict missingness at any timepoint (no differential attrition by arm).\n")
}

# Check if baseline severity predicts missingness
severity_sig <- key_predictors %>% filter(grepl("PHQ_mean|GAD_mean", Term) & p < 0.05)
if (nrow(severity_sig) > 0) {
  cat("  Baseline severity significantly predicts missingness (supports MAR assumption):\n")
  print(as.data.frame(severity_sig))
} else {
  cat("  Baseline severity does not predict missingness.\n")
}

# =============================================================================
# 2.8 Auxiliary Variable Screening for Imputation
# =============================================================================
cat("\n=== 2.8 Auxiliary variable screening ===\n")

# Screen School_county and GAD_Check for inclusion in imputation model
candidates <- c("School_county", "GAD_Check")

for (cand in candidates) {
  cat(sprintf("\n--- Screening: %s ---\n", cand))

  # Test 1: Does it predict missingness?
  cat("Test 1: Predicts missingness?\n")
  for (tp in c("Midpoint", "Endpoint", "1-Month FU")) {
    sub <- miss_analysis %>% filter(Time == tp) %>% mutate(miss_bin = as.integer(all_missing))
    tryCatch({
      mod_base <- glm(miss_bin ~ Condition + PHQ_mean_bl + GAD_mean_bl + Age + Gender,
                       data = sub, family = binomial)
      mod_full <- glm(as.formula(paste("miss_bin ~ Condition + PHQ_mean_bl + GAD_mean_bl + Age + Gender +", cand)),
                       data = sub, family = binomial)
      lr <- anova(mod_base, mod_full, test = "Chisq")
      pval <- lr$`Pr(>Chi)`[2]
      cat(sprintf("  %s: LR p = %.4f %s\n", tp, pval,
                  if (!is.na(pval) && pval < 0.10) "<-- SIGNIFICANT" else ""))
    }, error = function(e) {
      cat(sprintf("  %s: test failed (%s)\n", tp, conditionMessage(e)))
    })
  }

  # Test 2: Does it predict baseline outcomes?
  cat("Test 2: Predicts baseline outcomes?\n")
  bl <- df %>% filter(Time == "Baseline")
  # FIX TO TR COMMENT: if the candidate variable has its own missings, the base and full
  # models would be fit on different row sets, making anova() invalid. Drop rows
  # with a missing candidate so both models use the same observations.
  bl <- bl[!is.na(bl[[cand]]), ]
  for (item_name in c("PHQ_1", "GAD_1", "SWEMBS_1")) {
    tryCatch({
      mod_base <- lm(as.formula(paste(item_name, "~ Condition + Age + Gender")), data = bl)
      mod_full <- lm(as.formula(paste(item_name, "~ Condition + Age + Gender +", cand)), data = bl)
      lr <- anova(mod_base, mod_full)
      pval <- lr$`Pr(>F)`[2]
      cat(sprintf("  %s: F-test p = %.4f %s\n", item_name, pval,
                  if (!is.na(pval) && pval < 0.10) "<-- SIGNIFICANT" else ""))
    }, error = function(e) {
      cat(sprintf("  %s: test failed (%s)\n", item_name, conditionMessage(e)))
    })
  }
}

# =============================================================================
# Save outputs
# =============================================================================
cat("\n=== Saving Step 2 outputs ===\n")

saveRDS(list(
  item_miss_by_time       = item_miss_by_time,
  item_miss_by_cond_time  = item_miss_by_cond_time,
  scale_miss              = scale_miss,
  scale_miss_overall      = scale_miss_overall,
  scale_miss_long         = scale_miss_long,
  miss_patterns_all       = miss_patterns_all,
  school_miss             = school_miss,
  pattern_freq            = pattern_freq,
  pattern_by_cond         = pattern_by_cond,
  demo_miss               = demo_miss,
  retention_data          = retention_data,
  miss_mechanism_df       = miss_mechanism_df,
  mcar_result             = mcar_result_saved
), file.path(DIR_OUTPUT, "step2_missingness_results.rds"))

cat("Step 2 results saved.\n")
cat("\n=== Step 2 Complete ===\n")
