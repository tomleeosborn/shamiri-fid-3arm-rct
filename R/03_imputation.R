# =============================================================================
# 03_imputation.R — Shamiri FID 3-Arm RCT: Step 3
# =============================================================================
# Implements Step 3 of the Analytical Plan: Multiple Imputation
#   3.1 Prepare data for imputation (items + composites + structure)
#   3.2 Configure MICE (2l.pmm for items, passive for composites)
#   3.3 Run imputation (m=50, maxit=20)
#   3.4 Post-imputation: derived variables (baseline scores, clinical flags)
#   3.5 Diagnostics
#
# This script closely follows the structure of our previous working
# IMPUTATION.R, which used: make.names() on factors, as.integer() on
# Participant_ID, Group_Leader_ID_full excluded, and passive imputation
# for composite totals.
# =============================================================================

# ---- Source setup ----
source(file.path(dirname(sys.frame(1)$ofile %||% "."), "00_setup.R"))

# ---- Load cleaned data ----
df <- readRDS(file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.rds"))
cat("Loaded cleaned data:", nrow(df), "rows x", ncol(df), "columns\n")

# ---- Item references ----
phq_items  <- paste0("PHQ_", 1:8)
gad_items  <- paste0("GAD_", 1:7)
swem_items <- paste0("SWEMBS_", 1:7)
all_outcome_items <- c(phq_items, gad_items, swem_items)

# =============================================================================
# 3.1 Prepare Data for Imputation
# =============================================================================
cat("\n=== 3.1 Preparing imputation dataset ===\n")

# Select variables for imputation model
# Includes composites (passively imputed) — same as old working IMPUTATION.R
imp_vars <- c(
  # Cluster
  "Participant_ID",
  # Structure (fixed predictors, not imputed)
  "Condition", "Time", "School_Name", "Group_Leader_ID_full", "Form",
  # Outcome items (to be imputed via 2l.pmm)
  phq_items, gad_items, swem_items,
  # Composites (passively imputed from items — serves as auxiliary predictors)
  "PHQ_total", "GAD_total", "SWEMWBS_total",
  # Functioning items (to be imputed)
  "PHQ_Functioning", "GAD_Functioning",
  # Demographics (to be imputed if missing)
  "Age", "Gender"
)

# NOTE: School_county and GAD_Check inclusion depends on Step 2 screening.
INCLUDE_SCHOOL_COUNTY <- TRUE    # Step 2 screening passed: predicts missingness + baseline outcomes
INCLUDE_GAD_CHECK     <- FALSE   # Step 2 screening did not pass

if (INCLUDE_SCHOOL_COUNTY) {
  imp_vars <- c(imp_vars, "School_county")
  cat("Including School_county in imputation model (Step 2 screening passed)\n")
}
if (INCLUDE_GAD_CHECK) {
  imp_vars <- c(imp_vars, "GAD_Check")
  cat("Including GAD_Check in imputation model (Step 2 screening passed)\n")
}

df_imp <- df %>% select(all_of(imp_vars))

# ---------------------------------------------------------------------------
# CRITICAL: Prepare variables for 2l.pmm compatibility.
# Replicates the exact approach from our previous working IMPUTATION.R:
#   (a) Participant_ID → integer (2l.pmm requires numeric cluster ID for -2)
#   (b) make.names() on all factor levels (str2lang needs valid R names)
#   (c) Group_Leader_ID_full excluded from predictor matrix (528 levels)
# ---------------------------------------------------------------------------

# (a) Convert Participant_ID to integer and store the mapping
PID_MAP <- data.frame(
  original = df_imp$Participant_ID,
  integer  = as.integer(as.factor(df_imp$Participant_ID)),
  stringsAsFactors = FALSE
) %>% distinct()
df_imp$Participant_ID <- as.integer(as.factor(df_imp$Participant_ID))
cat(sprintf("  Participant_ID: converted to integer (1-%d)\n", max(df_imp$Participant_ID)))

# (b) Apply make.names() to all factor levels for formula-safe names
FACTOR_LEVEL_MAPS <- list()   # stores original levels keyed by column name

for (col_name in names(df_imp)) {
  if (is.factor(df_imp[[col_name]])) {
    orig_levels <- levels(df_imp[[col_name]])
    safe_levels <- make.names(orig_levels)

    if (!identical(orig_levels, safe_levels)) {
      FACTOR_LEVEL_MAPS[[col_name]] <- setNames(orig_levels, safe_levels)
      levels(df_imp[[col_name]]) <- safe_levels
      cat(sprintf("  %s: make.names() applied (e.g., '%s' → '%s')\n",
                  col_name, orig_levels[1], safe_levels[1]))
    }
  }
}

cat(sprintf("Imputation dataset: %d rows x %d columns\n", nrow(df_imp), ncol(df_imp)))
cat(sprintf("Recoded factor levels in %d variables via make.names().\n",
            length(FACTOR_LEVEL_MAPS)))

# =============================================================================
# 3.2 Configure MICE
# =============================================================================
cat("\n=== 3.2 Configuring MICE ===\n")

# --- Initialize mice to get default setup ---
ini <- mice(df_imp, maxit = 0)

# --- Set imputation methods ---
meth <- ini$method

# Structural variables: not imputed (truly complete by design)
# NOTE: Form is NOT in this list — it has 83 NAs and must be imputed.
# (Our old IMPUTATION.R excluded Form entirely; here we impute it so
# downstream scripts have complete Form data.)
no_impute <- c("Participant_ID", "Condition", "Time", "School_Name",
               "Group_Leader_ID_full")
# School_county: derived from School_Name, should be complete.
# Safety: if it has NAs, exclude from predictors to avoid cascade failures.
if (INCLUDE_SCHOOL_COUNTY) {
  if (any(is.na(df_imp$School_county))) {
    cat("WARNING: School_county has NAs — excluding from predictor matrix\n")
    # Don't add to no_impute; impute it instead
    # (will get default method from mice, or set explicitly below)
  } else {
    no_impute <- c(no_impute, "School_county")
  }
}
meth[no_impute] <- ""

# Outcome items + functioning: multilevel PMM (2l.pmm) from miceadds
# This respects the repeated-measures structure by fitting an internal
# lmer model with Participant_ID as the Level-2 cluster.
for (item in c(all_outcome_items, "PHQ_Functioning", "GAD_Functioning")) {
  if (item %in% names(meth)) {
    meth[item] <- "2l.pmm"
  }
}

# Composite totals: passive imputation (computed from items each iteration)
# These serve as auxiliary predictors for item imputation, improving
# convergence of 2l.pmm — same approach as our working IMPUTATION.R.
meth["PHQ_total"]     <- "~I(PHQ_1 + PHQ_2 + PHQ_3 + PHQ_4 + PHQ_5 + PHQ_6 + PHQ_7 + PHQ_8)"
meth["GAD_total"]     <- "~I(GAD_1 + GAD_2 + GAD_3 + GAD_4 + GAD_5 + GAD_6 + GAD_7)"
meth["SWEMWBS_total"] <- "~I(SWEMBS_1 + SWEMBS_2 + SWEMBS_3 + SWEMBS_4 + SWEMBS_5 + SWEMBS_6 + SWEMBS_7)"

# Form: factor with 3 levels, 83 NAs — impute with polytomous logistic regression
if ("Form" %in% names(meth) && any(is.na(df_imp$Form))) {
  meth["Form"] <- "polyreg"
  cat("Form has NAs — imputing with polyreg\n")
} else {
  meth["Form"] <- ""
}

# Demographics
if ("Age" %in% names(meth) && any(is.na(df_imp$Age))) {
  meth["Age"] <- "pmm"
} else {
  meth["Age"] <- ""
}

if ("Gender" %in% names(meth) && any(is.na(df_imp$Gender))) {
  meth["Gender"] <- "logreg"
} else {
  meth["Gender"] <- ""
}

if (INCLUDE_GAD_CHECK && "GAD_Check" %in% names(meth)) {
  meth["GAD_Check"] <- "pmm"
}

cat("Imputation methods:\n")
print(meth[meth != ""])

# --- Set predictor matrix ---
pred <- ini$predictorMatrix

# Participant_ID is the Level-2 cluster for 2l.pmm: code as -2
for (item in names(meth)[meth == "2l.pmm"]) {
  pred[item, "Participant_ID"] <- -2
}

# Participant_ID should not predict anything as a regular fixed predictor
pred[, "Participant_ID"] <- 0
# But keep -2 for 2l.pmm variables (re-set after zeroing the column)
for (item in names(meth)[meth == "2l.pmm"]) {
  pred[item, "Participant_ID"] <- -2
}

# Participant_ID is never a target
pred["Participant_ID", ] <- 0

# Group_Leader_ID_full: excluded (528 levels → formula overflow)
# Same as old IMPUTATION.R line 227: pred[, "Group_Leader_ID_full"] <- 0
pred[, "Group_Leader_ID_full"] <- 0
pred["Group_Leader_ID_full", ] <- 0

# Structural variables should not be predicted (they're complete by design)
for (v in no_impute) {
  pred[v, ] <- 0
}

cat("Predictor matrix dimensions:", dim(pred), "\n")
cat("Variables being imputed:", paste(names(meth)[meth != ""], collapse = ", "), "\n")

# =============================================================================
# 3.3a Test Imputation (quick sanity check)
# =============================================================================
cat("\n=== 3.3a Test imputation (m=5, maxit=5) ===\n")
cat("Running a small test to verify everything works before the full run...\n")

t_test_start <- Sys.time()

imp_test <- mice(
  data       = df_imp,
  m          = 5,
  maxit      = 5,
  method     = meth,
  predictorMatrix = pred,
  seed       = 123,
  printFlag  = TRUE
)

t_test_end <- Sys.time()
cat(sprintf("Test imputation completed in %.1f minutes\n",
  as.numeric(difftime(t_test_end, t_test_start, units = "mins"))))

# Quick checks on test imputation
test_dat <- mice::complete(imp_test, 1)

cat("\n--- Test imputation checks ---\n")

# Check for residual NAs (exclude Group_Leader_ID_full — it has structural NAs
# from participants with genuinely missing group leader IDs. It's excluded from
# the predictor matrix and never imputed, so these NAs are expected and harmless.)
test_na <- colSums(is.na(test_dat))
expected_na_vars <- c("Group_Leader_ID_full")  # NAs here are OK
test_na_vars <- test_na[test_na > 0 & !names(test_na) %in% expected_na_vars]
if (length(test_na_vars) == 0) {
  cat("  PASS: No unexpected residual NAs in completed data.\n")
  # Report expected NAs for transparency
  if (any(test_na[expected_na_vars] > 0, na.rm = TRUE)) {
    cat(sprintf("  (Note: Group_Leader_ID_full has %d expected structural NAs — OK)\n",
                test_na["Group_Leader_ID_full"]))
  }
} else {
  cat("  FAIL: Unexpected residual NAs detected:\n")
  print(test_na_vars)
  stop("Test imputation has residual NAs — fix before running full imputation.")
}

# Check item ranges
test_range_ok <- TRUE
for (item in c(phq_items, gad_items)) {
  vals <- test_dat[[item]]
  if (any(vals < 0 | vals > 3)) {
    cat(sprintf("  FAIL: %s has out-of-range values [%d, %d]\n", item, min(vals), max(vals)))
    test_range_ok <- FALSE
  }
}
for (item in swem_items) {
  vals <- test_dat[[item]]
  if (any(vals < 1 | vals > 5)) {
    cat(sprintf("  FAIL: %s has out-of-range values [%d, %d]\n", item, min(vals), max(vals)))
    test_range_ok <- FALSE
  }
}
if (test_range_ok) cat("  PASS: All item values within valid ranges.\n")

# Check passive composites
phq_check <- all.equal(test_dat$PHQ_total, rowSums(test_dat[, phq_items]))
gad_check <- all.equal(test_dat$GAD_total, rowSums(test_dat[, gad_items]))
swem_check <- all.equal(test_dat$SWEMWBS_total, rowSums(test_dat[, swem_items]))

if (isTRUE(phq_check) && isTRUE(gad_check) && isTRUE(swem_check)) {
  cat("  PASS: Passive composites match manual sums.\n")
} else {
  cat("  FAIL: Composite mismatch —", phq_check, gad_check, swem_check, "\n")
  stop("Passive composites do not match — fix before running full imputation.")
}

# Summary stats
cat(sprintf("  PHQ_total range: [%d, %d], mean: %.1f\n",
  min(test_dat$PHQ_total), max(test_dat$PHQ_total), mean(test_dat$PHQ_total)))
cat(sprintf("  GAD_total range: [%d, %d], mean: %.1f\n",
  min(test_dat$GAD_total), max(test_dat$GAD_total), mean(test_dat$GAD_total)))
cat(sprintf("  SWEMWBS_total range: [%d, %d], mean: %.1f\n",
  min(test_dat$SWEMWBS_total), max(test_dat$SWEMWBS_total), mean(test_dat$SWEMWBS_total)))

cat("\n  All test checks passed — proceeding to full imputation.\n")

# Clean up test object to free memory
rm(imp_test, test_dat)
gc()

# =============================================================================
# 3.3b Full Imputation
# =============================================================================
cat("\n=== 3.3b Running full MICE ===\n")
cat("Parameters: m=50, maxit=20, method=2l.pmm (items) + passive (composites), seed=54021\n")
cat("This may take 30-60 minutes depending on hardware...\n")

t_start <- Sys.time()

imp <- mice(
  data       = df_imp,
  m          = 50,
  maxit      = 20,
  method     = meth,
  predictorMatrix = pred,
  seed       = 54021,
  printFlag  = TRUE
)

t_end <- Sys.time()
cat(sprintf("Imputation completed in %.1f minutes\n",
  as.numeric(difftime(t_end, t_start, units = "mins"))))

# =============================================================================
# 3.4 Post-Imputation: Derived Variables
# =============================================================================
cat("\n=== 3.4 Computing derived variables ===\n")

# Function to add baseline scores, clinical flags, and restore original labels.
# Composites (PHQ_total, GAD_total, SWEMWBS_total) are already in the completed
# data via passive imputation — no need to recompute.
add_derived_variables <- function(dat) {

  # (1) Restore original factor levels (undo make.names)
  for (col_name in names(FACTOR_LEVEL_MAPS)) {
    level_map <- FACTOR_LEVEL_MAPS[[col_name]]  # named vector: safe_name → original
    if (col_name %in% names(dat) && is.factor(dat[[col_name]])) {
      current_levels <- levels(dat[[col_name]])
      restored <- ifelse(current_levels %in% names(level_map),
                         level_map[current_levels],
                         current_levels)
      levels(dat[[col_name]]) <- restored
    }
  }

  # (2) Restore original Participant_ID (undo as.integer)
  dat$Participant_ID <- PID_MAP$original[match(dat$Participant_ID, PID_MAP$integer)]

  # (3) Baseline scores (carried within participant)
  dat <- dat %>%
    group_by(Participant_ID) %>%
    mutate(
      Baseline_PHQ     = PHQ_total[Time == "Baseline"],
      Baseline_GAD     = GAD_total[Time == "Baseline"],
      Baseline_SWEMWBS = SWEMWBS_total[Time == "Baseline"]
    ) %>%
    ungroup()

  # (4) Clinical elevation flags (based on imputed baseline)
  dat <- dat %>%
    mutate(
      PHQ_elevated     = Baseline_PHQ >= 10,
      GAD_elevated     = Baseline_GAD >= 10,
      either_elevated  = PHQ_elevated | GAD_elevated
    )

  # (5) Mean-centered Age
  dat <- dat %>%
    mutate(Age_c = Age - mean(Age, na.rm = TRUE))

  return(dat)
}

# First: check for residual NAs in completed data (diagnostic)
cat("Checking imputation completeness (imputation 1)...\n")
check_raw <- mice::complete(imp, 1)
na_counts <- colSums(is.na(check_raw))
na_vars   <- na_counts[na_counts > 0]
if (length(na_vars) == 0) {
  cat("  All items fully imputed — no residual NAs.\n")
} else {
  cat("  WARNING: Residual NAs detected in completed data:\n")
  print(na_vars)
}

# Apply to each imputed dataset
completed_list <- lapply(1:imp$m, function(m_idx) {
  dat <- mice::complete(imp, m_idx)
  add_derived_variables(dat)
})

cat("Derived variables added to all 50 completed datasets.\n")

# Spot-check: print range of baseline PHQ in imputation 1
check1 <- completed_list[[1]]
cat(sprintf("Imputation 1 — PHQ_total range: [%d, %d], Baseline_PHQ range: [%d, %d]\n",
  min(check1$PHQ_total, na.rm = TRUE), max(check1$PHQ_total, na.rm = TRUE),
  min(check1$Baseline_PHQ, na.rm = TRUE), max(check1$Baseline_PHQ, na.rm = TRUE)))
cat(sprintf("Imputation 1 — PHQ_elevated: %d / %d = %.1f%%\n",
  sum(check1$PHQ_elevated[check1$Time == "Baseline"], na.rm = TRUE),
  sum(check1$Time == "Baseline"),
  100 * mean(check1$PHQ_elevated[check1$Time == "Baseline"], na.rm = TRUE)))

# Spot-check: verify factor levels were restored
cat(sprintf("Time levels restored: %s\n",
  paste(levels(check1$Time), collapse = ", ")))
cat(sprintf("School_Name levels restored: %s\n",
  paste(levels(check1$School_Name), collapse = ", ")))
cat(sprintf("Participant_ID is character: %s (sample: %s)\n",
  is.character(check1$Participant_ID),
  paste(head(unique(check1$Participant_ID), 3), collapse = ", ")))

# =============================================================================
# 3.5 Diagnostics
# =============================================================================
cat("\n=== 3.5 Imputation diagnostics ===\n")

# --- Define scale groups for per-scale diagnostics ---
scale_groups <- list(
  PHQ = list(
    items = phq_items,        # PHQ_1 ... PHQ_8
    label = "PHQ-8",
    tag   = "phq"
  ),
  GAD = list(
    items = gad_items,        # GAD_1 ... GAD_7
    label = "GAD-7",
    tag   = "gad"
  ),
  SWEMWBS = list(
    items = swem_items,       # SWEMBS_1 ... SWEMBS_7
    label = "SWEMWBS",
    tag   = "swemwbs"
  )
)

# --- Trace plots (per scale) ---
cat("Generating trace plots (per scale)...\n")
for (sg in scale_groups) {
  # mice::plot only shows variables that were imputed; filter to those in the model
  imputed_vars <- setdiff(names(imp$imp), "")
  items_in_imp <- intersect(sg$items, names(imp$imp)[sapply(imp$imp, function(x) ncol(x) > 0)])
  if (length(items_in_imp) == 0) next

  n_items <- length(items_in_imp)
  n_cols  <- min(n_items, 4)
  n_rows  <- ceiling(n_items / n_cols)

  png(file.path(DIR_OUTPUT, sprintf("03_trace_%s.png", sg$tag)),
      width = 3 * n_cols, height = 2.5 * n_rows, units = "in", res = FIG_DPI)
  print(plot(imp, y = items_in_imp, layout = c(n_cols, n_rows),
       main = sprintf("Trace plots — %s items", sg$label)))
  dev.off()
  cat(sprintf("  %s: %d items → 03_trace_%s.png\n", sg$label, n_items, sg$tag))
}

# --- Density plots (per scale): observed vs. imputed ---
cat("Generating density plots (per scale)...\n")
for (sg in scale_groups) {
  n_items <- length(sg$items)
  n_cols  <- min(n_items, 4)
  n_rows  <- ceiling(n_items / n_cols)

  # Build formula: ~ item1 + item2 + ...
  density_formula <- as.formula(paste("~", paste(sg$items, collapse = " + ")))

  png(file.path(DIR_OUTPUT, sprintf("03_density_%s.png", sg$tag)),
      width = 3 * n_cols, height = 3 * n_rows, units = "in", res = FIG_DPI)
  print(eval(bquote(densityplot(imp, .(density_formula), layout = c(.(n_cols), .(n_rows)),
              main = .(sprintf("Density — %s items (blue = observed, red = imputed)", sg$label))))))
  dev.off()
  cat(sprintf("  %s: %d items → 03_density_%s.png\n", sg$label, n_items, sg$tag))
}

# --- Strip plots (per scale) ---
cat("Generating strip plots (per scale)...\n")
for (sg in scale_groups) {
  n_items <- length(sg$items)
  n_cols  <- min(n_items, 4)
  n_rows  <- ceiling(n_items / n_cols)

  # Build formula: item1 + item2 + ... ~ .imp
  strip_formula <- as.formula(paste(paste(sg$items, collapse = " + "), "~ .imp"))

  png(file.path(DIR_OUTPUT, sprintf("03_strip_%s.png", sg$tag)),
      width = 3 * n_cols, height = 3 * n_rows, units = "in", res = FIG_DPI)
  print(eval(bquote(stripplot(imp, .(strip_formula), layout = c(.(n_cols), .(n_rows)), jitter = TRUE,
            main = .(sprintf("Strip plots — %s items", sg$label))))))
  dev.off()
  cat(sprintf("  %s: %d items → 03_strip_%s.png\n", sg$label, n_items, sg$tag))
}

# --- Range validation ---
cat("\nPost-imputation range checks:\n")
range_ok <- TRUE
for (m_idx in 1:imp$m) {
  dat <- completed_list[[m_idx]]
  # PHQ/GAD items should be 0-3
  for (item in c(phq_items, gad_items)) {
    vals <- dat[[item]]
    if (any(vals < 0 | vals > 3, na.rm = TRUE)) {
      cat(sprintf("WARNING: Imputation %d, %s has out-of-range values\n", m_idx, item))
      range_ok <- FALSE
    }
  }
  # SWEMWBS items should be 1-5
  for (item in swem_items) {
    vals <- dat[[item]]
    if (any(vals < 1 | vals > 5, na.rm = TRUE)) {
      cat(sprintf("WARNING: Imputation %d, %s has out-of-range values\n", m_idx, item))
      range_ok <- FALSE
    }
  }
}
if (range_ok) cat("All imputed values within valid ranges.\n")

# --- Composite integrity check ---
cat("\nPassive composite integrity check (imputation 1):\n")
check_dat <- completed_list[[1]]
phq_sum_manual <- rowSums(check_dat[, phq_items])
cat(sprintf("PHQ_total matches manual sum: %s\n",
  all.equal(check_dat$PHQ_total, phq_sum_manual)))

gad_sum_manual <- rowSums(check_dat[, gad_items])
cat(sprintf("GAD_total matches manual sum: %s\n",
  all.equal(check_dat$GAD_total, gad_sum_manual)))

swem_sum_manual <- rowSums(check_dat[, swem_items])
cat(sprintf("SWEMWBS_total matches manual sum: %s\n",
  all.equal(check_dat$SWEMWBS_total, swem_sum_manual)))

# --- Compare observed vs. imputed means (per scale × timepoint) ---
cat("\nObserved vs. imputed mean comparison (per scale at each timepoint):\n")

# Ensure observed (pre-imputation) data is available
if (!exists("df") || !is.data.frame(df)) {
  cat("  (Re-loading observed data from AnansiTrial2_cleaned.rds)\n")
  df <- readRDS(file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.rds"))
}

obs_vs_imp_scales <- list(
  PHQ     = "PHQ_total",
  GAD     = "GAD_total",
  SWEMWBS = "SWEMWBS_total"
)

post_timepoints <- c("Midpoint", "Endpoint", "1-Month FU")

for (scale_label in names(obs_vs_imp_scales)) {
  var <- obs_vs_imp_scales[[scale_label]]
  cat(sprintf("\n  %s (%s):\n", scale_label, var))

  for (tp in post_timepoints) {
    obs_subset <- df[df$Time == tp & !is.na(df[[var]]), ]
    observed_mean <- mean(obs_subset[[var]])

    imputed_mean <- mean(sapply(completed_list, function(d) {
      mean(d[[var]][d$Time == tp], na.rm = TRUE)
    }))

    diff_pct <- ifelse(observed_mean != 0,
                       (imputed_mean - observed_mean) / observed_mean * 100, NA)

    cat(sprintf("    %-12s  Obs = %6.2f  |  Imp = %6.2f  |  Diff = %+.1f%%\n",
                tp, observed_mean, imputed_mean, diff_pct))
  }
}

# =============================================================================
# Save outputs
# =============================================================================
cat("\n=== Saving Step 3 outputs ===\n")

# Save the mice object
saveRDS(imp, file.path(DIR_OUTPUT, "imp_mice_object.rds"))
cat("Saved: imp_mice_object.rds\n")

# Save completed datasets with derived variables
saveRDS(completed_list, file.path(DIR_OUTPUT, "completed_datasets.rds"))
cat("Saved: completed_datasets.rds (list of 50 completed data frames)\n")

# Save imputation specification for documentation
imp_spec <- list(
  m           = imp$m,
  maxit       = imp$maxit,
  method      = imp$method,
  seed        = 54021,
  n_vars      = ncol(df_imp),
  n_obs       = nrow(df_imp),
  runtime_min = as.numeric(difftime(t_end, t_start, units = "mins")),
  include_school_county = INCLUDE_SCHOOL_COUNTY,
  include_gad_check     = INCLUDE_GAD_CHECK
)
saveRDS(imp_spec, file.path(DIR_OUTPUT, "imp_specification.rds"))

cat("\n=== Step 3 Complete ===\n")
cat(sprintf("50 imputed datasets with derived variables saved.\n"))
cat(sprintf("Total runtime: %.1f minutes\n",
  as.numeric(difftime(t_end, t_start, units = "mins"))))
