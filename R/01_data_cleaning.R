# =============================================================================
# 01_data_cleaning.R — Shamiri FID 3-Arm RCT: Step 1
# =============================================================================
# Implements the full Step 1 of the Analytical Plan:
#   1.1  Load and inspect raw data
#   1.2  Recode Condition labels
#   1.3  Recode Time variable
#   1.4  Recode categorical variables to labelled factors
#   1.5  Compute composite scores
#   1.6  Validate range constraints
#   1.7  Flag attention check failures
#   1.8  Handle Spillover variable
#   1.9  Structural integrity checks
#   1.10 Compute psychometric properties
#   1.11 Generate clean dataset
# =============================================================================

# ---- Source setup ----
# FIX TO TR COMMENT: sys.frame(1) fails when the script is run in a plain/global R session
# (e.g. Emacs ESS) rather than sourced in RStudio. sys.frame(0) resolves the
# path in that case (falls back to "." via %||% when ofile is unset).
# source(file.path(dirname(sys.frame(1)$ofile %||% "."), "00_setup.R"))
source(file.path(dirname(sys.frame(0)$ofile %||% "."), "00_setup.R"))

# Initialise cleaning log
log_entries <- list()
add_log <- function(step, message) {
  log_entries[[length(log_entries) + 1]] <<- paste0("[", step, "] ", message)
  cat(message, "\n")
}

# =============================================================================
# 1.1 Load and Inspect Raw Data
# =============================================================================
add_log("1.1", "Loading raw data...")

raw <- read_csv(FILE_RAW, show_col_types = FALSE)

add_log("1.1", sprintf("Dimensions: %d rows x %d columns", nrow(raw), ncol(raw)))
add_log("1.1", sprintf("Unique participants: %d", n_distinct(raw$Participant_ID)))
add_log("1.1", sprintf("Columns: %s", paste(names(raw), collapse = ", ")))

stopifnot(nrow(raw) == 5704)
stopifnot(ncol(raw) == 50)
stopifnot(n_distinct(raw$Participant_ID) == 1426)

# Working copy
df <- raw

# =============================================================================
# 1.2 Recode Condition Labels
# =============================================================================
add_log("1.2", "Recoding Condition labels...")

df <- df %>%
  mutate(
    Condition = case_match(
      Condition,
      "Shamiri"  ~ "Centralized",
      "AMHRTF"   ~ "Decentralized",
      "Control"  ~ "TAU"
    ),
    Condition = factor(Condition, levels = CONDITION_LEVELS)
  )

add_log("1.2", sprintf("Condition distribution: %s",
  paste(names(table(df$Condition)), table(df$Condition), sep = "=", collapse = ", ")))

# =============================================================================
# 1.3 Recode Time Variable
# =============================================================================
add_log("1.3", "Recoding Time variable...")

# Keep numeric Time for modelling (Time_weeks) and create factor
df <- df %>%
  mutate(
    Time_weeks = Time,
    Time = case_match(
      as.numeric(Time),
      0 ~ "Baseline",
      2 ~ "Midpoint",
      4 ~ "Endpoint",
      8 ~ "1-Month FU"
    ),
    Time = factor(Time, levels = TIME_LEVELS)
  )

add_log("1.3", sprintf("Time distribution: %s",
  paste(levels(df$Time), table(df$Time), sep = "=", collapse = ", ")))

# =============================================================================
# 1.4 Recode Categorical Variables to Labelled Factors
# =============================================================================
add_log("1.4", "Recoding categorical variables...")

# --- Gender ---
df <- df %>%
  mutate(
    Gender = case_match(
      as.numeric(Gender),
      1 ~ "Female",
      2 ~ "Male",
      .default = NA_character_
    )
  )

# Deterministic gender recovery from single-sex schools
n_gender_na_before <- sum(is.na(df$Gender))
df <- df %>%
  mutate(
    Gender = case_when(
      !is.na(Gender) ~ Gender,
      School_demographic == "Boys"  ~ "Male",
      School_demographic == "Girls" ~ "Female",
      TRUE ~ NA_character_
    )
  )
n_gender_recovered <- n_gender_na_before - sum(is.na(df$Gender))
add_log("1.4", sprintf("Gender: %d NA values recovered from single-sex school demographic", n_gender_recovered))
add_log("1.4", sprintf("Gender: %d NA values remaining (from mixed schools)", sum(is.na(df$Gender))))

df$Gender <- factor(df$Gender, levels = c("Male", "Female"))

# --- School_Name ---
df$School_Name <- factor(df$School_Name, levels = school_mapping$School_Name)

# --- School_type ---
df$School_type <- factor(df$School_type,
  levels = c("Sub-county", "County", "Extra-county"))

# --- School_demographic ---
df$School_demographic <- factor(df$School_demographic,
  levels = c("Boys", "Girls", "Mixed"))

# --- School_classification ---
df$School_classification <- factor(df$School_classification,
  levels = c("Day", "Day/boarding", "Boarding"))

# --- School_county ---
df$School_county <- factor(df$School_county,
  levels = c("Machakos", "Makueni"))

# --- Group_Leader_ID ---
df$Group_Leader_ID <- factor(df$Group_Leader_ID)
add_log("1.4", sprintf("Group_Leader_ID: %d unique levels (excl NA)",
  n_distinct(df$Group_Leader_ID, na.rm = TRUE)))

# Create Group_Leader_ID_full with pseudo-IDs for TAU
# Each TAU participant gets a unique pseudo-ID to avoid singular fit
df <- df %>%
  mutate(
    Group_Leader_ID_full = if_else(
      Condition == "TAU",
      paste0("TAU_", Participant_ID),
      as.character(Group_Leader_ID)
    ),
    Group_Leader_ID_full = factor(Group_Leader_ID_full)
  )
add_log("1.4", sprintf("Group_Leader_ID_full: %d unique levels (including TAU pseudo-IDs)",
  n_distinct(df$Group_Leader_ID_full)))

# --- Form ---
df$Form <- factor(df$Form, levels = c("1", "2", "3"))

# --- Home ---
df <- df %>%
  mutate(
    Home = case_match(
      as.numeric(Home),
      1 ~ "Rural area",
      2 ~ "Small town",
      3 ~ "Big town",
      4 ~ "City",
      .default = NA_character_
    ),
    Home = factor(Home, levels = c("Rural area", "Small town", "Big town", "City"))
  )

# --- Religion ---
df <- df %>%
  mutate(
    Religion = case_match(
      as.numeric(Religion),
      1 ~ "Christian Protestant",
      2 ~ "Christian Catholic",
      3 ~ "Muslim",
      4 ~ "Hindu",
      6 ~ "Traditional African",
      7 ~ "No religion",
      8 ~ "Other",
      .default = NA_character_
    ),
    Religion = factor(Religion)
  )

# --- Parents_Home ---
df <- df %>%
  mutate(
    Parents_Home = case_match(
      as.numeric(Parents_Home),
      0 ~ "No parents",
      1 ~ "Single parent",
      2 ~ "Both parents",
      .default = NA_character_
    ),
    Parents_Home = factor(Parents_Home,
      levels = c("No parents", "Single parent", "Both parents"))
  )

# --- Parents_Dead ---
df <- df %>%
  mutate(
    Parents_Dead = case_match(
      as.numeric(Parents_Dead),
      1 ~ "Father",
      2 ~ "Mother",
      3 ~ "Both",
      4 ~ "None",
      .default = NA_character_
    ),
    Parents_Dead = factor(Parents_Dead,
      levels = c("None", "Father", "Mother", "Both"))
  )

# --- Fathers_Education and Mothers_Education ---
edu_levels <- c("University", "Secondary School", "Primary School", "Not aware")

df <- df %>%
  mutate(
    Fathers_Education = case_match(
      as.numeric(Fathers_Education),
      1 ~ "University", 2 ~ "Secondary School",
      3 ~ "Primary School", 4 ~ "Not aware",
      .default = NA_character_
    ),
    Fathers_Education = factor(Fathers_Education, levels = edu_levels),
    Mothers_Education = case_match(
      as.numeric(Mothers_Education),
      1 ~ "University", 2 ~ "Secondary School",
      3 ~ "Primary School", 4 ~ "Not aware",
      .default = NA_character_
    ),
    Mothers_Education = factor(Mothers_Education, levels = edu_levels)
  )

# --- Co_Curricular ---
df <- df %>%
  mutate(
    Co_Curricular = case_match(
      as.numeric(Co_Curricular),
      1 ~ "Not involved at all",
      2 ~ "Quite involved",
      3 ~ "Extremely involved",
      .default = NA_character_
    ),
    Co_Curricular = factor(Co_Curricular,
      levels = c("Not involved at all", "Quite involved", "Extremely involved"))
  )

# --- Sports ---
df <- df %>%
  mutate(
    Sports = case_match(
      as.numeric(Sports),
      1 ~ "Yes",
      2 ~ "No",
      .default = NA_character_
    ),
    Sports = factor(Sports, levels = c("Yes", "No"))
  )

# --- Perceived_Academic_Abilities ---
df <- df %>%
  mutate(
    Perceived_Academic_Abilities = case_match(
      as.numeric(Perceived_Academic_Abilities),
      1 ~ "Not satisfactory",
      2 ~ "Satisfactory",
      3 ~ "Good",
      4 ~ "Very good",
      5 ~ "Excellent",
      .default = NA_character_
    ),
    Perceived_Academic_Abilities = factor(Perceived_Academic_Abilities,
      levels = c("Not satisfactory", "Satisfactory", "Good", "Very good", "Excellent"))
  )

# --- Tribe ---
df$Tribe <- factor(df$Tribe)

# --- County (participant home county) ---
df$County <- factor(df$County)

# --- Siblings (keep as numeric) ---
df$Siblings <- as.numeric(df$Siblings)

add_log("1.4", "All categorical variables recoded to labelled factors.")

# =============================================================================
# 1.5 Compute Composite Scores
# =============================================================================
add_log("1.5", "Computing composite scores...")

phq_items   <- paste0("PHQ_", 1:8)
gad_items   <- paste0("GAD_", 1:7)
swem_items  <- paste0("SWEMBS_", 1:7)

# Sum only if ALL items are observed; otherwise NA
df <- df %>%
  mutate(
    PHQ_total     = if_else(rowSums(is.na(pick(all_of(phq_items)))) == 0,
                            rowSums(pick(all_of(phq_items))), NA_real_),
    GAD_total     = if_else(rowSums(is.na(pick(all_of(gad_items)))) == 0,
                            rowSums(pick(all_of(gad_items))), NA_real_),
    SWEMWBS_total = if_else(rowSums(is.na(pick(all_of(swem_items)))) == 0,
                            rowSums(pick(all_of(swem_items))), NA_real_)
  )

add_log("1.5", sprintf("PHQ_total: %d observed, %d NA",
  sum(!is.na(df$PHQ_total)), sum(is.na(df$PHQ_total))))
add_log("1.5", sprintf("GAD_total: %d observed, %d NA",
  sum(!is.na(df$GAD_total)), sum(is.na(df$GAD_total))))
add_log("1.5", sprintf("SWEMWBS_total: %d observed, %d NA",
  sum(!is.na(df$SWEMWBS_total)), sum(is.na(df$SWEMWBS_total))))

# =============================================================================
# 1.6 Validate Range Constraints
# =============================================================================
add_log("1.6", "Validating range constraints...")

validation_issues <- list()

# Item-level: PHQ (0-3), GAD (0-3)
for (item in c(phq_items, gad_items, "PHQ_Functioning", "GAD_Functioning", "GAD_Check")) {
  vals <- df[[item]]
  out_of_range <- !is.na(vals) & (vals < 0 | vals > 3)
  if (any(out_of_range)) {
    msg <- sprintf("%s: %d values outside 0-3 range", item, sum(out_of_range))
    validation_issues <- c(validation_issues, msg)
    add_log("1.6", msg)
  }
}

# Item-level: SWEMWBS (1-5)
for (item in swem_items) {
  vals <- df[[item]]
  out_of_range <- !is.na(vals) & (vals < 1 | vals > 5)
  if (any(out_of_range)) {
    msg <- sprintf("%s: %d values outside 1-5 range", item, sum(out_of_range))
    validation_issues <- c(validation_issues, msg)
    add_log("1.6", msg)
  }
}

# Composite-level
if (any(!is.na(df$PHQ_total) & (df$PHQ_total < 0 | df$PHQ_total > 24))) {
  add_log("1.6", "WARNING: PHQ_total values outside 0-24")
}
if (any(!is.na(df$GAD_total) & (df$GAD_total < 0 | df$GAD_total > 21))) {
  add_log("1.6", "WARNING: GAD_total values outside 0-21")
}
if (any(!is.na(df$SWEMWBS_total) & (df$SWEMWBS_total < 7 | df$SWEMWBS_total > 35))) {
  add_log("1.6", "WARNING: SWEMWBS_total values outside 7-35")
}

# Age: 12-21
age_issues <- !is.na(df$Age) & (df$Age < 12 | df$Age > 21)
if (any(age_issues)) {
  add_log("1.6", sprintf("Age: %d values outside 12-21 range", sum(age_issues)))
} else {
  add_log("1.6", "Age: all values within 12-21 range")
}

if (length(validation_issues) == 0) {
  add_log("1.6", "No out-of-range values detected.")
}

# =============================================================================
# 1.7 Flag Attention Check Failures
# =============================================================================
add_log("1.7", "Flagging attention check failures...")

df <- df %>%
  mutate(
    Attention_Fail = case_when(
      is.na(GAD_Check) ~ NA_integer_,
      GAD_Check != 0   ~ 1L,
      TRUE             ~ 0L
    )
  )

# Tabulate by timepoint
attn_by_time <- df %>%
  filter(!is.na(Attention_Fail)) %>%
  group_by(Time) %>%
  summarise(
    n_total = n(),
    n_fail  = sum(Attention_Fail == 1),
    pct_fail = round(100 * n_fail / n_total, 1),
    .groups = "drop"
  )
add_log("1.7", "Attention check failures by timepoint:")
print(attn_by_time)

# Tabulate by condition
attn_by_cond <- df %>%
  filter(!is.na(Attention_Fail)) %>%
  group_by(Condition) %>%
  summarise(
    n_total = n(),
    n_fail  = sum(Attention_Fail == 1),
    pct_fail = round(100 * n_fail / n_total, 1),
    .groups = "drop"
  )
add_log("1.7", "Attention check failures by condition:")
print(attn_by_cond)

# Chi-square: failure rate by condition (at baseline as representative)
attn_baseline <- df %>%
  filter(Time == "Baseline", !is.na(Attention_Fail))
chisq_attn <- chisq.test(table(attn_baseline$Condition, attn_baseline$Attention_Fail))
add_log("1.7", sprintf("Chi-square (condition × attention fail, baseline): X²=%.2f, df=%d, p=%.4f",
  chisq_attn$statistic, chisq_attn$parameter, chisq_attn$p.value))

# =============================================================================
# 1.8 Handle Spillover Variable
# =============================================================================
add_log("1.8", "Processing Spillover variable...")

df <- df %>%
  mutate(
    Spillover_EP = as.numeric(Spillover_EP),
    Spillover_Level = case_match(
      Spillover_EP,
      0 ~ "None",
      1 ~ "Sometimes",
      2 ~ "Many times",
      .default = NA_character_
    ),
    Spillover_Level = factor(Spillover_Level,
      levels = c("None", "Sometimes", "Many times"))
  )

# Participant-level summary (take first non-NA per participant)
spillover_summary <- df %>%
  group_by(Participant_ID) %>%
  summarise(Spillover = first(na.omit(Spillover_Level)), .groups = "drop")

add_log("1.8", sprintf("Spillover distribution (participant-level): %s",
  paste(names(table(spillover_summary$Spillover, useNA = "ifany")),
        table(spillover_summary$Spillover, useNA = "ifany"),
        sep = "=", collapse = ", ")))

# =============================================================================
# 1.9 Structural Integrity Checks
# =============================================================================
add_log("1.9", "Running structural integrity checks...")

# Participant-level time coverage
rows_per_pid <- df %>% count(Participant_ID, name = "n_rows")
n_not_4 <- sum(rows_per_pid$n_rows != 4)
add_log("1.9", sprintf("Participants with ≠ 4 rows: %d", n_not_4))
stopifnot(n_not_4 == 0)

# No participant under multiple conditions
cond_per_pid <- df %>%
  group_by(Participant_ID) %>%
  summarise(n_cond = n_distinct(Condition), .groups = "drop")
n_multi_cond <- sum(cond_per_pid$n_cond > 1)
add_log("1.9", sprintf("Participants under multiple conditions: %d", n_multi_cond))
stopifnot(n_multi_cond == 0)

# No participant under multiple schools
school_per_pid <- df %>%
  group_by(Participant_ID) %>%
  summarise(n_school = n_distinct(School_Name), .groups = "drop")
n_multi_school <- sum(school_per_pid$n_school > 1)
add_log("1.9", sprintf("Participants under multiple schools: %d", n_multi_school))
stopifnot(n_multi_school == 0)

# Group_Leader_ID is NA only for TAU
gl_non_tau_na <- df %>%
  filter(Condition != "TAU", is.na(Group_Leader_ID)) %>%
  nrow()
gl_tau_non_na <- df %>%
  filter(Condition == "TAU", !is.na(Group_Leader_ID)) %>%
  nrow()
add_log("1.9", sprintf("Non-TAU participants with NA Group_Leader_ID: %d", gl_non_tau_na))
add_log("1.9", sprintf("TAU participants with non-NA Group_Leader_ID: %d", gl_tau_non_na))

# Each Group_Leader_ID maps to exactly one condition
gl_cond <- df %>%
  filter(!is.na(Group_Leader_ID)) %>%
  group_by(Group_Leader_ID) %>%
  summarise(n_cond = n_distinct(Condition), .groups = "drop")
n_gl_multi_cond <- sum(gl_cond$n_cond > 1)
add_log("1.9", sprintf("Group leaders assigned to multiple conditions: %d", n_gl_multi_cond))

# School mapping consistency
school_check <- df %>%
  distinct(School_Name, School_type, School_demographic,
           School_classification, School_county) %>%
  group_by(School_Name) %>%
  summarise(n_combos = n(), .groups = "drop")
n_inconsistent_schools <- sum(school_check$n_combos > 1)
add_log("1.9", sprintf("Schools with inconsistent attribute mappings: %d", n_inconsistent_schools))

# Duplicate detection
n_exact_dupes <- sum(duplicated(df))
add_log("1.9", sprintf("Exact duplicate rows: %d", n_exact_dupes))

pid_time_dupes <- df %>%
  group_by(Participant_ID, Time) %>%
  filter(n() > 1) %>%
  nrow()
add_log("1.9", sprintf("Duplicate Participant_ID × Time combinations: %d", pid_time_dupes))

add_log("1.9", "Structural integrity checks complete.")

# =============================================================================
# 1.10 Compute Psychometric Properties
# =============================================================================
add_log("1.10", "Computing psychometric properties...")

# Function to compute alpha for a scale at a given timepoint
compute_alpha <- function(data, items, timepoint_label) {
  sub <- data %>%
    filter(Time == timepoint_label) %>%
    select(all_of(items)) %>%
    drop_na()

  if (nrow(sub) < 10) return(NULL)

  a <- psych::alpha(sub, check.keys = FALSE)

  # FIX TO TR COMMENT: also report the greatest lower bound (glb) to reliability. The glb
  # is a tighter (higher) lower bound on reliability than Cronbach's alpha, which
  # assumes tau-equivalence; both are reported since alpha remains conventional.
  glb <- tryCatch(psych::glb(sub)$glb.max, error = function(e) NA_real_)

  list(
    timepoint   = timepoint_label,
    n           = nrow(sub),
    raw_alpha   = a$total$raw_alpha,
    std_alpha   = a$total$std.alpha,
    glb         = glb,
    item_stats  = a$item.stats,
    alpha_drop  = a$alpha.drop
  )
}

# Compute for each scale × timepoint
psychometrics <- list()
for (scale_name in c("PHQ-8", "GAD-7", "SWEMWBS")) {
  items <- switch(scale_name,
    "PHQ-8"   = phq_items,
    "GAD-7"   = gad_items,
    "SWEMWBS" = swem_items
  )
  for (tp in TIME_LEVELS) {
    result <- compute_alpha(df, items, tp)
    if (!is.null(result)) {
      key <- paste(scale_name, tp, sep = "_")
      psychometrics[[key]] <- result
      add_log("1.10", sprintf("%s at %s: α = %.3f, glb = %.3f (n = %d)",
        scale_name, tp, result$raw_alpha, result$glb, result$n))
    }
  }
}

# Inter-scale correlations at baseline
baseline_composites <- df %>%
  filter(Time == "Baseline") %>%
  select(PHQ_total, GAD_total, SWEMWBS_total) %>%
  drop_na()

cor_matrix <- cor(baseline_composites)
add_log("1.10", "Baseline inter-scale correlations:")
print(round(cor_matrix, 3))

# =============================================================================
# 1.11 Generate Clean Dataset
# =============================================================================
add_log("1.11", "Generating clean dataset...")

# Mean-center Age
df <- df %>%
  mutate(Age_c = Age - mean(Age, na.rm = TRUE))

add_log("1.11", sprintf("Age grand mean: %.2f (used for centering)", mean(df$Age, na.rm = TRUE)))

# Select columns for clean dataset (excluding composites — they'll be passively imputed)
# But we KEEP composites in this file for Step 2 descriptives and Step 4
# The imputation script (03) will drop them before imputation and recompute passively

clean_cols <- c(
  # ID and structure
  "Participant_ID", "Condition", "Time", "Time_weeks",
  # School
  "School_Name", "School_type", "School_demographic",
  "School_classification", "School_county",
  # Provider
  "Group_Leader_ID", "Group_Leader_ID_full",
  # Items
  phq_items, "PHQ_Functioning",
  gad_items, "GAD_Check", "GAD_Functioning",
  swem_items,
  # Composites (kept for descriptives; dropped before imputation)
  "PHQ_total", "GAD_total", "SWEMWBS_total",
  # Demographics
  "Age", "Age_c", "Gender", "Form", "Home", "Siblings",
  "Religion", "Parents_Home", "Parents_Dead",
  "Fathers_Education", "Mothers_Education",
  "Co_Curricular", "Sports", "Perceived_Academic_Abilities",
  "Tribe", "County",
  # Flags
  "Attention_Fail",
  # Spillover
  "Spillover_EP", "Spillover_Level"
)

df_clean <- df %>% select(all_of(clean_cols))

add_log("1.11", sprintf("Clean dataset dimensions: %d rows x %d columns",
  nrow(df_clean), ncol(df_clean)))

# Save
write_csv(df_clean, file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.csv"))
saveRDS(df_clean, file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.rds"))
add_log("1.11", "Saved: AnansiTrial2_cleaned.csv and .rds")

# Save psychometrics
saveRDS(psychometrics, file.path(DIR_OUTPUT, "psychometrics_step1.rds"))

# =============================================================================
# 1.12 Write Cleaning Log
# =============================================================================
log_text <- c(
  "# Step 1: Data Cleaning Log",
  paste0("Generated: ", Sys.time()),
  "",
  paste(unlist(log_entries), collapse = "\n")
)

writeLines(log_text, file.path(DIR_OUTPUT, "01_cleaning_log.md"))
add_log("1.12", "Cleaning log saved.")

cat("\n=== Step 1 Complete ===\n")
cat(sprintf("Clean dataset: %d rows x %d columns\n", nrow(df_clean), ncol(df_clean)))
cat(sprintf("Output directory: %s\n", DIR_OUTPUT))
