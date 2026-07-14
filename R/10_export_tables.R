# =============================================================================
# 10_export_tables.R — Shamiri FID 3-Arm RCT: Publication-Ready Table Export
# =============================================================================
# Exports all key results to a single Word document using flextable + officer.
# Depends on: 04_descriptives.R, 05_primary_analyses.R, 05b_noninferiority.R,
#             06_clinical_subsamples.R, 07_sensitivity.R, 08_implementation.R,
#             09_cost_effectiveness.R
# =============================================================================

source(file.path("R", "00_setup.R"))

cat("=== Step 10: Export Publication Tables ===\n")

# ---- Load all saved results ----
df_clean   <- readRDS(file.path(DIR_OUTPUT, "AnansiTrial2_cleaned.rds"))
completed  <- readRDS(file.path(DIR_OUTPUT, "completed_datasets.rds"))
desc_res   <- readRDS(file.path(DIR_OUTPUT, "step4_descriptives_results.rds"))
obs_summary <- readRDS(file.path(DIR_OUTPUT, "04_observed_outcome_summary.rds"))

# These may not exist yet — load conditionally
load_if <- function(f) {
  path <- file.path(DIR_OUTPUT, f)
  if (file.exists(path)) readRDS(path) else NULL
}

primary_res  <- load_if("step5_primary_results.rds")
ni_res       <- load_if("step5b_ni_results.rds")
clinical_res <- load_if("step6_clinical_results.rds")
sens_res     <- load_if("step7_sensitivity_results.rds")
impl_res     <- load_if("step8_implementation_results.rds")
ce_res       <- load_if("step9_cea_results.rds")

# Outcome keys only (exclude metadata like manuscript_coefficients)
primary_outcome_keys <- if (!is.null(primary_res)) {
  intersect(names(primary_res), c("PHQ", "GAD", "SWEM"))
} else character(0)

# =============================================================================
# Flextable formatting helpers
# =============================================================================

# Standard Shamiri table style
style_ft <- function(ft, caption = NULL) {
  ft <- ft %>%
    fontsize(size = 9, part = "all") %>%
    font(fontname = "Times New Roman", part = "all") %>%
    align(align = "center", part = "header") %>%
    align(j = 1, align = "left", part = "body") %>%
    padding(padding = 2, part = "all") %>%
    autofit() %>%
    border_remove() %>%
    hline_top(border = fp_border(width = 1.5), part = "header") %>%
    hline_bottom(border = fp_border(width = 1.5), part = "header") %>%
    hline_bottom(border = fp_border(width = 1.5), part = "body")

  if (!is.null(caption)) {
    ft <- set_caption(ft, caption = caption)
  }
  ft
}

fmt2 <- function(x) sprintf("%.2f", x)
fmt3 <- function(x) sprintf("%.3f", x)
fmt_p <- function(p) ifelse(p < 0.001, "< .001", sprintf("%.3f", p))
fmt_ms <- function(m, s) sprintf("%.2f (%.2f)", m, s)

# =============================================================================
# Initialise Word document
# =============================================================================
doc <- read_docx()

# Title page
doc <- doc %>%
  body_add_par("Shamiri FID 3-Arm RCT: Statistical Tables", style = "heading 1") %>%
  body_add_par(sprintf("Generated: %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
               style = "Normal") %>%
  body_add_par("", style = "Normal")

# =============================================================================
# TABLE 1: Baseline Demographics & Clinical Characteristics
# =============================================================================
cat("\n--- Table 1: Baseline characteristics ---\n")

baseline <- df_clean %>% filter(Time == "Baseline")

# ---- Continuous variables ----
cont_rows <- list()
for (v in c("Age", "Siblings")) {
  row <- baseline %>%
    group_by(Condition) %>%
    summarise(
      val = fmt_ms(mean(.data[[v]], na.rm = TRUE), sd(.data[[v]], na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    pivot_wider(names_from = Condition, values_from = val) %>%
    mutate(Variable = v, .before = 1)

  row$Total <- fmt_ms(mean(baseline[[v]], na.rm = TRUE), sd(baseline[[v]], na.rm = TRUE))

  tryCatch({
    fit <- aov(as.formula(paste(v, "~ Condition")), data = baseline)
    pval <- summary(fit)[[1]]["Condition", "Pr(>F)"]
    row$p <- fmt_p(pval)
  }, error = function(e) { row$p <<- "—" })

  cont_rows[[v]] <- row
}

# ---- Categorical variables ----
cat_summary_vars <- c("Gender", "Form", "School_Name")

cat_rows <- list()
for (v in cat_summary_vars) {
  levels_v <- sort(unique(na.omit(baseline[[v]])))

  for (lev in levels_v) {
    row <- baseline %>%
      group_by(Condition) %>%
      summarise(
        val = sprintf("%d (%.2f%%)",
                      sum(.data[[v]] == lev, na.rm = TRUE),
                      100 * mean(.data[[v]] == lev, na.rm = TRUE)),
        .groups = "drop"
      ) %>%
      pivot_wider(names_from = Condition, values_from = val) %>%
      mutate(Variable = paste0("  ", lev), .before = 1)

    row$Total <- sprintf("%d (%.2f%%)",
                         sum(baseline[[v]] == lev, na.rm = TRUE),
                         100 * mean(baseline[[v]] == lev, na.rm = TRUE))
    row$p <- ""
    cat_rows[[paste(v, lev)]] <- row
  }

  # Add header row with chi-sq test
  header_row <- tibble(Variable = v)
  tryCatch({
    tab <- table(baseline[[v]], baseline$Condition)
    test <- chisq.test(tab, simulate.p.value = any(tab < 5))
    header_row$p <- fmt_p(test$p.value)
  }, error = function(e) { header_row$p <<- "—" })

  for (cond in c("Centralized", "Decentralized", "TAU")) header_row[[cond]] <- ""
  header_row$Total <- ""
  cat_rows[[paste0(v, "_header")]] <- header_row
}

# ---- Clinical scores ----
clinical_rows <- list()
for (v in c("PHQ_total", "GAD_total", "SWEMWBS_total")) {
  label <- gsub("_total", "", v)
  row <- baseline %>%
    group_by(Condition) %>%
    summarise(
      val = fmt_ms(mean(.data[[v]], na.rm = TRUE), sd(.data[[v]], na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    pivot_wider(names_from = Condition, values_from = val) %>%
    mutate(Variable = label, .before = 1)

  row$Total <- fmt_ms(mean(baseline[[v]], na.rm = TRUE), sd(baseline[[v]], na.rm = TRUE))

  tryCatch({
    fit <- aov(as.formula(paste(v, "~ Condition")), data = baseline)
    pval <- summary(fit)[[1]]["Condition", "Pr(>F)"]
    row$p <- fmt_p(pval)
  }, error = function(e) { row$p <<- "—" })

  clinical_rows[[v]] <- row
}

# ---- Assemble Table 1 ----
# Reorder columns consistently
col_order <- c("Variable", "Centralized", "Decentralized", "TAU", "Total", "p")

all_t1_rows <- c(cont_rows,
                  cat_rows[grep("_header$", names(cat_rows))],  # headers first? No — interleave
                  clinical_rows)

# Better: build in logical order
t1_parts <- list()
# Section header: Demographics
t1_parts[["demo_header"]] <- tibble(Variable = "Demographics", Centralized = "", Decentralized = "", TAU = "", Total = "", p = "")
t1_parts <- c(t1_parts, cont_rows)

# Gender
t1_parts[["gender_header"]] <- cat_rows[["Gender_header"]]
for (nm in grep("^Gender ", names(cat_rows), value = TRUE)) t1_parts[[nm]] <- cat_rows[[nm]]

# Form
t1_parts[["form_header"]] <- cat_rows[["Form_header"]]
for (nm in grep("^Form ", names(cat_rows), value = TRUE)) t1_parts[[nm]] <- cat_rows[[nm]]

# School
t1_parts[["school_header"]] <- cat_rows[["School_Name_header"]]
for (nm in grep("^School_Name ", names(cat_rows), value = TRUE)) t1_parts[[nm]] <- cat_rows[[nm]]

# Clinical scores
t1_parts[["clin_header"]] <- tibble(Variable = "Clinical Scores", Centralized = "", Decentralized = "", TAU = "", Total = "", p = "")
t1_parts <- c(t1_parts, clinical_rows)

table1_df <- bind_rows(t1_parts) %>% select(all_of(col_order))

n_cen <- sum(baseline$Condition == "Centralized")
n_dec <- sum(baseline$Condition == "Decentralized")
n_tau <- sum(baseline$Condition == "TAU")

ft_t1 <- flextable(table1_df) %>%
  set_header_labels(
    Variable = "",
    Centralized = sprintf("Centralized\n(n = %d)", n_cen),
    Decentralized = sprintf("Decentralized\n(n = %d)", n_dec),
    TAU = sprintf("TAU\n(n = %d)", n_tau),
    Total = sprintf("Total\n(N = %d)", nrow(baseline)),
    p = "p"
  ) %>%
  style_ft(caption = "Table 1. Baseline Sample Characteristics by Condition") %>%
  bold(i = which(table1_df$Variable %in% c("Demographics", "Clinical Scores",
                                             "Gender", "Form", "School_Name")),
       j = 1)

doc <- doc %>%
  body_add_par("Table 1. Baseline Sample Characteristics", style = "heading 2") %>%
  body_add_flextable(ft_t1) %>%
  body_add_par("Note. Values are M (SD) for continuous variables and n (%) for categorical variables. p-values from one-way ANOVA (continuous) or chi-square test (categorical).",
               style = "Normal") %>%
  body_add_break()

cat("  Table 1 done.\n")

# =============================================================================
# TABLE 2: Observed Outcome Means by Condition × Timepoint
# =============================================================================
cat("--- Table 2: Observed outcome trajectories ---\n")

outcome_labels <- c(PHQ_total = "PHQ-8", GAD_total = "GAD-7", SWEMWBS_total = "SWEMWBS")

for (outcome in c("PHQ_total", "GAD_total", "SWEMWBS_total")) {
  label <- outcome_labels[outcome]
  m_col <- paste0(outcome, "_mean")
  s_col <- paste0(outcome, "_sd")
  n_col <- paste0(outcome, "_n")

  tbl <- obs_summary %>%
    mutate(
      value = sprintf("%.2f (%.2f)", .data[[m_col]], .data[[s_col]]),
      n = .data[[n_col]]
    ) %>%
    select(Condition, Time, value, n) %>%
    pivot_wider(names_from = Time, values_from = c(value, n),
                names_glue = "{Time}_{.value}")

  # Clean up column names for display
  tbl_display <- tbl %>%
    select(Condition,
           `Baseline` = Baseline_value, `n_BL` = Baseline_n,
           `Midpoint` = Midpoint_value, `n_Mid` = Midpoint_n,
           `Endpoint` = Endpoint_value, `n_End` = Endpoint_n,
           `1-Month FU` = `1-Month FU_value`, `n_FU` = `1-Month FU_n`)

  ft <- flextable(tbl_display) %>%
    style_ft(caption = sprintf("Table 2%s. Observed %s Scores by Condition and Timepoint",
                                ifelse(outcome == "PHQ_total", "a",
                                       ifelse(outcome == "GAD_total", "b", "c")),
                                label))

  doc <- doc %>%
    body_add_par(sprintf("Table 2%s. Observed %s Scores",
                         ifelse(outcome == "PHQ_total", "a",
                                ifelse(outcome == "GAD_total", "b", "c")),
                         label), style = "heading 2") %>%
    body_add_flextable(ft) %>%
    body_add_par("Note. Values are M (SD). n = number of observed (non-missing) responses.",
                 style = "Normal") %>%
    body_add_break()
}

cat("  Table 2 done.\n")

# =============================================================================
# TABLE 3: Primary Pooled Fixed Effects (Step 5)
# =============================================================================
if (!is.null(primary_res)) {
  cat("--- Table 3: Primary pooled fixed effects ---\n")

  for (out_name in primary_outcome_keys) {
    ps <- primary_res[[out_name]]$pooled_summary

    tbl <- ps %>%
      mutate(
        Estimate = fmt2(estimate),
        SE = fmt2(std.error),
        `95% CI` = sprintf("[%s, %s]", fmt2(`2.5 %`), fmt2(`97.5 %`)),
        p = fmt_p(p.value)
      ) %>%
      select(Term = term, Estimate, SE, `95% CI`, p)

    label <- gsub("_total", "", ifelse(out_name == "SWEM", "SWEMWBS", out_name))

    ft <- flextable(tbl) %>%
      style_ft(caption = sprintf("Table 3. %s: Pooled Fixed Effects (ITT)", label))

    doc <- doc %>%
      body_add_par(sprintf("Table 3%s. %s Pooled Fixed Effects",
                           ifelse(out_name == "PHQ", "a",
                                  ifelse(out_name == "GAD", "b", "c")),
                           label), style = "heading 2") %>%
      body_add_flextable(ft) %>%
      body_add_par(paste0("Note. Estimates pooled across ", length(completed), " multiply imputed datasets using Rubin's rules. Reference levels: Time = Baseline, Condition = Centralized."),
                   style = "Normal") %>%
      body_add_break()
  }

  cat("  Table 3 done.\n")

  # ===========================================================================
  # TABLE 4: Estimated Marginal Means
  # ===========================================================================
  cat("--- Table 4: EMMs ---\n")

  for (out_name in primary_outcome_keys) {
    emm <- primary_res[[out_name]]$emm_pooled

    tbl <- emm %>%
      mutate(
        `EMM` = fmt2(emmean),
        SE = fmt2(SE),
        `95% CI` = sprintf("[%s, %s]", fmt2(lower.CL), fmt2(upper.CL))
      ) %>%
      select(Time, Condition, EMM, SE, `95% CI`)

    label <- gsub("_total", "", ifelse(out_name == "SWEM", "SWEMWBS", out_name))

    ft <- flextable(tbl) %>%
      style_ft(caption = sprintf("Table 4. %s: Estimated Marginal Means", label)) %>%
      merge_v(j = "Time")

    doc <- doc %>%
      body_add_par(sprintf("Table 4%s. %s Estimated Marginal Means",
                           ifelse(out_name == "PHQ", "a",
                                  ifelse(out_name == "GAD", "b", "c")),
                           label), style = "heading 2") %>%
      body_add_flextable(ft) %>%
      body_add_par(paste0("Note. EMMs pooled across ", length(completed), " imputations. CIs are asymptotic (z-based)."),
                   style = "Normal") %>%
      body_add_break()
  }

  cat("  Table 4 done.\n")

  # ===========================================================================
  # TABLE 4d: Combined EMM Table (Supplement)
  # ===========================================================================
  cat("--- Table 4d: Combined EMM table ---\n")

  if (!is.null(primary_res$manuscript_coefficients$emm_combined)) {
    emm_all <- primary_res$manuscript_coefficients$emm_combined %>%
      mutate(
        `EMM` = fmt2(EMM),
        SE = fmt2(SE),
        `95% CI` = sprintf("[%s, %s]", fmt2(CI_lower), fmt2(CI_upper))
      ) %>%
      select(Outcome, Time, Condition, EMM, SE, `95% CI`)

    ft <- flextable(emm_all) %>%
      style_ft(caption = "Table 4d. Full-Sample Estimated Marginal Means: All Outcomes × Timepoints × Conditions") %>%
      merge_v(j = c("Outcome", "Time"))

    doc <- doc %>%
      body_add_par("Table 4d. Combined EMM Table (Supplement)", style = "heading 2") %>%
      body_add_flextable(ft) %>%
      body_add_par(paste0("Note. EMMs pooled across ", length(completed), " imputations (Rubin's rules). 3 outcomes × 4 timepoints × 3 conditions = 36 cells."),
                   style = "Normal") %>%
      body_add_break()

    cat("  Table 4d done.\n")
  }

  # ===========================================================================
  # TABLE 5: Pairwise Contrasts
  # ===========================================================================
  cat("--- Table 5: Pairwise contrasts ---\n")

  for (out_name in primary_outcome_keys) {
    contr <- primary_res[[out_name]]$contrasts_pooled

    tbl <- contr %>%
      mutate(
        Difference = fmt2(estimate),
        SE = fmt2(SE),
        `95% CI` = sprintf("[%s, %s]", fmt2(ci_lower), fmt2(ci_upper)),
        p = fmt_p(p_value),
        p_FDR = fmt_p(p_fdr)
      ) %>%
      select(Contrast = contrast, Time, Difference, SE, `95% CI`, p, p_FDR)

    label <- gsub("_total", "", ifelse(out_name == "SWEM", "SWEMWBS", out_name))

    ft <- flextable(tbl) %>%
      style_ft(caption = sprintf("Table 5. %s: Pairwise Contrasts", label)) %>%
      merge_v(j = "Contrast")

    doc <- doc %>%
      body_add_par(sprintf("Table 5%s. %s Pairwise Contrasts",
                           ifelse(out_name == "PHQ", "a",
                                  ifelse(out_name == "GAD", "b", "c")),
                           label), style = "heading 2") %>%
      body_add_flextable(ft) %>%
      body_add_par("Note. FDR-adjusted p-values. Positive values indicate first condition scored higher.",
                   style = "Normal") %>%
      body_add_break()
  }

  cat("  Table 5 done.\n")

  # ===========================================================================
  # TABLE 6: Effect Sizes (Within-arm d + Between-arm dppc2)
  # ===========================================================================
  cat("--- Table 6: Effect sizes ---\n")

  for (out_name in primary_outcome_keys) {
    # Within-arm
    within_es <- primary_res[[out_name]]$within_es %>%
      mutate(
        `Cohen's d` = fmt2(d_mean),
        `95% CI` = sprintf("[%s, %s]", fmt2(d_lower), fmt2(d_upper)),
        Type = "Within-arm"
      ) %>%
      select(Type, Condition, Timepoint, `Cohen's d`, `95% CI`)

    # Between-arm dppc2
    dppc2 <- primary_res[[out_name]]$dppc2 %>%
      mutate(
        `Cohen's d` = fmt2(dppc2_mean),
        `95% CI` = sprintf("[%s, %s]", fmt2(dppc2_lower), fmt2(dppc2_upper)),
        Type = "Between-arm (dppc2)",
        Condition = Comparison
      ) %>%
      select(Type, Condition, Timepoint, `Cohen's d`, `95% CI`)

    tbl <- bind_rows(within_es, dppc2)

    label <- gsub("_total", "", ifelse(out_name == "SWEM", "SWEMWBS", out_name))

    ft <- flextable(tbl) %>%
      style_ft(caption = sprintf("Table 6. %s: Effect Sizes", label)) %>%
      merge_v(j = c("Type", "Condition"))

    doc <- doc %>%
      body_add_par(sprintf("Table 6%s. %s Effect Sizes",
                           ifelse(out_name == "PHQ", "a",
                                  ifelse(out_name == "GAD", "b", "c")),
                           label), style = "heading 2") %>%
      body_add_flextable(ft) %>%
      body_add_par(paste0("Note. Within-arm: pre-post Cohen's d (positive = improvement). Between-arm: dppc2 (positive = intervention better than TAU). Pooled across ", length(completed), " imputations."),
                   style = "Normal") %>%
      body_add_break()
  }

  cat("  Table 6 done.\n")
}

# =============================================================================
# TABLE 7: Non-Inferiority Results (Step 5b)
# =============================================================================
if (!is.null(ni_res)) {
  cat("--- Table 7: Non-inferiority ---\n")

  # ni_res structure depends on 05b output — build from whatever is saved
  tryCatch({
    ni_tbl <- ni_res$decision_table

    if (!is.null(ni_tbl)) {
      ft <- flextable(ni_tbl) %>%
        style_ft(caption = "Table 7. Non-Inferiority Testing: Decentralized vs. Centralized")

      doc <- doc %>%
        body_add_par("Table 7. Non-Inferiority Results", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. TOST with 90% CIs. NI margin Δ = 2.0 points. NI declared if upper bound of 90% CI < Δ.",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 7 done.\n")
    }

    # Forest plot data as supplementary table
    if (!is.null(ni_res$forest_plot_data)) {
      fp_tbl <- ni_res$forest_plot_data %>%
        select(Population, Row_Label, `Est (Dec-Cen)`, `90% CI`, `95% CI`, Delta, Verdict)

      ft_fp <- flextable(fp_tbl) %>%
        style_ft(caption = "Table 7b. Equivalence Forest Plot Data (Dec vs Cen)") %>%
        merge_v(j = "Population")

      doc <- doc %>%
        body_add_par("Table 7b. Equivalence Forest Plot Data", style = "heading 2") %>%
        body_add_flextable(ft_fp) %>%
        body_add_par("Note. Data underlying Figure 5b. Thick bar = 90% CI, thin bar = 95% CI. NI declared when upper 90% CI < +Δ.",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 7b (forest data) done.\n")
    }
  }, error = function(e) cat(sprintf("  Table 7 skipped: %s\n", conditionMessage(e))))
}

# =============================================================================
# TABLE 8: Clinical Subsample Results (Step 6)
# =============================================================================
if (!is.null(clinical_res)) {
  cat("--- Table 8: Clinical subsample contrasts ---\n")

  for (sub_name in names(clinical_res)) {
    sub <- clinical_res[[sub_name]]
    if (is.null(sub)) next

    for (out_key in setdiff(names(sub), "sub_sizes")) {
      contr <- sub[[out_key]]$contrasts_pooled
      if (is.null(contr)) next

      tbl <- contr %>%
        mutate(
          Difference = fmt2(estimate),
          SE = fmt2(SE),
          `95% CI` = sprintf("[%s, %s]", fmt2(ci_lower), fmt2(ci_upper)),
          p = fmt_p(p_value),
          p_FDR = fmt_p(p_fdr)
        ) %>%
        select(Contrast = contrast, Time, Difference, SE, `95% CI`, p, p_FDR)

      n_sub <- round(median(sub$sub_sizes))

      ft <- flextable(tbl) %>%
        style_ft(caption = sprintf("Table 8. %s / %s: Pairwise Contrasts (n ≈ %d)",
                                    sub_name, out_key, n_sub)) %>%
        merge_v(j = "Contrast")

      doc <- doc %>%
        body_add_par(sprintf("Table 8. %s — %s Contrasts (n ≈ %d)",
                             sub_name, out_key, n_sub), style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. Clinical subsample (baseline score ≥ 10). FDR-adjusted.",
                     style = "Normal") %>%
        body_add_break()
    }
  }

  cat("  Table 8 done.\n")
}

# =============================================================================
# TABLE 9: Sensitivity Analysis Summary (Step 7)
# =============================================================================
if (!is.null(sens_res)) {
  cat("--- Table 9: Sensitivity analyses ---\n")

  # Complete-case vs. imputed comparison
  if (!is.null(sens_res$complete_case)) {
    comparison_rows <- list()

    for (out_name in names(sens_res$complete_case)) {
      cc <- sens_res$complete_case[[out_name]]
      if (is.null(cc) || is.null(primary_res[[out_name]])) next

      cc_emm <- cc$emm %>%
        select(Time, Condition, cc_emmean = emmean)
      imp_emm <- primary_res[[out_name]]$emm_pooled %>%
        select(Time, Condition, imp_emmean = emmean)

      comp <- cc_emm %>%
        left_join(imp_emm, by = c("Time", "Condition")) %>%
        mutate(
          Outcome = out_name,
          `CC EMM` = fmt2(cc_emmean),
          `MI EMM` = fmt2(imp_emmean),
          Diff = fmt2(imp_emmean - cc_emmean)
        ) %>%
        select(Outcome, Time, Condition, `CC EMM`, `MI EMM`, Diff)

      comparison_rows[[out_name]] <- comp
    }

    if (length(comparison_rows) > 0) {
      tbl <- bind_rows(comparison_rows)

      ft <- flextable(tbl) %>%
        style_ft(caption = "Table 9a. Complete-Case vs. Multiple Imputation EMMs") %>%
        merge_v(j = c("Outcome", "Time"))

      doc <- doc %>%
        body_add_par("Table 9a. Complete-Case vs. MI Comparison", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. CC = complete-case analysis. MI = multiple imputation (m = 50). Diff = MI − CC.",
                     style = "Normal") %>%
        body_add_break()
    }
  }

  # Complete-case clinical subsamples
  if (!is.null(sens_res$complete_case_clinical)) {
    cc_clin_rows <- list()

    for (out_name in names(sens_res$complete_case_clinical)) {
      cc_clin <- sens_res$complete_case_clinical[[out_name]]
      if (is.null(cc_clin) || is.null(cc_clin$emm)) next

      cc_emm <- cc_clin$emm %>%
        mutate(
          Outcome = out_name,
          Subsample = cc_clin$label,
          `CC EMM` = fmt2(emmean),
          SE = fmt2(SE)
        ) %>%
        select(Outcome, Subsample, Time, Condition, `CC EMM`, SE)

      cc_clin_rows[[out_name]] <- cc_emm
    }

    if (length(cc_clin_rows) > 0) {
      tbl <- bind_rows(cc_clin_rows)

      ft <- flextable(tbl) %>%
        style_ft(caption = "Table 9b. Complete-Case Clinical Subsample EMMs (Outcome-Specific)") %>%
        merge_v(j = c("Outcome", "Subsample", "Time"))

      doc <- doc %>%
        body_add_par("Table 9b. CC Clinical Subsample EMMs", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. Outcome-specific subsamples: PHQ → PHQ ≥ 10, GAD → GAD ≥ 10, SWEMWBS → Either ≥ 10. Complete-case (observed data only).",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 9b (CC clinical) done.\n")
    }
  }

  # Spillover prevalence table
  if (!is.null(sens_res$spillover$prevalence)) {
    cat("--- Table 9c: Spillover prevalence ---\n")

    spill_wide <- sens_res$spillover$prevalence$wide
    spill_any  <- sens_res$spillover$prevalence$any_spillover
    spill_chi  <- sens_res$spillover$prevalence$chi_sq

    ft_sp <- flextable(spill_wide) %>%
      style_ft(caption = "Table 9c. Self-Reported Spillover Prevalence by Condition (Endpoint)")

    any_row <- spill_any %>%
      mutate(cell = sprintf("%d/%d (%.1f%%)", n_any, N_arm, pct_any)) %>%
      select(Condition, cell) %>%
      pivot_wider(names_from = Condition, values_from = cell) %>%
      mutate(Spillover_Label = "Any spillover", .before = 1)

    ft_any <- flextable(any_row) %>%
      style_ft(caption = "")

    chi_note <- sprintf(
      "Note. Self-reported spillover at Endpoint. Chi-square: χ²(%d) = %.2f, p = %s. 'Any spillover' = Sometimes + Many times combined.",
      spill_chi$df, spill_chi$statistic, fmt_p(spill_chi$p_value)
    )

    doc <- doc %>%
      body_add_par("Table 9c. Spillover Prevalence by Condition", style = "heading 2") %>%
      body_add_flextable(ft_sp) %>%
      body_add_par("", style = "Normal") %>%
      body_add_flextable(ft_any) %>%
      body_add_par(chi_note, style = "Normal") %>%
      body_add_break()

    cat("  Table 9c (spillover prevalence) done.\n")
  }

  # Dose-response direction table
  if (!is.null(sens_res$spillover$dose_response_direction)) {
    cat("--- Table 9d: Dose-response direction ---\n")

    dr_dir <- sens_res$spillover$dose_response_direction %>%
      mutate(
        Estimate = fmt2(Estimate),
        SE = fmt2(SE),
        p = fmt_p(p_value)
      ) %>%
      select(Outcome, Term, Estimate, SE, p, Direction, Significance)

    ft_dr <- flextable(dr_dir) %>%
      style_ft(caption = "Table 9d. Spillover Dose-Response Direction Summary") %>%
      merge_v(j = "Outcome")

    doc <- doc %>%
      body_add_par("Table 9d. Spillover Dose-Response Coefficients", style = "heading 2") %>%
      body_add_flextable(ft_dr) %>%
      body_add_par("Note. From linear mixed models within TAU arm at Endpoint. 'Direction' interprets the coefficient relative to each outcome's valence.",
                   style = "Normal") %>%
      body_add_break()

    cat("  Table 9d (dose-response direction) done.\n")
  }

  # Spillover bias analysis
  if (!is.null(sens_res$spillover$bias_analysis)) {
    bias_tbl <- sens_res$spillover$bias_analysis %>%
      mutate(
        `Observed dppc2` = fmt2(Observed_dppc2),
        `Adjusted dppc2` = fmt2(Adjusted_dppc2),
        Factor = fmt2(Adjustment_factor)
      ) %>%
      select(Outcome, Comparison, Scenario, `Observed dppc2`, `Adjusted dppc2`, Factor)

    ft <- flextable(bias_tbl) %>%
      style_ft(caption = "Table 9e. Spillover Quantitative Bias Analysis") %>%
      merge_v(j = c("Outcome", "Comparison"))

    doc <- doc %>%
      body_add_par("Table 9e. Spillover Bias Analysis", style = "heading 2") %>%
      body_add_flextable(ft) %>%
      body_add_par("Note. Scenarios assume spillover accounts for 25%, 50%, or 75% of the treatment effect in TAU. Adjustment factor = 1/(1 − avg_dose × scenario).",
                   style = "Normal") %>%
      body_add_break()
  }

  # ---- Clinical subsample spillover results (7.2c) ----
  if (!is.null(sens_res$spillover_clinical)) {

    # 9f: Clinical dose-response direction
    if (!is.null(sens_res$spillover_clinical$dose_response_direction) &&
        nrow(sens_res$spillover_clinical$dose_response_direction) > 0) {
      cat("--- Table 9f: Clinical spillover dose-response ---\n")

      dr_clin <- sens_res$spillover_clinical$dose_response_direction %>%
        mutate(
          Estimate = fmt2(Estimate),
          SE = fmt2(SE),
          p = fmt_p(p_value)
        ) %>%
        select(Outcome, Term, Estimate, SE, p, Direction, Significance)

      ft_dr_clin <- flextable(dr_clin) %>%
        style_ft(caption = "Table 9f. Clinical Subsample: Spillover Dose-Response Direction") %>%
        merge_v(j = "Outcome")

      doc <- doc %>%
        body_add_par("Table 9f. Clinical Spillover Dose-Response", style = "heading 2") %>%
        body_add_flextable(ft_dr_clin) %>%
        body_add_par("Note. Outcome-specific clinical subsamples (PHQ >= 10, GAD >= 10, Either >= 10). Baseline score NOT included as covariate (range restriction).",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 9f done.\n")
    }

    # 9g: Clinical spillover bias analysis
    if (!is.null(sens_res$spillover_clinical$bias_analysis) &&
        nrow(sens_res$spillover_clinical$bias_analysis) > 0) {
      cat("--- Table 9g: Clinical spillover bias analysis ---\n")

      bias_clin <- sens_res$spillover_clinical$bias_analysis %>%
        mutate(
          `Observed dppc2` = fmt2(Observed_dppc2),
          `Adjusted dppc2` = fmt2(Adjusted_dppc2),
          Factor = fmt2(Adjustment_factor)
        ) %>%
        select(Outcome, Comparison, Scenario, `Observed dppc2`, `Adjusted dppc2`, Factor)

      ft_bias_clin <- flextable(bias_clin) %>%
        style_ft(caption = "Table 9g. Clinical Subsample: Spillover Bias Analysis") %>%
        merge_v(j = c("Outcome", "Comparison"))

      doc <- doc %>%
        body_add_par("Table 9g. Clinical Spillover Bias Analysis", style = "heading 2") %>%
        body_add_flextable(ft_bias_clin) %>%
        body_add_par("Note. Clinical subsample dppc2 values. Scenarios: spillover accounts for 25%, 50%, or 75% of treatment effect.",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 9g done.\n")
    }
  }

  # ---- Clinical additional sensitivity results (7.3c) ----
  if (!is.null(sens_res$additional_clinical)) {

    # 9h: Clinical sensitivity comparison table (interaction terms across specs)
    if (!is.null(sens_res$additional_clinical$comparison_table) &&
        nrow(sens_res$additional_clinical$comparison_table) > 0) {
      cat("--- Table 9h: Clinical sensitivity comparison ---\n")

      clin_comp <- sens_res$additional_clinical$comparison_table %>%
        mutate(
          Estimate = fmt2(Estimate),
          SE = fmt2(SE),
          p = fmt_p(p)
        )

      ft_clin_comp <- flextable(clin_comp) %>%
        style_ft(caption = "Table 9h. Clinical Subsample: Sensitivity Comparison (Time x Condition Interactions)") %>%
        merge_v(j = c("Outcome", "Specification"))

      doc <- doc %>%
        body_add_par("Table 9h. Clinical Sensitivity Comparison", style = "heading 2") %>%
        body_add_flextable(ft_clin_comp) %>%
        body_add_par("Note. Time x Condition interaction terms from alternative model specifications on clinical subsamples. Baseline score excluded from all clinical models.",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 9h done.\n")
    }

    # 9i: Random slopes comparison (clinical)
    rs_clin_rows <- list()
    for (key in grep("^random_slopes_", names(sens_res$additional_clinical), value = TRUE)) {
      rs <- sens_res$additional_clinical[[key]]
      if (!is.null(rs) && !is.null(rs$aic_ri)) {
        out_name <- gsub("random_slopes_", "", key)
        rs_clin_rows[[key]] <- tibble(
          Outcome = out_name,
          Subsample = rs$label,
          `AIC (RI)` = fmt2(rs$aic_ri),
          `BIC (RI)` = fmt2(rs$bic_ri),
          `AIC (RS)` = fmt2(rs$aic_rs),
          `BIC (RS)` = fmt2(rs$bic_rs),
          Singular = ifelse(rs$singular, "Yes", "No")
        )
      }
    }

    if (length(rs_clin_rows) > 0) {
      cat("--- Table 9i: Clinical random slopes comparison ---\n")

      rs_clin_tbl <- bind_rows(rs_clin_rows)
      ft_rs_clin <- flextable(rs_clin_tbl) %>%
        style_ft(caption = "Table 9i. Clinical Subsample: Random Slopes vs. Random Intercepts")

      doc <- doc %>%
        body_add_par("Table 9i. Clinical Random Slopes Comparison", style = "heading 2") %>%
        body_add_flextable(ft_rs_clin) %>%
        body_add_par("Note. Model fit comparison on first imputed dataset. RI = random intercepts only, RS = random slopes for Time. Clinical subsamples without baseline covariate.",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 9i done.\n")
    }
  }

  cat("  Table 9 done.\n")
}

# =============================================================================
# TABLE 10: Implementation Outcomes (Step 8)
# =============================================================================
if (!is.null(impl_res)) {
  cat("--- Table 10: Implementation outcomes ---\n")

  tryCatch({
    if (!is.null(impl_res$retention)) {
      ret <- impl_res$retention
      ft <- flextable(ret) %>%
        style_ft(caption = "Table 10a. Session Retention by Condition")

      doc <- doc %>%
        body_add_par("Table 10a. Session Retention", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_break()
    }

    # Retention by outcome × arm × timepoint
    if (!is.null(impl_res$retention_by_outcome)) {
      rbo <- impl_res$retention_by_outcome
      ft_rbo <- flextable(rbo) %>%
        style_ft(caption = "Table 10b. Data Availability by Outcome × Condition × Timepoint") %>%
        merge_v(j = "Condition")

      doc <- doc %>%
        body_add_par("Table 10b. Data Availability by Outcome", style = "heading 2") %>%
        body_add_flextable(ft_rbo) %>%
        body_add_par("Note. N with ≥ 1 non-missing item per outcome scale. PHQ = PHQ-8, GAD = GAD-7, SWEM = SWEMWBS.",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 10b (retention by outcome) done.\n")
    }

    # CONSORT attrition manuscript table
    if (!is.null(impl_res$consort_manuscript)) {
      cm <- impl_res$consort_manuscript
      ft_cm <- flextable(cm) %>%
        style_ft(caption = "Table 10c. CONSORT Attrition Table (Manuscript-Ready)") %>%
        merge_v(j = "Condition")

      doc <- doc %>%
        body_add_par("Table 10c. CONSORT Attrition", style = "heading 2") %>%
        body_add_flextable(ft_cm) %>%
        body_add_par("Note. N_randomized = baseline allocation. N_analyzed = participants with ≥ 1 outcome item. N_lost = N_randomized − N_analyzed.",
                     style = "Normal") %>%
        body_add_break()

      cat("  Table 10c (CONSORT attrition) done.\n")
    }

    if (!is.null(impl_res$penetration)) {
      pen <- impl_res$penetration
      ft <- flextable(pen) %>%
        style_ft(caption = "Table 10b. Penetration Rates by Condition and Timepoint")

      doc <- doc %>%
        body_add_par("Table 10b. Penetration Rates", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_break()
    }

    cat("  Table 10 done.\n")
  }, error = function(e) cat(sprintf("  Table 10 skipped: %s\n", conditionMessage(e))))
}

# =============================================================================
# TABLE 11: Cost-Effectiveness (Step 9)
# =============================================================================
if (!is.null(ce_res)) {
  cat("--- Table 11: Cost-effectiveness ---\n")

  tryCatch({

    # ---- 11a: Historical cost trajectory ----
    if (!is.null(ce_res$cost_history)) {
      ch <- ce_res$cost_history %>%
        mutate(
          Users = format(users, big.mark = ","),
          `Cost/Student (USD)` = sprintf("$%.2f", cost_per_student)
        ) %>%
        select(Phase = phase, Period = period, Users, `Cost/Student (USD)`)

      ft <- flextable(ch) %>%
        style_ft(caption = "Table 11a. Historical Cost Trajectory by Program Phase")

      doc <- doc %>%
        body_add_par("Table 11a. Historical Cost Trajectory", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. Per-student costs in 2023 USD from Shamiri micro-costing data.",
                     style = "Normal") %>%
        body_add_break()
    }

    # ---- 11b: ECR table ----
    if (!is.null(ce_res$ecr_table)) {
      ft <- flextable(ce_res$ecr_table) %>%
        style_ft(caption = "Table 11b. Enhanced Cost Ratios (ECR)")

      doc <- doc %>%
        body_add_par("Table 11b. Enhanced Cost Ratios", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. ECR = cost per 1-point reduction. MCID comparison: PHQ ≥ 3.7, GAD ≥ 3.3.",
                     style = "Normal") %>%
        body_add_break()
    }

    # ---- 11c: NNT table ----
    if (!is.null(ce_res$nnt_table)) {
      ft <- flextable(ce_res$nnt_table) %>%
        style_ft(caption = "Table 11c. Number Needed to Treat (NNT)")

      doc <- doc %>%
        body_add_par("Table 11c. Number Needed to Treat", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. NNT based on reliable change index thresholds (PHQ ≥ 5, GAD ≥ 4).",
                     style = "Normal") %>%
        body_add_break()
    }

    # ---- 11d: ICER table ----
    if (!is.null(ce_res$icer_table)) {
      ft <- flextable(ce_res$icer_table) %>%
        style_ft(caption = "Table 11d. Incremental Cost-Effectiveness Ratios (ICERs)")

      doc <- doc %>%
        body_add_par("Table 11d. Incremental Cost-Effectiveness Ratios", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. ICER = ΔCost / ΔEffect. Negative ICER with positive ΔEffect = dominant (less costly, more effective).",
                     style = "Normal") %>%
        body_add_break()
    }

    # ---- 11e: ICER sensitivity to cost scenarios ----
    if (!is.null(ce_res$scenario_icer_table)) {
      ft <- flextable(ce_res$scenario_icer_table) %>%
        style_ft(caption = "Table 11e. ICER Sensitivity to Cost Scenarios")

      doc <- doc %>%
        body_add_par("Table 11e. ICER Sensitivity to Cost Scenarios", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. Base case uses 2023 RCT costs. Scale-up and partner costs are observed, not projected.",
                     style = "Normal") %>%
        body_add_break()
    }

    # ---- 11f: Structural sensitivity analysis ----
    if (!is.null(ce_res$structural_table)) {
      ft <- flextable(ce_res$structural_table) %>%
        style_ft(caption = "Table 11f. Structural Sensitivity Analysis")

      doc <- doc %>%
        body_add_par("Table 11f. Structural Sensitivity Analysis", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. Scenarios vary both costs and effects simultaneously to test robustness.",
                     style = "Normal") %>%
        body_add_break()
    }

    # ---- 11g: WTP anchors ----
    if (!is.null(ce_res$wtp_anchors)) {
      wtp_tbl <- ce_res$wtp_anchors %>%
        filter(!is.na(value)) %>%
        arrange(value) %>%
        mutate(
          `Value (KES)` = ifelse(!is.na(value_ksh), format(round(value_ksh), big.mark = ","), "—"),
          `Value (USD)` = sprintf("$%.2f", value),
          Source = source
        ) %>%
        select(Anchor = label, `Value (KES)`, `Value (USD)`, Source)

      ft <- flextable(wtp_tbl) %>%
        style_ft(caption = "Table 11g. Willingness-to-Pay Anchors for CEAC Interpretation")

      doc <- doc %>%
        body_add_par("Table 11g. WTP Anchors", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. Parent WTP from Enoomatasiani BDM auction (n = 97 parents, Kajiado County). Staff WTP from internal BDM exercise (n = 11). Exchange rate: Ksh 130 = $1 USD.",
                     style = "Normal") %>%
        body_add_break()
    }

    # ---- 11h: Parent WTP demand curve ----
    if (!is.null(ce_res$wtp_demand_curve)) {
      dc <- ce_res$wtp_demand_curve %>%
        mutate(
          `Price (KES)` = format(price_ksh, big.mark = ","),
          `Price (USD)` = sprintf("$%.2f", price_usd),
          `% WTP ≥ Price` = sprintf("%d%%", pct_wtp),
          `Bidders at Price` = n_bidders
        ) %>%
        select(`Price (KES)`, `Price (USD)`, `% WTP ≥ Price`, `Bidders at Price`)

      ft <- flextable(dc) %>%
        style_ft(caption = "Table 11h. Parent WTP Demand Curve (Enoomatasiani BDM, n = 97)")

      doc <- doc %>%
        body_add_par("Table 11h. Parent WTP Demand Curve", style = "heading 2") %>%
        body_add_flextable(ft) %>%
        body_add_par("Note. From BDM (Becker-DeGroot-Marschak) auction with parents at Enoomatasiani Mixed Secondary, Kajiado County. 85% female respondents, 69% earning < Ksh 10,000/month.",
                     style = "Normal") %>%
        body_add_break()
    }

    cat("  Table 11 done.\n")
  }, error = function(e) cat(sprintf("  Table 11 skipped: %s\n", conditionMessage(e))))
}

# =============================================================================
# Write final Word document
# =============================================================================
out_path <- file.path(DIR_OUTPUT, "Shamiri_FID_RCT_Tables.docx")
print(doc, target = out_path)

cat(sprintf("\n=== Tables exported to: %s ===\n", out_path))

# =============================================================================
# MARKDOWN EXPORT — All tables as a single .md file
# =============================================================================
cat("\n=== Exporting tables to Markdown ===\n")

md_path <- file.path(DIR_OUTPUT, "Shamiri_FID_RCT_Tables.md")
md_lines <- character(0)
md_add <- function(...) md_lines <<- c(md_lines, paste0(...))

# Helper: data frame to markdown table
df_to_md <- function(df, caption = NULL) {
  if (!is.null(caption)) md_add("\n### ", caption, "\n")
  cols <- names(df)
  md_add("| ", paste(cols, collapse = " | "), " |")
  md_add("| ", paste(rep("---", length(cols)), collapse = " | "), " |")
  for (i in seq_len(nrow(df))) {
    vals <- sapply(df[i, ], function(x) as.character(x))
    md_add("| ", paste(vals, collapse = " | "), " |")
  }
  md_add("")
}

md_add("# Shamiri FID 3-Arm RCT: Statistical Tables")
md_add(sprintf("\nGenerated: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M")))
md_add("---\n")

# ---- Table 1: Baseline ----
if (exists("table1_df")) {
  df_to_md(table1_df, "Table 1. Baseline Sample Characteristics")
  md_add("*Note.* Values are M (SD) for continuous variables and n (%) for categorical.\n")
}

# ---- Table 2: Observed outcomes ----
for (outcome in c("PHQ_total", "GAD_total", "SWEMWBS_total")) {
  label <- c(PHQ_total = "PHQ-8", GAD_total = "GAD-7", SWEMWBS_total = "SWEMWBS")[outcome]
  m_col <- paste0(outcome, "_mean")
  s_col <- paste0(outcome, "_sd")
  n_col <- paste0(outcome, "_n")

  tbl <- obs_summary %>%
    mutate(value = sprintf("%.2f (%.2f)", .data[[m_col]], .data[[s_col]]),
           n = .data[[n_col]]) %>%
    select(Condition, Time, value, n)

  df_to_md(tbl, sprintf("Table 2. Observed %s Scores", label))
}

# ---- Table 3-6: Primary results ----
if (!is.null(primary_res)) {
  for (out_name in primary_outcome_keys) {
    label <- gsub("_total", "", ifelse(out_name == "SWEM", "SWEMWBS", out_name))

    # Fixed effects
    ps <- primary_res[[out_name]]$pooled_summary %>%
      mutate(Estimate = fmt2(estimate), SE = fmt2(std.error),
             CI = sprintf("[%s, %s]", fmt2(`2.5 %`), fmt2(`97.5 %`)),
             p = fmt_p(p.value)) %>%
      select(Term = term, Estimate, SE, CI, p)
    df_to_md(ps, sprintf("Table 3. %s: Pooled Fixed Effects", label))

    # EMMs
    emm <- primary_res[[out_name]]$emm_pooled %>%
      mutate(EMM = fmt2(emmean), SE = fmt2(SE),
             CI = sprintf("[%s, %s]", fmt2(lower.CL), fmt2(upper.CL))) %>%
      select(Time, Condition, EMM, SE, CI)
    df_to_md(emm, sprintf("Table 4. %s: Estimated Marginal Means", label))

    # Contrasts
    contr <- primary_res[[out_name]]$contrasts_pooled %>%
      mutate(Diff = fmt2(estimate), SE = fmt2(SE),
             CI = sprintf("[%s, %s]", fmt2(ci_lower), fmt2(ci_upper)),
             p = fmt_p(p_value), p_FDR = fmt_p(p_fdr)) %>%
      select(Contrast = contrast, Time, Diff, SE, CI, p, p_FDR)
    df_to_md(contr, sprintf("Table 5. %s: Pairwise Contrasts", label))

    # Effect sizes
    within_es <- primary_res[[out_name]]$within_es %>%
      mutate(d = fmt2(d_mean), CI = sprintf("[%s, %s]", fmt2(d_lower), fmt2(d_upper)),
             Type = "Within") %>%
      select(Type, Condition, Timepoint, d, CI)
    dppc2 <- primary_res[[out_name]]$dppc2 %>%
      mutate(d = fmt2(dppc2_mean), CI = sprintf("[%s, %s]", fmt2(dppc2_lower), fmt2(dppc2_upper)),
             Type = "Between (dppc2)", Condition = Comparison) %>%
      select(Type, Condition, Timepoint, d, CI)
    es_tbl <- bind_rows(within_es, dppc2)
    df_to_md(es_tbl, sprintf("Table 6. %s: Effect Sizes", label))
  }

  # Combined EMM table
  if (!is.null(primary_res$manuscript_coefficients$emm_combined)) {
    emm_all <- primary_res$manuscript_coefficients$emm_combined %>%
      mutate(EMM = fmt2(EMM), SE = fmt2(SE),
             CI = sprintf("[%s, %s]", fmt2(CI_lower), fmt2(CI_upper))) %>%
      select(Outcome, Time, Condition, EMM, SE, CI)
    df_to_md(emm_all, "Table 4d. Combined EMM Table (Supplement)")
  }
}

# ---- Table 7: Non-inferiority ----
if (!is.null(ni_res) && !is.null(ni_res$decision_table)) {
  df_to_md(ni_res$decision_table, "Table 7. Non-Inferiority Testing")
  md_add("*Note.* TOST with 90% CIs. NI margin Δ = 2.0 points.\n")
}

if (!is.null(ni_res) && !is.null(ni_res$forest_plot_data)) {
  fp <- ni_res$forest_plot_data %>%
    select(Population, Row_Label, `Est (Dec-Cen)`, `90% CI`, `95% CI`, Delta, Verdict)
  df_to_md(fp, "Table 7b. Equivalence Forest Plot Data")
}

# ---- Table 8: Clinical subsamples ----
if (!is.null(clinical_res)) {
  for (sub_name in names(clinical_res)) {
    sub <- clinical_res[[sub_name]]
    if (is.null(sub)) next
    for (out_key in setdiff(names(sub), "sub_sizes")) {
      contr <- sub[[out_key]]$contrasts_pooled
      if (is.null(contr)) next
      tbl <- contr %>%
        mutate(Diff = fmt2(estimate), SE = fmt2(SE),
               CI = sprintf("[%s, %s]", fmt2(ci_lower), fmt2(ci_upper)),
               p = fmt_p(p_value), p_FDR = fmt_p(p_fdr)) %>%
        select(Contrast = contrast, Time, Diff, SE, CI, p, p_FDR)
      df_to_md(tbl, sprintf("Table 8. %s / %s: Pairwise Contrasts", sub_name, out_key))
    }
  }
}

# ---- Table 9: Sensitivity ----
if (!is.null(sens_res)) {
  # CC vs MI comparison
  if (!is.null(sens_res$complete_case)) {
    comp_rows <- list()
    for (out_name in names(sens_res$complete_case)) {
      cc <- sens_res$complete_case[[out_name]]
      if (is.null(cc) || is.null(primary_res[[out_name]])) next
      cc_emm <- cc$emm %>% select(Time, Condition, cc = emmean)
      imp_emm <- primary_res[[out_name]]$emm_pooled %>% select(Time, Condition, mi = emmean)
      comp <- cc_emm %>% left_join(imp_emm, by = c("Time", "Condition")) %>%
        mutate(Outcome = out_name, CC = fmt2(cc), MI = fmt2(mi), Diff = fmt2(mi - cc)) %>%
        select(Outcome, Time, Condition, CC, MI, Diff)
      comp_rows[[out_name]] <- comp
    }
    if (length(comp_rows) > 0) df_to_md(bind_rows(comp_rows), "Table 9a. CC vs MI EMMs")
  }

  # Spillover prevalence
  if (!is.null(sens_res$spillover$prevalence)) {
    spill_by <- sens_res$spillover$prevalence$by_arm %>%
      mutate(cell = sprintf("%d (%.1f%%)", n, pct)) %>%
      select(Condition, Spillover_Label, cell) %>%
      pivot_wider(names_from = Condition, values_from = cell, values_fill = "0 (0.0%)")
    df_to_md(spill_by, "Table 9c. Spillover Prevalence by Condition")

    any_s <- sens_res$spillover$prevalence$any_spillover
    df_to_md(any_s, "Any Spillover by Arm")
  }

  # Dose-response direction
  if (!is.null(sens_res$spillover$dose_response_direction)) {
    dr_d <- sens_res$spillover$dose_response_direction %>%
      mutate(Estimate = fmt2(Estimate), SE = fmt2(SE), p = fmt_p(p_value)) %>%
      select(Outcome, Term, Estimate, SE, p, Direction, Significance)
    df_to_md(dr_d, "Table 9d. Spillover Dose-Response Direction")
  }

  # Bias analysis
  if (!is.null(sens_res$spillover$bias_analysis)) {
    ba <- sens_res$spillover$bias_analysis %>%
      mutate(`Obs dppc2` = fmt2(Observed_dppc2), `Adj dppc2` = fmt2(Adjusted_dppc2),
             Factor = fmt2(Adjustment_factor)) %>%
      select(Outcome, Comparison, Scenario, `Obs dppc2`, `Adj dppc2`, Factor)
    df_to_md(ba, "Table 9e. Spillover Quantitative Bias Analysis")
  }

  # Clinical spillover dose-response
  if (!is.null(sens_res$spillover_clinical$dose_response_direction) &&
      nrow(sens_res$spillover_clinical$dose_response_direction) > 0) {
    dr_clin_md <- sens_res$spillover_clinical$dose_response_direction %>%
      mutate(Estimate = fmt2(Estimate), SE = fmt2(SE), p = fmt_p(p_value)) %>%
      select(Outcome, Term, Estimate, SE, p, Direction, Significance)
    df_to_md(dr_clin_md, "Table 9f. Clinical Subsample: Spillover Dose-Response Direction")
  }

  # Clinical spillover bias analysis
  if (!is.null(sens_res$spillover_clinical$bias_analysis) &&
      nrow(sens_res$spillover_clinical$bias_analysis) > 0) {
    ba_clin <- sens_res$spillover_clinical$bias_analysis %>%
      mutate(`Obs dppc2` = fmt2(Observed_dppc2), `Adj dppc2` = fmt2(Adjusted_dppc2),
             Factor = fmt2(Adjustment_factor)) %>%
      select(Outcome, Comparison, Scenario, `Obs dppc2`, `Adj dppc2`, Factor)
    df_to_md(ba_clin, "Table 9g. Clinical Subsample: Spillover Bias Analysis")
  }

  # Clinical sensitivity comparison
  if (!is.null(sens_res$additional_clinical$comparison_table) &&
      nrow(sens_res$additional_clinical$comparison_table) > 0) {
    clin_comp_md <- sens_res$additional_clinical$comparison_table %>%
      mutate(Estimate = fmt2(Estimate), SE = fmt2(SE), p = fmt_p(p))
    df_to_md(clin_comp_md, "Table 9h. Clinical Sensitivity Comparison (Time x Condition Interactions)")
  }

  # Clinical random slopes
  rs_clin_md_rows <- list()
  if (!is.null(sens_res$additional_clinical)) {
    for (key in grep("^random_slopes_", names(sens_res$additional_clinical), value = TRUE)) {
      rs <- sens_res$additional_clinical[[key]]
      if (!is.null(rs) && !is.null(rs$aic_ri)) {
        out_name <- gsub("random_slopes_", "", key)
        rs_clin_md_rows[[key]] <- tibble(
          Outcome = out_name, Subsample = rs$label,
          AIC_RI = fmt2(rs$aic_ri), BIC_RI = fmt2(rs$bic_ri),
          AIC_RS = fmt2(rs$aic_rs), BIC_RS = fmt2(rs$bic_rs),
          Singular = ifelse(rs$singular, "Yes", "No")
        )
      }
    }
    if (length(rs_clin_md_rows) > 0) {
      df_to_md(bind_rows(rs_clin_md_rows), "Table 9i. Clinical Random Slopes vs Random Intercepts")
    }
  }
}

# ---- Table 10: Implementation ----
if (!is.null(impl_res)) {
  if (!is.null(impl_res$retention))
    df_to_md(impl_res$retention, "Table 10a. Retention by Condition")
  if (!is.null(impl_res$retention_by_outcome))
    df_to_md(impl_res$retention_by_outcome, "Table 10b. Data Availability by Outcome × Condition × Timepoint")
  if (!is.null(impl_res$consort_manuscript))
    df_to_md(impl_res$consort_manuscript, "Table 10c. CONSORT Attrition")
  if (!is.null(impl_res$consort_overall))
    df_to_md(impl_res$consort_overall, "Table 10. Overall Attrition by Timepoint")
}

# ---- Table 11: Cost-effectiveness ----
if (!is.null(ce_res)) {
  if (!is.null(ce_res$cost_history)) {
    ch <- ce_res$cost_history %>%
      mutate(Users = format(users, big.mark = ","),
             Cost_per_student = sprintf("$%.2f", cost_per_student)) %>%
      select(Phase = phase, Period = period, Users, Cost_per_student)
    df_to_md(ch, "Table 11a. Historical Cost Trajectory")
  }
  if (!is.null(ce_res$ecr_table)) df_to_md(ce_res$ecr_table, "Table 11b. Enhanced Cost Ratios")
  if (!is.null(ce_res$nnt_table)) df_to_md(ce_res$nnt_table, "Table 11c. Number Needed to Treat")
  if (!is.null(ce_res$icer_table)) df_to_md(ce_res$icer_table, "Table 11d. ICERs")
  if (!is.null(ce_res$scenario_icer_table)) df_to_md(ce_res$scenario_icer_table, "Table 11e. ICER Sensitivity")
  if (!is.null(ce_res$structural_table)) df_to_md(ce_res$structural_table, "Table 11f. Structural Sensitivity")
}

# Write markdown
writeLines(md_lines, md_path)
cat(sprintf("Markdown tables exported to: %s\n", md_path))

# =============================================================================
# Write final Word document
# =============================================================================
out_path <- file.path(DIR_OUTPUT, "Shamiri_FID_RCT_Tables.docx")
print(doc, target = out_path)

cat(sprintf("\n=== Tables exported to: %s ===\n", out_path))
cat(sprintf("=== Markdown also at: %s ===\n", md_path))
cat("=== Step 10 Complete ===\n")
