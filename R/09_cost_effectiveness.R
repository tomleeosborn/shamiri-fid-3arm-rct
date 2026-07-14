# =============================================================================
# 09_cost_effectiveness.R — Shamiri FID 3-Arm RCT: Step 9 Cost & CEA
# =============================================================================
# Depends on: 03_imputation.R → completed_datasets.rds
# Note: Costs are entered manually below (from micro-costing exercise).
#       Update the COSTS section before running.
#
# DESIGN NOTE:
#   This CEA compares Centralized vs Decentralized delivery ONLY.
#   TAU is excluded because it has zero programmatic cost — the relevant
#   decision question is not "should we intervene?" (answered by Tables 3–6)
#   but "which delivery model gives better value for money?"
#   Clinical effectiveness vs TAU is established in 05_primary_analyses.R.
#
# EVIDENCE SOURCES:
#   - Actual 2023 micro-costing data from Shamiri FID trial
#   - Haller et al. (2023). BMC Health Services Research: Shamiri Digital
#     cost = $15.17/student, d = 0.35–0.45
#   - WHO-CHOICE thresholds: 1× and 3× GDP per capita
#   - Kenya GDP per capita ~$2,100; health expenditure ~$90 (World Bank 2023)
#   - Stigler et al. (2022). Lancet Psychiatry meta-analysis: school-based
#     MH in LMICs, g = 0.24
#   - Patel et al. (2016). Lancet: depression treatment in SSA, $858/DALY
#   - PHQ MCID ≈ 3.7 points (Löwe et al., 2022)
#   - GAD-7 MCID ≈ 3.3 points (Toussaint et al., 2020)
#   - Shamiri BDM WTP exercise (Jul 2024): Ksh 4,500 mean bid (n=11 staff)
#   - Enoomatasiani Parent WTP study (BDM auction, n=97 parents):
#       Median = Ksh 2,000; Mean (adj, 10K cap) = Ksh 2,499;
#       Mean (adj, 6K cap) = Ksh 2,162; 88% WTP ≥ Ksh 500
#       Setting: Kajiado County, 85% female, 69% earn <Ksh 10,000/month
# =============================================================================

source(file.path("R", "00_setup.R"))

cat("=== Step 9: Cost & Cost-Effectiveness Analyses (C vs D) ===\n")

# ---- Load imputed data ----
completed <- readRDS(file.path(DIR_OUTPUT, "completed_datasets.rds"))
cat(sprintf("Loaded %d imputed datasets.\n", length(completed)))

# =============================================================================
# 9.1 COST INPUTS & SCENARIOS
# =============================================================================
# Per-student costs in 2023 USD from micro-costing exercise

COSTS <- list(
  Centralized = list(
    total = 11.12,        # USD per student, 2023
    components = list(
      # Clinical costs ($7.97 subtotal)
      recruitment   = 0.08,
      training      = 0.58,
      compensation  = 7.30,
      # Implementation costs ($3.15 subtotal)
      school_signups       = 0.10,
      mobilizing_teachers  = 0.05,
      student_signups      = 0.16,
      student_attends      = 2.84
    )
  ),
  Decentralized = list(
    total = 12.46,        # USD per student, 2023
    components = list(
      # Clinical costs ($12.01 subtotal)
      recruitment   = 0.28,
      training      = 2.69,
      compensation  = 9.03,
      # Implementation costs ($0.45 subtotal)
      school_signups       = 0.08,
      mobilizing_teachers  = 0.16,
      student_signups      = 0.00,
      student_attends      = 0.21
    )
  )
)

# (Historical cost trajectory lives only in the EXPLORATORY learning-curve
# block below, 9.1c, as that projection's input — not a reported CEA output.)

# ---- Cost scenarios for sensitivity analysis ----
# All scenarios define C and D costs for the C vs D ICER computation

# Two data-grounded cost regimes drive the reported CEA:
#   PRIMARY   — Base case: the 2023 within-trial micro-costing (what the RCT
#               actually cost). This carries the cost-effectiveness claims.
#   SECONDARY — At-scale (2025 observed): real operational per-user costs from
#               Term 2 2025 (Shamiri hubs vs hubs + 6 partners). This is observed
#               data, NOT a projection, and it flips the C-vs-D cost ordering
#               (decentralized becomes cheaper at operating scale).
# Forward-looking extrapolation lives only in the EXPLORATORY learning-curve
# block below (9.1c) — internal, and NOT part of the reported CEA.
COST_SCENARIOS <- list(
  "Base case (2023 RCT)" = list(
    C = 11.12,          # centralized, within-trial micro-costing
    D = 12.46           # decentralized, within-trial micro-costing
  ),
  "At-scale (2025 observed)" = list(
    C = 9.70,           # Shamiri hub-only cost, T2 2025 (16,035 users)
    D = 8.88            # Shamiri + 6 partners cost, T2 2025 (47,947 users)
  )
)

# ---- Clinical benchmarks for interpretation ----
MCID <- list(
  PHQ = 3.7,     # Löwe et al. (2022), average MCID for PHQ-8/9
  GAD = 3.3      # Toussaint et al. (2020), average MCID for GAD-7
)

# Reliable change index thresholds (based on Jacobson & Truax, 1991)
RCI_THRESHOLD <- list(
  PHQ = 5,       # ≥5-point reduction for reliable change
  GAD = 4        # ≥4-point reduction for reliable change
)

# Effect size benchmarks
EFFECT_BENCHMARKS <- list(
  shamiri_previous  = 0.40,   # Haller et al. (2023): d = 0.35–0.45
  school_mh_lmic    = 0.24,   # Stigler et al. (2022): meta-analytic g
  depression_ssa    = 858      # Patel et al. (2016): $/DALY averted, SSA
)

# ---- WTP reference points ----
# A. International thresholds
KSH_PER_USD <- 130             # approximate 2024 exchange rate
KENYA_GDP_PC <- 2100           # World Bank, 2023
KENYA_HEALTH_EXP_PC <- 90     # WHO GHED, ~$80-100

WTP_ANCHORS <- tibble(
  label = c(
    "Program cost floor",
    "Parent WTP (88% threshold, Ksh 500)",
    "Parent WTP (median, Ksh 2,000)",
    "Parent WTP (adj. mean, 6K cap)",
    "Parent WTP (adj. mean, 10K cap)",
    "Kenya per-capita health expenditure",
    "Shamiri staff WTP (BDM mean, Ksh 4,500)",
    "1× Kenya GDP per capita",
    "3× Kenya GDP per capita (WHO-CHOICE)"
  ),
  value_ksh = c(
    NA_real_,
    500,
    2000,
    2162,
    2499,
    KENYA_HEALTH_EXP_PC * KSH_PER_USD,
    4500,
    KENYA_GDP_PC * KSH_PER_USD,
    3 * KENYA_GDP_PC * KSH_PER_USD
  ),
  value = c(
    NA_real_,              # set below once costs computed
    500 / KSH_PER_USD,    # ~$3.85 — most conservative, mass-market price
    2000 / KSH_PER_USD,   # ~$15.38 — parent median WTP
    2162 / KSH_PER_USD,   # ~$16.63 — parent mean (conservative trim)
    2499 / KSH_PER_USD,   # ~$19.22 — parent mean (moderate trim)
    KENYA_HEALTH_EXP_PC,
    4500 / KSH_PER_USD,   # ~$34.62 — staff WTP
    KENYA_GDP_PC,
    3 * KENYA_GDP_PC
  ),
  source = c(
    "This trial",
    "Enoomatasiani BDM (n=97 parents)",
    "Enoomatasiani BDM (n=97 parents)",
    "Enoomatasiani BDM (n=97, 6K cap)",
    "Enoomatasiani BDM (n=97, 10K cap)",
    "WHO GHED 2023",
    "Shamiri staff BDM Jul-2024 (n=11)",
    "World Bank 2023",
    "WHO-CHOICE"
  )
)

cat("\nWTP anchors (sorted by value):\n")
print(WTP_ANCHORS %>% arrange(value) %>% select(label, value_ksh, value, source))

# B. Shamiri WTP data from BDM exercises
#
# Source 1: Internal WTP Exercise, July 8 2024 (BDM auction, n = 11 staff)
#   Mean bid  = Ksh 4,500   Median bid = Ksh 4,500   Range = Ksh 500–10,000
#
# Source 2: Enoomatasiani Parent WTP Study (BDM auction, n = 97 parents)
#   Site: Enoomatasiani Mixed Secondary School, Kajiado County, Kenya
#   Participants: 111 registered (97 completed Shamiri auction), 85% female,
#     mean age 38, 69% earning <Ksh 10,000/month (~$77), rural low-income
#   Method: BDM auction with 3 exercises (hypothetical textbook, candy, Shamiri)
#   Results (Shamiri Intervention auction):
#     Actual mean bid:         Ksh 4,509 (~$34.68)
#     Adjusted mean (10K cap): Ksh 2,499 (~$19.22)  [removed 4 extreme bids]
#     Adjusted mean (6K cap):  Ksh 2,162 (~$16.63)
#     Median bid:              Ksh 2,000 (~$15.38)
#     Range:                   Ksh 10 – Ksh 100,000
#     Sticky price points:     Ksh 500 (n=15), 1,000 (n=10), 2,000 (n=10), 5,000 (n=16)
#     88% WTP ≥ Ksh 500 — key affordability/mass-market threshold
#     33% revised bids in round 2 (69% of revisers lowered bids)
#   Focus groups (3 groups, n=10 each):
#     Parents value Shamiri as safe space for teens to open up
#     Key concern: many unable to pay despite bidding high (very low-income setting)
#   All values converted at Ksh 130 = $1 USD (2024 average)

WTP_SHAMIRI_BDM <- tibble(
  label = c(
    # Staff BDM (Jul 2024)
    "Staff WTP (mean, BDM)",
    "Staff WTP (median, BDM)",
    "Staff WTP (low bid, BDM)",
    "Staff WTP (high bid, BDM)",
    # Parent BDM (Enoomatasiani)
    "Parent WTP (mean, actual)",
    "Parent WTP (mean, adj 10K cap)",
    "Parent WTP (mean, adj 6K cap)",
    "Parent WTP (median)",
    "Parent WTP (88% threshold)",
    "Parent WTP (modal cluster: 5K)"
  ),
  value_ksh = c(
    4500, 4500, 500, 10000,
    4509, 2499, 2162, 2000, 500, 5000
  ),
  value = c(
    4500, 4500, 500, 10000,
    4509, 2499, 2162, 2000, 500, 5000
  ) / KSH_PER_USD,
  n = c(
    rep(11, 4),    # staff sample
    rep(97, 6)     # parent sample
  ),
  source = c(
    rep("Staff BDM Jul-2024", 4),
    rep("Enoomatasiani Parent BDM", 6)
  )
)

cat("\nShamiri WTP data (all BDM exercises):\n")
print(WTP_SHAMIRI_BDM %>% select(label, value_ksh, value, n, source))

# Parent WTP demand curve data (from Enoomatasiani report)
# Proportion willing to pay at or above each price point
WTP_DEMAND_CURVE <- tibble(
  price_ksh = c(500, 1000, 2000, 3000, 5000),
  price_usd = c(500, 1000, 2000, 3000, 5000) / KSH_PER_USD,
  pct_wtp   = c(88, 65, 50, 37, 25),    # approx. from demand curve
  n_bidders = c(15, 10, 10, 11, 16)      # frequency at each price point
)

cat("\nParent WTP demand curve (Enoomatasiani, n=97):\n")
print(WTP_DEMAND_CURVE)

# ---- Print cost breakdown ----
cat("\nCost breakdown (Panel A):\n")
for (arm in c("Centralized", "Decentralized")) {
  clinical <- with(COSTS[[arm]]$components,
                   recruitment + training + compensation)
  implementation <- with(COSTS[[arm]]$components,
                         school_signups + mobilizing_teachers + student_signups + student_attends)
  cat(sprintf("  %s: Clinical = $%.2f, Implementation = $%.2f, Total = $%.2f\n",
              arm, clinical, implementation, COSTS[[arm]]$total))
}

cost_C <- COSTS$Centralized$total
cost_D <- COSTS$Decentralized$total
delta_cost <- cost_C - cost_D

cat(sprintf("\nCentralized cost per student: $%.2f\n", cost_C))
cat(sprintf("Decentralized cost per student: $%.2f\n", cost_D))
cat(sprintf("Incremental cost (C − D): $%.2f\n", delta_cost))
cat(sprintf("Interpretation: Centralized is $%.2f %s per student.\n",
            abs(delta_cost), ifelse(delta_cost < 0, "cheaper", "more expensive")))

# Update WTP anchor: program cost floor
WTP_ANCHORS$value[1] <- min(cost_C, cost_D)

cat("\nWTP anchors for CEAC:\n")
print(WTP_ANCHORS)

# ---- Cost scenario summary ----
cat("\nCost scenarios for sensitivity analysis:\n")
for (sc_name in names(COST_SCENARIOS)) {
  sc <- COST_SCENARIOS[[sc_name]]
  cat(sprintf("  %s: C = $%.2f, D = $%.2f, Δ = $%.2f\n",
              sc_name, sc$C, sc$D, sc$C - sc$D))
}

# =============================================================================
# 9.1c EXPLORATORY — Cost learning-curve projection to scale (INTERNAL ONLY)
# =============================================================================
# NOT FOR THE MANUSCRIPT. Strategy / funder-facing extrapolation only, kept in
# this script for now so its inputs stay consistent with the CEA above. This is
# an experience-curve (Wright's law) fit to Shamiri's OWN historical per-user
# cost as delivery volume has grown, projected to a 500k-youth scale target.
#
# Caveats (why this is exploratory, not a reported result):
#   - COST_HISTORY figures are per-period snapshots, not strictly cumulative
#     volume; a formal experience-curve fit would use cumulative users.
#   - It assumes historical cost drivers keep behaving as they have (partner
#     model scales, no new fixed costs). Indicative only.
cat("\n=== 9.1c EXPLORATORY: cost learning-curve projection (INTERNAL, not for manuscript) ===\n")

# Exploratory INPUT ONLY: Shamiri historical per-user cost vs delivery volume.
# These phase snapshots exist solely to fit the learning curve below; they are
# NOT part of the reported CEA (base case + 2025 observed).
COST_HISTORY <- tibble(
  phase  = c("Phase 1", "Phase 2 (RCT)", "Phase 3", "T2 2025 (hubs)", "T2 2025 (hubs+partners)"),
  period = c("May-Dec 2022", "Jan-Jun 2023", "Oct 2023-Aug 2024", "Jan-Oct 2025", "Jan-Oct 2025"),
  users  = c(2269, 19427, 70965, 16035, 47947),
  cost_per_student = c(16.07, 11.12, 7.80, 9.70, 8.88)
)

lc_data <- COST_HISTORY %>% filter(users > 0, cost_per_student > 0)

# Empirical learning rate from a log-log fit (cost multiplier per doubling)
lc_fit   <- lm(log(cost_per_student) ~ log(users), data = lc_data)
lc_slope <- unname(coef(lc_fit)[2])
lc_rate  <- 2^lc_slope                         # e.g. 0.86 => cost is 86% per doubling
cat(sprintf("Empirical experience curve: slope = %.3f  ->  learning rate ~%.0f%% (%.0f%% cost drop per doubling)\n",
            lc_slope, 100 * lc_rate, 100 * (1 - lc_rate)))

# Anchor the projection on the largest observed operating point (Phase 3)
lc_anchor_users <- 70965
lc_anchor_cost  <- 7.80
lc_target_users <- 500000

project_cost <- function(rate, u0, c0, u1) c0 * rate^(log2(u1 / u0))

# Fit-based projection to the 500k target
lc_proj_fit <- exp(predict(lc_fit, newdata = data.frame(users = lc_target_users)))
cat(sprintf("Fit-based projection: $%.2f per user at %s users.\n",
            lc_proj_fit, format(lc_target_users, big.mark = ",")))

# Sensitivity fan across plausible learning rates (anchored at Phase 3)
lc_fan <- tibble(
  learning_rate = c(0.80, 0.85, round(lc_rate, 2), 0.90),
  label         = c("Fast (80%)", "Mid (85%)",
                    sprintf("Empirical (~%.0f%%)", 100 * lc_rate), "Slow (90%)")
) %>%
  mutate(proj_cost_at_500k = project_cost(learning_rate, lc_anchor_users,
                                          lc_anchor_cost, lc_target_users))
cat(sprintf("\nAnchor: $%.2f/user at %s users (Phase 3). Sensitivity fan to %s users:\n",
            lc_anchor_cost, format(lc_anchor_users, big.mark = ","),
            format(lc_target_users, big.mark = ",")))
print(lc_fan)

# Affordability reference (parent willingness-to-pay; KSH_PER_USD from above)
lc_wtp_floor  <- 500  / KSH_PER_USD    # ~$3.85, 88% affordability threshold
lc_wtp_median <- 2000 / KSH_PER_USD    # ~$15.38, parent median WTP
cat(sprintf("\nAffordability: parent 88%% floor ~$%.2f, median WTP ~$%.2f.\n",
            lc_wtp_floor, lc_wtp_median))
cat(sprintf("The $5/user @ 500k aspiration sits ~$%.2f above the 88%% floor and ~$%.2f below median WTP.\n",
            5 - lc_wtp_floor, lc_wtp_median - 5))

# Exploratory plot: observed points + fitted curve extended to the target
tryCatch({
  lc_curve <- tibble(users = exp(seq(log(min(lc_data$users)),
                                     log(lc_target_users), length.out = 120))) %>%
    mutate(cost = exp(predict(lc_fit, newdata = data.frame(users = users))))
  p_lc <- ggplot() +
    geom_line(data = lc_curve, aes(x = users, y = cost),
              color = SHAMIRI_LILAC, linewidth = 1) +
    geom_point(data = lc_data, aes(x = users, y = cost_per_student),
               color = SHAMIRI_NAVY, size = 3) +
    geom_hline(yintercept = 5, linetype = "dashed", color = SHAMIRI_MAGENTA) +
    annotate("text", x = min(lc_data$users), y = 5, label = "$5 target",
             vjust = -0.6, hjust = 0, color = SHAMIRI_MAGENTA,
             family = "Urbanist", size = 4) +
    scale_x_log10(labels = scales::comma) +
    labs(title = "EXPLORATORY: cost learning curve (internal — not for manuscript)",
         subtitle = sprintf("~%.0f%% learning rate; fit projected to %s users",
                            100 * lc_rate, format(lc_target_users, big.mark = ",")),
         x = "Users (log scale)", y = "Cost per user (USD)")
  save_plot("09_EXPLORATORY_learning_curve.png", p_lc,
            width = FIG_WIDTH, height = FIG_HEIGHT)
  cat("Saved 09_EXPLORATORY_learning_curve.png (internal exploratory figure).\n")
}, error = function(e) cat(sprintf("Learning-curve plot skipped: %s\n", conditionMessage(e))))

saveRDS(lc_fan, file.path(DIR_OUTPUT, "09_EXPLORATORY_learning_curve.rds"))
cat("Saved 09_EXPLORATORY_learning_curve.rds (internal exploratory output).\n")

# ---- Clinical benchmarks ----
cat("\nClinical benchmarks:\n")
cat(sprintf("  PHQ MCID: %.1f points (Löwe et al., 2022)\n", MCID$PHQ))
cat(sprintf("  GAD MCID: %.1f points (Toussaint et al., 2020)\n", MCID$GAD))
cat(sprintf("  School-based MH meta-analytic effect: g = %.2f (Stigler et al., 2022)\n",
            EFFECT_BENCHMARKS$school_mh_lmic))
cat(sprintf("  Shamiri previous trial effect: d = %.2f (Haller et al., 2023)\n",
            EFFECT_BENCHMARKS$shamiri_previous))

# Outcomes (PHQ and GAD only — SWEMWBS excluded from CEA)
outcomes <- list(
  PHQ = list(total = "PHQ_total", baseline = "Baseline_PHQ", direction = "lower_better"),
  GAD = list(total = "GAD_total", baseline = "Baseline_GAD", direction = "lower_better")
)

# =============================================================================
# 9.2 Effectiveness-Cost Ratios (ECRs) — Centralized & Decentralized
# =============================================================================
cat("\n=== 9.2 Effectiveness-Cost Ratios ===\n")

ecr_results <- list()
arm_reductions <- list()  # store for later use in ICER/bootstrap

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n--- %s ECRs ---\n", out_name))

  for (tp in c("Endpoint", "1-Month FU")) {
    for (arm in c("Centralized", "Decentralized")) {
      # Mean symptom reduction pooled across imputations
      reductions <- sapply(completed, function(dat) {
        bl <- dat %>% filter(Time == "Baseline", Condition == arm) %>%
          pull(!!sym(out_info$total))
        post <- dat %>% filter(Time == tp, Condition == arm) %>%
          pull(!!sym(out_info$total))
        mean(bl, na.rm = TRUE) - mean(post, na.rm = TRUE)  # positive = improvement
      })

      mean_reduction <- mean(reductions)
      cost <- COSTS[[arm]]$total
      ecr <- mean_reduction / cost

      # MCID comparison
      mcid_val <- MCID[[out_name]]
      mcid_flag <- ifelse(mean_reduction >= mcid_val, "≥ MCID", "< MCID")

      cat(sprintf("  %s at %s: Δ = %.2f points (%s), cost = $%.2f, ECR = %.2f pts/$\n",
                  arm, tp, mean_reduction, mcid_flag, cost, ecr))

      # Store reduction for ICER computation
      arm_reductions[[paste(out_name, arm, tp, sep = "_")]] <- reductions

      ecr_results[[paste(out_name, arm, tp, sep = "_")]] <- tibble(
        Outcome = out_name, Arm = arm, Timepoint = tp,
        Mean_reduction = mean_reduction, Cost = cost, ECR = ecr,
        MCID = mcid_val, Exceeds_MCID = mean_reduction >= mcid_val
      )
    }
  }
}

ecr_table <- bind_rows(ecr_results)
cat("\nECR summary:\n")
print(ecr_table)

# =============================================================================
# 9.3 Clinical Improvement Rates and NNT — C and D only
# =============================================================================
cat("\n=== 9.3 Clinical Improvement Rates & NNT ===\n")

improvement_defs <- list(
  Standard   = list(reduction_pct = 0.50, max_final = 9),
  RCSC       = list(reduction_abs = 5,    max_final = 9),
  Liberal_25 = list(reduction_pct = 0.25, max_final = 9)
)

nnt_results <- list()

for (out_name in names(outcomes)) {
  total_var <- outcomes[[out_name]]$total

  for (def_name in names(improvement_defs)) {
    def <- improvement_defs[[def_name]]

    for (tp in c("Endpoint", "1-Month FU")) {
      rates_by_arm <- list()

      for (arm in c("Centralized", "Decentralized")) {
        rates_per_imp <- sapply(completed, function(dat) {
          bl <- dat %>% filter(Time == "Baseline", Condition == arm)
          elev_ids <- bl$Participant_ID[bl[[total_var]] >= 10 & !is.na(bl[[total_var]])]

          bl_matched <- bl %>% filter(Participant_ID %in% elev_ids) %>%
            arrange(Participant_ID) %>% pull(!!sym(total_var))

          post <- dat %>% filter(Time == tp, Condition == arm,
                                  Participant_ID %in% elev_ids) %>%
            arrange(Participant_ID)
          post_scores <- post[[total_var]]

          common_ids <- intersect(
            bl %>% filter(Participant_ID %in% elev_ids) %>% pull(Participant_ID),
            post$Participant_ID
          )

          if (length(common_ids) < 5) return(NA_real_)

          bl_sub <- bl %>% filter(Participant_ID %in% common_ids) %>%
            arrange(Participant_ID) %>% pull(!!sym(total_var))
          post_sub <- post %>% filter(Participant_ID %in% common_ids) %>%
            arrange(Participant_ID) %>% pull(!!sym(total_var))

          if (!is.null(def$reduction_pct)) {
            improved <- (bl_sub - post_sub) >= (def$reduction_pct * bl_sub) &
              post_sub <= def$max_final
          } else {
            improved <- (bl_sub - post_sub) >= def$reduction_abs &
              post_sub <= def$max_final
          }
          mean(improved, na.rm = TRUE)
        })

        rates_by_arm[[arm]] <- mean(rates_per_imp, na.rm = TRUE)
      }

      rate_C <- rates_by_arm[["Centralized"]]
      rate_D <- rates_by_arm[["Decentralized"]]

      # Absolute NNT per arm
      nnt_C <- if (rate_C > 0) 1 / rate_C else Inf
      nnt_D <- if (rate_D > 0) 1 / rate_D else Inf

      # Incremental NNT: C vs D
      rate_diff_CD <- abs(rate_C - rate_D)
      nnt_incr_CD  <- if (rate_diff_CD > 0) 1 / rate_diff_CD else Inf

      # Cost per improved case
      cost_per_case_C <- nnt_C * cost_C
      cost_per_case_D <- nnt_D * cost_D

      cat(sprintf("\n%s / %s / %s:\n", out_name, def_name, tp))
      cat(sprintf("  Centralized:   rate = %.1f%%, NNT = %.1f, cost/improved = $%.0f\n",
                  100 * rate_C, nnt_C, cost_per_case_C))
      cat(sprintf("  Decentralized: rate = %.1f%%, NNT = %.1f, cost/improved = $%.0f\n",
                  100 * rate_D, nnt_D, cost_per_case_D))
      cat(sprintf("  Incremental NNT (C vs D): %.1f\n", nnt_incr_CD))

      nnt_results[[paste(out_name, def_name, tp, sep = "_")]] <- tibble(
        Outcome = out_name, Definition = def_name, Timepoint = tp,
        Rate_C = rate_C, Rate_D = rate_D,
        NNT_C = nnt_C, NNT_D = nnt_D,
        Cost_per_case_C = cost_per_case_C, Cost_per_case_D = cost_per_case_D,
        NNT_incr_CvD = nnt_incr_CD
      )
    }
  }
}

nnt_table <- bind_rows(nnt_results)

# =============================================================================
# 9.4 ICER — Centralized vs Decentralized
# =============================================================================
cat("\n=== 9.4 Incremental Cost-Effectiveness Ratios (C vs D) ===\n")

icer_results <- list()

# Helper: interpret ICER quadrant
interpret_icer <- function(dc, de) {
  if (abs(de) < 0.001) return("No difference in effectiveness")
  if (dc <= 0 && de > 0) return("Centralized DOMINATES (cheaper + more effective)")
  if (dc > 0 && de <= 0) return("Centralized DOMINATED (costlier + less effective)")
  if (dc <= 0 && de <= 0) return("Decentralized dominates (cheaper + more effective)")
  sprintf("Trade-off: $%.2f per additional symptom point", dc / de)
}

cat(sprintf("\n--- C vs D (ΔCost = $%.2f) ---\n", delta_cost))

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]

  for (tp in c("Endpoint", "1-Month FU")) {
    # Pooled delta effectiveness across imputations
    delta_eff_vals <- sapply(completed, function(dat) {
      bl_C <- mean(dat[[out_info$total]][dat$Condition == "Centralized" & dat$Time == "Baseline"], na.rm = TRUE)
      post_C <- mean(dat[[out_info$total]][dat$Condition == "Centralized" & dat$Time == tp], na.rm = TRUE)
      red_C <- bl_C - post_C

      bl_D <- mean(dat[[out_info$total]][dat$Condition == "Decentralized" & dat$Time == "Baseline"], na.rm = TRUE)
      post_D <- mean(dat[[out_info$total]][dat$Condition == "Decentralized" & dat$Time == tp], na.rm = TRUE)
      red_D <- bl_D - post_D

      red_C - red_D  # positive = Centralized reduces more
    })

    mean_de <- mean(delta_eff_vals)
    icer_val <- if (abs(mean_de) > 0.001) delta_cost / mean_de else NA_real_
    interp <- interpret_icer(delta_cost, mean_de)

    cat(sprintf("  %s at %s: ΔEffect = %.2f pts, ICER = %s\n",
                out_name, tp, mean_de,
                ifelse(is.na(icer_val), "N/A", sprintf("$%.2f", icer_val))))
    cat(sprintf("    → %s\n", interp))

    icer_results[[paste(out_name, tp, sep = "_")]] <- tibble(
      Comparison = "C vs D", Outcome = out_name, Timepoint = tp,
      Delta_cost = delta_cost, Delta_effect = mean_de,
      ICER = icer_val, Interpretation = interp
    )
  }
}

icer_table <- bind_rows(icer_results)
cat("\nICER summary:\n")
print(icer_table)

# ---- ICER across cost scenarios ----
cat("\n=== 9.4b ICER Sensitivity to Cost Scenarios ===\n")

scenario_icer_results <- list()

for (sc_name in names(COST_SCENARIOS)) {
  sc <- COST_SCENARIOS[[sc_name]]

  for (out_name in names(outcomes)) {
    for (tp in c("Endpoint", "1-Month FU")) {
      red_C_key <- paste(out_name, "Centralized", tp, sep = "_")
      red_D_key <- paste(out_name, "Decentralized", tp, sep = "_")

      if (!is.null(arm_reductions[[red_C_key]]) && !is.null(arm_reductions[[red_D_key]])) {
        mean_de <- mean(arm_reductions[[red_C_key]]) - mean(arm_reductions[[red_D_key]])
        dc_sc <- sc$C - sc$D
        icer_sc <- if (abs(mean_de) > 0.001) dc_sc / mean_de else NA_real_

        scenario_icer_results[[paste(sc_name, out_name, tp, sep = "_")]] <- tibble(
          Scenario = sc_name, Outcome = out_name, Timepoint = tp,
          Cost_C = sc$C, Cost_D = sc$D, Delta_cost = dc_sc,
          Delta_effect = mean_de, ICER = icer_sc
        )

        cat(sprintf("  %s | %s at %s: ΔC=$%.2f, ΔE=%.2f, ICER=%s\n",
                    sc_name, out_name, tp, dc_sc, mean_de,
                    ifelse(is.na(icer_sc), "N/A", sprintf("$%.2f", icer_sc))))
      }
    }
  }
}

scenario_icer_table <- bind_rows(scenario_icer_results)
cat("\nScenario ICER summary:\n")
print(scenario_icer_table)

# =============================================================================
# 9.5 Bootstrapped Uncertainty Estimation (C vs D only)
# =============================================================================
cat("\n=== 9.5 Bootstrap (1,000 replicates) ===\n")
cat("This may take several minutes...\n")

set.seed(54021)
N_BOOT <- 1000

boot_results <- list()

for (out_name in names(outcomes)) {
  out_info <- outcomes[[out_name]]
  cat(sprintf("\n--- Bootstrapping %s ---\n", out_name))

  for (tp in c("Endpoint", "1-Month FU")) {
    cat(sprintf("  %s: ", tp))

    # Store per-arm reductions for each bootstrap replicate
    boot_red <- list(Centralized = numeric(N_BOOT),
                     Decentralized = numeric(N_BOOT))

    for (b in seq_len(N_BOOT)) {
      if (b %% 500 == 0) cat(sprintf("%d.. ", b))

      # Pick a random imputation
      m_idx <- sample(length(completed), 1)
      dat <- completed[[m_idx]]

      # Resample participants within each arm (stratified bootstrap)
      resampled <- bind_rows(lapply(c("Centralized", "Decentralized"), function(arm) {
        arm_ids <- unique(dat$Participant_ID[dat$Condition == arm])
        boot_ids <- sample(arm_ids, length(arm_ids), replace = TRUE)
        bind_rows(lapply(seq_along(boot_ids), function(i) {
          dat %>% filter(Participant_ID == boot_ids[i]) %>%
            mutate(boot_id = paste0(arm, "_", i))
        }))
      }))

      # Compute reductions for both active arms
      for (arm in c("Centralized", "Decentralized")) {
        bl_scores <- resampled %>%
          filter(Time == "Baseline", Condition == arm) %>%
          pull(!!sym(out_info$total))
        post_scores <- resampled %>%
          filter(Time == tp, Condition == arm) %>%
          pull(!!sym(out_info$total))

        boot_red[[arm]][b] <- mean(bl_scores, na.rm = TRUE) - mean(post_scores, na.rm = TRUE)
      }
    }
    cat("done\n")

    # Compute ECRs for both arms
    boot_ecr_C <- boot_red$Centralized / cost_C
    boot_ecr_D <- boot_red$Decentralized / cost_D

    # Compute ICER (C vs D only)
    boot_delta_eff <- boot_red$Centralized - boot_red$Decentralized
    boot_icer_CvD <- ifelse(
      abs(boot_delta_eff) > 0.001,
      delta_cost / boot_delta_eff,
      NA_real_
    )

    # 95% CIs (percentile method)
    ci_ecr_C <- quantile(boot_ecr_C, c(0.025, 0.975), na.rm = TRUE)
    ci_ecr_D <- quantile(boot_ecr_D, c(0.025, 0.975), na.rm = TRUE)
    ci_icer_CvD <- quantile(boot_icer_CvD, c(0.025, 0.975), na.rm = TRUE)

    cat(sprintf("    ECR Centralized: %.2f [%.2f, %.2f]\n",
                mean(boot_ecr_C), ci_ecr_C[1], ci_ecr_C[2]))
    cat(sprintf("    ECR Decentralized: %.2f [%.2f, %.2f]\n",
                mean(boot_ecr_D), ci_ecr_D[1], ci_ecr_D[2]))
    cat(sprintf("    ICER C vs D: %.2f [%.2f, %.2f]\n",
                mean(boot_icer_CvD, na.rm = TRUE), ci_icer_CvD[1], ci_icer_CvD[2]))

    boot_results[[paste(out_name, tp, sep = "_")]] <- list(
      reductions = boot_red,
      ecr_C = boot_ecr_C, ecr_D = boot_ecr_D,
      icer_CvD = boot_icer_CvD,
      delta_effect_CvD = boot_delta_eff,
      delta_cost_CvD = delta_cost
    )
  }
}

# =============================================================================
# 9.6 Cost-Effectiveness Plane — C vs D
# =============================================================================
cat("\n=== 9.6 Cost-effectiveness planes (C vs D) ===\n")

ce_plane_data_all <- list()

for (out_name in names(outcomes)) {
  for (tp in c("Endpoint", "1-Month FU")) {
    key <- paste(out_name, tp, sep = "_")
    br  <- boot_results[[key]]

    delta_effects <- br$delta_effect_CvD
    dc_fixed <- br$delta_cost_CvD

    ce_data <- tibble(
      delta_effect = delta_effects,
      delta_cost   = dc_fixed  # fixed across bootstrap (costs not resampled)
    )

    # Quadrant proportions
    n_NE <- sum(delta_effects > 0 & dc_fixed > 0, na.rm = TRUE)
    n_SE <- sum(delta_effects > 0 & dc_fixed <= 0, na.rm = TRUE)
    n_NW <- sum(delta_effects <= 0 & dc_fixed > 0, na.rm = TRUE)
    n_SW <- sum(delta_effects <= 0 & dc_fixed <= 0, na.rm = TRUE)

    cat(sprintf("\n%s at %s — CE Plane quadrants (C vs D):\n", out_name, tp))
    cat(sprintf("  NE (trade-off): %.1f%%\n", 100 * n_NE / N_BOOT))
    cat(sprintf("  SE (C dominates): %.1f%%\n", 100 * n_SE / N_BOOT))
    cat(sprintf("  NW (C dominated): %.1f%%\n", 100 * n_NW / N_BOOT))
    cat(sprintf("  SW (trade-off): %.1f%%\n", 100 * n_SW / N_BOOT))

    p <- ggplot(ce_data, aes(x = delta_effect, y = delta_cost)) +
      geom_point(alpha = 0.15, size = 0.8, color = SHAMIRI_NAVY) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      geom_point(aes(x = mean(delta_effects, na.rm = TRUE), y = dc_fixed),
                 color = SHAMIRI_MAGENTA, size = 3, shape = 18) +
      labs(title = sprintf("CE Plane: %s at %s (C vs D)", out_name, tp),
           subtitle = "Centralized vs Decentralized (1,000 bootstrap replicates)",
           x = "Δ Effect (symptom points: C − D, positive = C better)",
           y = "Δ Cost (USD: C − D)") +
      annotate("text", x = Inf, y = Inf, label = "NE\n(trade-off)",
               hjust = 1.1, vjust = 1.1, size = 3, color = "grey50") +
      annotate("text", x = Inf, y = -Inf, label = "SE\n(C dom.)",
               hjust = 1.1, vjust = -0.1, size = 3, color = "grey50") +
      annotate("text", x = -Inf, y = Inf, label = "NW\n(C dom'd)",
               hjust = -0.1, vjust = 1.1, size = 3, color = "grey50") +
      annotate("text", x = -Inf, y = -Inf, label = "SW\n(trade-off)",
               hjust = -0.1, vjust = -0.1, size = 3, color = "grey50")

    save_plot(sprintf("09_ce_plane_%s_%s_CvD.png", out_name, tp), p)

    ce_plane_data_all[[paste(out_name, tp, sep = "_")]] <- list(
      ce_data = ce_data,
      quadrants = tibble(NE = n_NE, SE = n_SE, NW = n_NW, SW = n_SW) / N_BOOT
    )
  }
}
cat("CE planes saved.\n")

# =============================================================================
# 9.7 Cost-Effectiveness Acceptability Curve — C vs D
# =============================================================================
cat("\n=== 9.7 CEAC (C vs D) ===\n")

# WTP range
wtp_seq <- seq(0, 7000, by = 10)

# Combine key WTP anchors for plotting
all_anchors <- WTP_ANCHORS %>%
  filter(!is.na(value)) %>%
  select(label, value, source) %>%
  bind_rows(
    WTP_SHAMIRI_BDM %>%
      filter(label %in% c("Parent WTP (median)",
                           "Parent WTP (mean, adj 6K cap)",
                           "Staff WTP (mean, BDM)")) %>%
      select(label, value, source)
  ) %>%
  distinct(value, .keep_all = TRUE)

for (out_name in names(outcomes)) {
  for (tp in c("Endpoint", "1-Month FU")) {
    key <- paste(out_name, tp, sep = "_")
    br  <- boot_results[[key]]

    eff_C <- br$reductions$Centralized
    eff_D <- br$reductions$Decentralized

    prob_C_opt <- prob_D_opt <- numeric(length(wtp_seq))

    for (w_idx in seq_along(wtp_seq)) {
      lambda <- wtp_seq[w_idx]
      # Net monetary benefit: NMB = λ × effect - cost
      nmb_C <- eff_C * lambda - cost_C
      nmb_D <- eff_D * lambda - cost_D

      prob_C_opt[w_idx] <- mean(nmb_C > nmb_D, na.rm = TRUE)
      prob_D_opt[w_idx] <- mean(nmb_D > nmb_C, na.rm = TRUE)
    }

    ceac_data <- bind_rows(
      tibble(WTP = wtp_seq, Probability = prob_C_opt, Arm = "Centralized"),
      tibble(WTP = wtp_seq, Probability = prob_D_opt, Arm = "Decentralized")
    )

    p <- ggplot(ceac_data, aes(x = WTP, y = Probability, color = Arm)) +
      geom_line(linewidth = 0.8) +
      scale_color_manual(values = c("Centralized" = SHAMIRI_NAVY,
                                     "Decentralized" = SHAMIRI_LILAC)) +
      scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
      geom_hline(yintercept = 0.5, linetype = "dotted", color = "grey60") +
      labs(title = sprintf("CEAC: %s at %s (C vs D)", out_name, tp),
           subtitle = "Probability of being most cost-effective by WTP threshold",
           x = "Willingness to Pay (USD per symptom point reduced)",
           y = "Probability Cost-Effective",
           color = "Arm")

    if (nrow(all_anchors) > 0) {
      p <- p +
        geom_vline(data = all_anchors, aes(xintercept = value),
                   linetype = "dashed", color = "grey40", linewidth = 0.3) +
        geom_text(data = all_anchors,
                  aes(x = value, y = 0.02, label = label),
                  angle = 90, hjust = 0, vjust = -0.5,
                  size = 2.2, color = "grey40", family = "Urbanist",
                  inherit.aes = FALSE)
    }

    # Detect crossover WTP (where one arm becomes >50% likely optimal)
    cross_C_idx <- which(prob_C_opt > 0.5)
    cross_D_idx <- which(prob_D_opt > 0.5)
    if (length(cross_C_idx) > 0) {
      cat(sprintf("  %s at %s: Centralized >50%% CE at WTP ≥ $%.0f/point\n",
                  out_name, tp, wtp_seq[min(cross_C_idx)]))
    }
    if (length(cross_D_idx) > 0) {
      cat(sprintf("  %s at %s: Decentralized >50%% CE at WTP ≥ $%.0f/point\n",
                  out_name, tp, wtp_seq[min(cross_D_idx)]))
    }

    save_plot(sprintf("09_ceac_CvD_%s_%s.png", out_name, tp), p,
              width = FIG_WIDTH_WIDE, height = FIG_HEIGHT_WIDE)
  }
}
cat("CEACs saved.\n")

# =============================================================================
# 9.8 Tornado Diagram (One-Way Sensitivity on Cost Inputs)
# =============================================================================
cat("\n=== 9.8 Tornado diagram ===\n")

# Standard sensitivity range: ±25% (Drummond et al., 2015; WHO-CHOICE guidelines)
variation <- 0.25

# Use PHQ at Endpoint as reference outcome for C vs D comparison
ref_outcome <- "PHQ"
ref_tp <- "Endpoint"

# Compute base-case delta_effect (C - D reductions, pooled across imputations)
base_delta_eff <- mean(sapply(completed, function(dat) {
  bl_C <- mean(dat$PHQ_total[dat$Condition == "Centralized" & dat$Time == "Baseline"], na.rm = TRUE)
  post_C <- mean(dat$PHQ_total[dat$Condition == "Centralized" & dat$Time == ref_tp], na.rm = TRUE)
  bl_D <- mean(dat$PHQ_total[dat$Condition == "Decentralized" & dat$Time == "Baseline"], na.rm = TRUE)
  post_D <- mean(dat$PHQ_total[dat$Condition == "Decentralized" & dat$Time == ref_tp], na.rm = TRUE)
  (bl_C - post_C) - (bl_D - post_D)
}))

base_icer <- if (abs(base_delta_eff) > 0.001) delta_cost / base_delta_eff else NA_real_

# ---- 9.8a One-way sensitivity: cost components ----
tornado_rows <- list()
comp_names <- names(COSTS$Centralized$components)

for (comp_name in comp_names) {
  comp_C <- COSTS$Centralized$components[[comp_name]]
  comp_D <- COSTS$Decentralized$components[[comp_name]]

  if (is.na(comp_C) || is.na(comp_D)) next

  # Low scenario: reduce component by 25%
  cost_C_low <- cost_C - variation * comp_C
  cost_D_low <- cost_D - variation * comp_D
  icer_low <- if (abs(base_delta_eff) > 0.001) (cost_C_low - cost_D_low) / base_delta_eff else NA_real_

  # High scenario: increase component by 25%
  cost_C_high <- cost_C + variation * comp_C
  cost_D_high <- cost_D + variation * comp_D
  icer_high <- if (abs(base_delta_eff) > 0.001) (cost_C_high - cost_D_high) / base_delta_eff else NA_real_

  tornado_rows[[comp_name]] <- tibble(
    Component = comp_name,
    ICER_low  = icer_low,
    ICER_high = icer_high,
    ICER_base = base_icer,
    Range     = abs(icer_high - icer_low)
  )
}

tornado_data <- bind_rows(tornado_rows) %>%
  arrange(desc(Range)) %>%
  mutate(Component = factor(Component, levels = Component))

cat("Tornado diagram data (±25%):\n")
print(tornado_data)

if (nrow(tornado_data) > 0 && !is.na(base_icer)) {
  p_tornado <- ggplot(tornado_data) +
    geom_segment(aes(x = ICER_low, xend = ICER_high,
                     y = Component, yend = Component),
                 linewidth = 6, color = SHAMIRI_LILAC, alpha = 0.7) +
    geom_vline(xintercept = base_icer, linetype = "dashed",
               color = SHAMIRI_NAVY, linewidth = 0.5) +
    geom_point(aes(x = ICER_low, y = Component), color = SHAMIRI_NAVY, size = 2) +
    geom_point(aes(x = ICER_high, y = Component), color = SHAMIRI_MAGENTA, size = 2) +
    labs(title = "One-Way Sensitivity Analysis: ICER (C vs D)",
         subtitle = sprintf("PHQ at %s — each cost component varied ±%.0f%%",
                            ref_tp, 100 * variation),
         x = "ICER ($ per additional symptom point)",
         y = NULL) +
    annotate("text", x = -Inf, y = Inf, label = sprintf("● Low (−%0.f%%)", 100*variation),
             hjust = -0.1, vjust = 1.5, size = 3, color = SHAMIRI_NAVY, family = "Urbanist") +
    annotate("text", x = Inf, y = Inf, label = sprintf("● High (+%0.f%%)", 100*variation),
             hjust = 1.1, vjust = 1.5, size = 3, color = SHAMIRI_MAGENTA, family = "Urbanist")

  save_plot("09_tornado_icer.png", p_tornado)
  cat("Tornado diagram saved.\n")
}

# ---- 9.8b Multi-way sensitivity: structural scenarios ----
cat("\n=== 9.8b Structural sensitivity analysis ===\n")

structural_scenarios <- list(
  "Base case" = list(
    cost_C = cost_C, cost_D = cost_D,
    eff_multiplier = 1.0,
    description = "2023 RCT costs, observed effects"
  ),
  "At-scale 2025 (observed), same effect" = list(
    cost_C = COST_SCENARIOS[["At-scale (2025 observed)"]]$C,
    cost_D = COST_SCENARIOS[["At-scale (2025 observed)"]]$D,
    eff_multiplier = 1.0,
    description = "2025 hub vs hub+partner costs (16,035 vs 47,947 users)"
  ),
  "At-scale 2025, 25% effect decay" = list(
    cost_C = COST_SCENARIOS[["At-scale (2025 observed)"]]$C,
    cost_D = COST_SCENARIOS[["At-scale (2025 observed)"]]$D,
    eff_multiplier = 0.75,
    description = "At-scale costs with reduced fidelity (stress test)"
  ),
  "3% annual discount (3yr horizon)" = list(
    cost_C = cost_C * (1 + 0.03)^3,
    cost_D = cost_D * (1 + 0.03)^3,
    eff_multiplier = 1 / (1 + 0.03)^3,
    description = "3% discount rate over 3 years (WHO-CHOICE)"
  )
)

structural_results <- list()

for (sc_name in names(structural_scenarios)) {
  sc <- structural_scenarios[[sc_name]]
  sc_dc <- sc$cost_C - sc$cost_D
  sc_de <- base_delta_eff * sc$eff_multiplier
  sc_icer <- if (abs(sc_de) > 0.001) sc_dc / sc_de else NA_real_

  structural_results[[sc_name]] <- tibble(
    Scenario = sc_name,
    Cost_C = sc$cost_C, Cost_D = sc$cost_D,
    Delta_cost = sc_dc,
    Delta_effect = sc_de,
    ICER = sc_icer,
    Description = sc$description
  )

  cat(sprintf("  %s: ΔC=$%.2f, ΔE=%.2f, ICER=%s\n",
              sc_name, sc_dc, sc_de,
              ifelse(is.na(sc_icer), "N/A", sprintf("$%.2f", sc_icer))))
}

structural_table <- bind_rows(structural_results)
cat("\nStructural sensitivity summary:\n")
print(structural_table)

# =============================================================================
# 9.9 Summary Interpretation Panel
# =============================================================================
cat("\n=== 9.9 Summary Interpretation ===\n")

cat("\n--- Key benchmarks ---\n")
cat(sprintf("  Kenya GDP per capita: $%s (World Bank 2023)\n", format(KENYA_GDP_PC, big.mark = ",")))
cat(sprintf("  Kenya health expenditure per capita: $%.0f (WHO GHED)\n", KENYA_HEALTH_EXP_PC))
cat(sprintf("  PHQ MCID: %.1f points; GAD MCID: %.1f points\n", MCID$PHQ, MCID$GAD))
cat(sprintf("  School-based MH meta-analytic effect: g = %.2f (Stigler et al., 2022)\n",
            EFFECT_BENCHMARKS$school_mh_lmic))
cat(sprintf("  Shamiri previous trial: $%.2f/student, d = %.2f (Haller et al., 2023)\n",
            15.17, EFFECT_BENCHMARKS$shamiri_previous))
cat(sprintf("  Depression treatment SSA benchmark: $%s/DALY averted (Patel et al., 2016)\n",
            format(EFFECT_BENCHMARKS$depression_ssa, big.mark = ",")))

cat("\n--- Cost per student comparison ---\n")
cat(sprintf("  Centralized: $%.2f (%.0f%% of Shamiri Digital benchmark)\n",
            cost_C, 100 * cost_C / 15.17))
cat(sprintf("  Decentralized: $%.2f (%.0f%% of Shamiri Digital benchmark)\n",
            cost_D, 100 * cost_D / 15.17))
cat(sprintf("  Centralized is $%.2f cheaper at the RCT stage.\n", abs(delta_cost)))
cat(sprintf("  Both arms are well below the Haller et al. (2023) benchmark of $15.17/student.\n"))

cat("\n--- Cost regimes (reported CEA) ---\n")
cat(sprintf("  Base case (2023 RCT):     C $%.2f / D $%.2f per student\n", 11.12, 12.46))
cat(sprintf("  At-scale (2025 observed): C $%.2f / D $%.2f per student\n", 9.70, 8.88))
cat("  (Forward learning-curve projection is exploratory/internal only — see 9.1c.)\n")

cat("\n--- Parent willingness-to-pay (Enoomatasiani BDM study, n=97) ---\n")
cat(sprintf("  Median parent WTP: Ksh 2,000 (~$%.2f)\n", 2000 / KSH_PER_USD))
cat(sprintf("  Adjusted mean WTP (6K cap): Ksh 2,162 (~$%.2f)\n", 2162 / KSH_PER_USD))
cat(sprintf("  Adjusted mean WTP (10K cap): Ksh 2,499 (~$%.2f)\n", 2499 / KSH_PER_USD))
cat(sprintf("  88%% willing to pay ≥ Ksh 500 (~$%.2f)\n", 500 / KSH_PER_USD))
cat(sprintf("  Parent median WTP ($%.2f) exceeds program cost at scale ($%.2f, 2025 observed)\n",
            2000 / KSH_PER_USD, 8.88))
cat(sprintf("  → WTP-to-cost ratio: %.1f:1 (median WTP / 2025 at-scale cost)\n",
            (2000 / KSH_PER_USD) / 8.88))
cat("  Note: 69% earn <Ksh 10,000/month — WTP may overstate ability to pay.\n")
cat("  Focus groups: Parents value safe space for teens; many requested financial support.\n")

cat("\n--- Scalability argument ---\n")
cat(sprintf("  RCT: Decentralized implementation costs: $%.2f (vs $%.2f Centralized)\n",
            0.45, 3.15))
cat(sprintf("  That's a %.0f%% reduction in implementation costs at the RCT stage.\n",
            100 * (1 - 0.45 / 3.15)))
cat("  At scale (T2 2025): Partner-based decentralized model reaches 47,947 users\n")
cat("  at $8.88/student — empirical proof that task-shifting sustains low per-unit costs.\n")
cat("  The cost gap REVERSES at scale: Decentralized becomes cheaper when\n")
cat("  partner organizations share the delivery infrastructure.\n")
cat("  Parent WTP median ($15.38) comfortably above all observed per-student costs,\n")
cat("  suggesting a viable co-payment model even in low-income rural settings.\n")

# =============================================================================
# Save all results
# =============================================================================
cat("\n=== Saving Step 9 outputs ===\n")

saveRDS(list(
  # Cost inputs
  costs              = COSTS,
  cost_history       = COST_HISTORY,
  cost_scenarios     = COST_SCENARIOS,
  clinical_benchmarks = list(MCID = MCID, RCI = RCI_THRESHOLD,
                              effect_benchmarks = EFFECT_BENCHMARKS),
  # Main results
  ecr_table          = ecr_table,
  nnt_table          = nnt_table,
  icer_table         = icer_table,
  scenario_icer_table = scenario_icer_table,
  # Sensitivity
  tornado_data       = tornado_data,
  structural_table   = structural_table,
  # Uncertainty
  boot_results       = boot_results,
  ce_plane_data      = ce_plane_data_all,
  # WTP
  wtp_anchors        = WTP_ANCHORS,
  wtp_shamiri_bdm    = WTP_SHAMIRI_BDM,
  wtp_demand_curve   = WTP_DEMAND_CURVE,
  # Metadata
  n_boot             = N_BOOT
), file.path(DIR_OUTPUT, "step9_cea_results.rds"))

cat("Step 9 results saved to step9_cea_results.rds\n")
cat("\n=== Step 9 Complete ===\n")
