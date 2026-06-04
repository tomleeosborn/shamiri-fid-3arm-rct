# =============================================================================
# 00_setup.R — Shamiri FID 3-Arm RCT: Global Setup
# =============================================================================
# This script is sourced by all subsequent analysis scripts.
# It loads packages, sets paths, defines constants, and creates the ggplot theme.
# =============================================================================

# ---- Clear environment ----
rm(list = ls())

# ---- Reproducibility ----
set.seed(54021)

# ---- Packages ----
suppressPackageStartupMessages({
  # Data wrangling
  library(readr)
  library(dplyr)
  library(tidyr)
  library(forcats)
  library(stringr)
  library(purrr)

  # Imputation
  library(mice)
  library(miceadds)
  library(broom.mixed)


  # Mixed models
  library(lme4)
  library(lmerTest)
  library(emmeans)
  # Required by mice::pool() to tidy lmerModLmerTest fits — without this
  # pool() errors with "No `tidy()` method for objects of class
  # <lmerModLmerTest>". Install once via install.packages("broom.mixed").
  library(broom.mixed)

  # Effect sizes & diagnostics
  library(effectsize)
  library(performance)

  # Psychometrics
  library(psych)

  # Visualization
  library(ggplot2)
  library(showtext)
  library(sysfonts)
  library(scales)
  library(patchwork)

  # Reporting
  library(flextable)
  library(officer)
})

# ---- emmeans options (performance + deterministic behavior) ----
# At n > 3,000 emmeans auto-falls back from Satterthwaite/Kenward-Roger df to
# asymptotic z-based CIs (default pbkrtest.limit = lmerTest.limit = 3000).
# Setting lmer.df = "asymptotic" + disable.pbkrtest = TRUE skips the limit
# probe and the per-call warning, and makes behavior deterministic across
# every emmeans() call in the pipeline. CIs are unchanged at this sample size
# (qt(0.975, df) → qnorm(0.975) as df → ∞). For analyses where Satterthwaite
# df *is* wanted (e.g. small clinical subsamples), call
#   emmeans(fit, ..., lmer.df = "satterthwaite")
# locally to override.
emmeans::emm_options(
  lmer.df          = "asymptotic",
  disable.pbkrtest = TRUE,
  # Generous limits so Satterthwaite is available on demand if requested
  # explicitly without hitting the global cap.
  pbkrtest.limit   = 1e5,
  lmerTest.limit   = 1e5
)

# ---- File paths ----
DIR_ROOT    <- normalizePath(file.path(dirname(
  rstudioapi::getSourceEditorContext()$path), ".."), mustWork = FALSE)

# Fallback if not running in RStudio
if (!dir.exists(DIR_ROOT)) {
  DIR_ROOT <- normalizePath("..", mustWork = FALSE)
}

DIR_DATA    <- DIR_ROOT
DIR_R       <- file.path(DIR_ROOT, "R")
DIR_OUTPUT  <- file.path(DIR_ROOT, "output")
dir.create(DIR_OUTPUT, showWarnings = FALSE, recursive = TRUE)

FILE_RAW    <- file.path(DIR_DATA, "AnansiTrial2_long.csv")

# ---- Shamiri Visual Identity: Color Constants ----
SHAMIRI_NAVY     <- "#132964"
SHAMIRI_LILAC    <- "#9A8EE6"
SHAMIRI_OFFWHITE <- "#FAF9FE"
SHAMIRI_MAGENTA  <- "#D91892"

# Never use Electric Lime (#B8E91A) in analytical figures

# ---- Condition color scales ----
CONDITION_LEVELS <- c("TAU", "Centralized", "Decentralized")
CONDITION_COLORS <- c(
  "Centralized"  = SHAMIRI_NAVY,
  "Decentralized" = SHAMIRI_LILAC,
  "TAU"           = SHAMIRI_MAGENTA
)

# Error bar color — use Off White or a neutral grey for contrast against Magenta
ERROR_BAR_COLOR <- "#555555"  # neutral dark grey (since Magenta is now a condition color)

scale_color_shamiri <- scale_color_manual(values = CONDITION_COLORS)
scale_fill_shamiri  <- scale_fill_manual(values = CONDITION_COLORS)

# ---- Typography: Urbanist ----
font_add_google("Urbanist", family = "Urbanist")
showtext_auto()

# ---- Custom ggplot theme ----
theme_shamiri <- function(base_size = 12) {
  theme_minimal(base_size = base_size, base_family = "Urbanist") +
    theme(
      # Text
      plot.title       = element_text(face = "bold", size = rel(1.2),
                                       color = SHAMIRI_NAVY),
      plot.subtitle    = element_text(size = rel(0.9), color = "grey40"),
      axis.title       = element_text(face = "plain", color = SHAMIRI_NAVY),
      axis.text        = element_text(color = "grey30"),
      legend.title     = element_text(face = "bold", color = SHAMIRI_NAVY,
                                       size = rel(0.9)),
      legend.text      = element_text(color = "grey30"),

      # Axes
      axis.line        = element_line(color = SHAMIRI_NAVY, linewidth = 0.3),
      axis.ticks       = element_line(color = SHAMIRI_NAVY, linewidth = 0.2),

      # Grid
      panel.grid.major = element_line(color = "#E5E5E5", linewidth = 0.3),
      panel.grid.minor = element_blank(),

      # Legend
      legend.position  = "bottom",
      legend.direction = "horizontal",

      # Panel
      panel.background  = element_rect(fill = "white", color = NA),
      plot.background   = element_rect(fill = "white", color = NA),
      strip.background  = element_rect(fill = SHAMIRI_OFFWHITE, color = NA),
      strip.text        = element_text(face = "bold", color = SHAMIRI_NAVY)
    )
}

# Set as default theme
theme_set(theme_shamiri())

# ---- Export settings ----
FIG_DPI    <- 300
FIG_WIDTH  <- 8    # inches (4:3 default)
FIG_HEIGHT <- 6
FIG_WIDTH_WIDE  <- 10  # 16:9 for trajectory plots
FIG_HEIGHT_WIDE <- 5.625

save_plot <- function(filename, plot = last_plot(),
                      width = FIG_WIDTH, height = FIG_HEIGHT,
                      dpi = FIG_DPI) {
  ggsave(
    filename = file.path(DIR_OUTPUT, filename),
    plot     = plot,
    width    = width,
    height   = height,
    dpi      = dpi,
    bg       = "white"
  )
}

# ---- School mapping (constant reference) ----
school_mapping <- tibble::tribble(
  ~School_Name,         ~School_type,    ~School_demographic, ~School_classification, ~School_county,
  "AIC Kyangala Boys",  "County",        "Boys",              "Boarding",             "Makueni",
  "Katoloni",           "Sub-county",    "Mixed",             "Day/boarding",         "Makueni",
  "Kiteta Girls",       "County",        "Girls",             "Boarding",             "Makueni",
  "Masii Boys",         "Extra-county",  "Boys",              "Boarding",             "Makueni",
  "Mumbuni Boys",       "County",        "Boys",              "Boarding",             "Machakos",
  "Mumbuni Girls",      "Extra-county",  "Girls",             "Boarding",             "Machakos",
  "Tawa Mixed",         "Sub-county",    "Mixed",             "Day",                  "Makueni"
)

# ---- Time variable reference ----
TIME_LEVELS <- c("Baseline", "Midpoint", "Endpoint", "1-Month FU")
TIME_WEEKS  <- c(0, 2, 4, 8)

# ---- Helper: pool effect sizes across imputations (Rubin's rules) ----
pool_estimates <- function(estimates, ses) {
  # Rubin's rules for combining point estimates and SEs (legacy interface)
  m       <- length(estimates)
  qbar    <- mean(estimates)
  ubar    <- mean(ses^2)
  b       <- var(estimates)
  total_v <- ubar + (1 + 1/m) * b
  total_se <- sqrt(total_v)
  fmi     <- (b + b/m) / total_v
  list(estimate = qbar, se = total_se, fmi = fmi)
}

# ---- Robust Rubin's-rules pooling with Barnard–Rubin df ----
# Returns a one-row tibble; designed for use inside dplyr::group_modify().
# Inputs:
#   estimates: per-imputation point estimates
#   ses:       per-imputation standard errors (same length as estimates)
#   dfs:       per-imputation residual df (optional). If supplied and finite,
#              uses the Barnard–Rubin (1999) df combination of df_old (the
#              classic large-m limit) with the mean per-imputation df_obs.
#              Otherwise df is set to Inf and CIs use a normal approximation.
#   conf.level: confidence level for CI bounds (default 0.95).
# Output columns:
#   estimate, se, df, lower, upper, t, p, fmi, m
# NA estimates/SEs are dropped before pooling. m < 2 returns NA-filled tibble.
pool_rubin <- function(estimates, ses, dfs = NULL, conf.level = 0.95) {
  valid <- !is.na(estimates) & !is.na(ses)
  estimates <- estimates[valid]
  ses       <- ses[valid]
  if (!is.null(dfs)) dfs <- dfs[valid]

  m <- length(estimates)
  na_row <- tibble::tibble(
    estimate = if (m == 1) estimates[1] else NA_real_,
    se       = if (m == 1) ses[1]       else NA_real_,
    df       = NA_real_,
    lower    = NA_real_, upper = NA_real_,
    t        = NA_real_, p     = NA_real_,
    fmi      = NA_real_, m = m
  )
  if (m < 2) return(na_row)

  qbar <- mean(estimates)
  ubar <- mean(ses^2)
  b    <- stats::var(estimates)
  if (is.na(b)) b <- 0
  total_v <- ubar + (1 + 1/m) * b
  if (!is.finite(total_v) || total_v <= 0) return(na_row)
  total_se <- sqrt(total_v)
  fmi      <- if (total_v > 0) ((1 + 1/m) * b) / total_v else NA_real_

  # Barnard–Rubin combined df (only if per-imputation df values are finite)
  has_df <- !is.null(dfs) && length(dfs) > 0 &&
            all(!is.na(dfs)) && all(is.finite(dfs)) && all(dfs > 0)
  if (has_df) {
    df_obs <- mean(dfs)
    r      <- if (ubar > 0) (1 + 1/m) * b / ubar else 0
    df_old <- if (r > 0) (m - 1) * (1 + 1/r)^2 else Inf
    df     <- if (is.finite(df_old)) 1 / (1/df_old + 1/df_obs) else df_obs
  } else {
    df <- Inf
  }

  crit  <- if (is.finite(df)) stats::qt((1 + conf.level)/2, df) else stats::qnorm((1 + conf.level)/2)
  lower <- qbar - crit * total_se
  upper <- qbar + crit * total_se

  t_stat <- if (total_se > 0) qbar / total_se else NA_real_
  p_val  <- if (is.na(t_stat)) NA_real_
            else if (is.finite(df)) 2 * stats::pt(abs(t_stat), df = df, lower.tail = FALSE)
            else                    2 * stats::pnorm(abs(t_stat), lower.tail = FALSE)

  tibble::tibble(
    estimate = qbar, se = total_se, df = df,
    lower    = lower, upper = upper,
    t        = t_stat, p     = p_val,
    fmi      = fmi, m = m
  )
}

# ---- Log session info ----
cat("=== Shamiri FID 3-Arm RCT: Setup Complete ===\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
cat("R version:", R.version.string, "\n")
