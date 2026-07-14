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

# Fallback if not running in RStudio (FIX TO TR COMMENT: guard on object existence, since
# DIR_ROOT is undefined outside RStudio where getSourceEditorContext() returns NULL)
if (!exists("DIR_ROOT") || !dir.exists(DIR_ROOT)) {
  DIR_ROOT <- normalizePath("..", mustWork = FALSE)
}

DIR_DATA    <- DIR_ROOT
DIR_R       <- file.path(DIR_ROOT, "R")
DIR_OUTPUT  <- file.path(DIR_ROOT, "output")
dir.create(DIR_OUTPUT, showWarnings = FALSE, recursive = TRUE)

FILE_RAW    <- file.path(DIR_DATA, "AnansiTrial2_long.csv")

# ---- Shamiri Visual Identity: Color Constants ----
# Perceptually-uniform palette (FIX TO TR COMMENT): the original magenta/lilac had
# much higher luminance & chroma than navy, which made the corresponding groups
# "jump out" in statistical graphics. These keep the Shamiri hues but equalise
# chroma/luminance against the navy reference (#132964) so no group is visually
# over-weighted. See Zeileis, Hornik & Murrell (2009), Comput Stat Data Anal.
# Original brand colours retained in comments for reference / non-analytical use.
SHAMIRI_NAVY     <- "#132964"   # reference colour (unchanged)
SHAMIRI_LILAC    <- "#9A9EE7"   # was #9A8EE6 — chroma matched to navy
SHAMIRI_OFFWHITE <- "#F9F8FF"   # was #FAF9FE — nudged toward the navy
SHAMIRI_MAGENTA  <- "#E185D3"   # was #D91892 — luminance reduced

# Never use Electric Lime (#B8E91A) from Shamiri brand  in analytical figures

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
# IMPORTANT: pin showtext's rendering resolution to the same dpi we save at
# (FIG_DPI = 300 below). Without this, showtext renders text at its 96-dpi
# default while ggsave lays the figure out at 300 dpi, so every label comes out
# at roughly 96/300 ≈ 1/3 of its intended size — the "fonts are tiny" problem.
showtext_opts(dpi = 300)

# ---- Custom ggplot theme ----
theme_shamiri <- function(base_size = 14) {
  theme_minimal(base_size = base_size, base_family = "Urbanist") +
    theme(
      # Text — explicit ABSOLUTE point sizes so nothing renders below ~12pt.
      # (Relative sizing previously shrank axis/legend text well under 12pt.)
      plot.title       = element_text(face = "bold", size = 17,
                                       color = SHAMIRI_NAVY),
      plot.subtitle    = element_text(size = 13, color = "grey40"),
      axis.title       = element_text(face = "plain", size = 14, color = SHAMIRI_NAVY),
      axis.text        = element_text(size = 12, color = "grey30"),
      legend.title     = element_text(face = "bold", color = SHAMIRI_NAVY,
                                       size = 13),
      legend.text      = element_text(size = 12, color = "grey30"),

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
      strip.text        = element_text(face = "bold", size = 13, color = SHAMIRI_NAVY)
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
# FIX TO TR COMMENT: derive df_obs from the complete-data df internally (obs = FALSE),
# use the minimum supplied df, and warn on heterogeneous dfs (TR review of pool_rubin).
# Returns a one-row tibble; designed for use inside dplyr::group_modify().
# Inputs:
#   estimates: per-imputation point estimates
#   ses:       per-imputation standard errors (same length as estimates)
#   dfs:       per-imputation residual df (optional). Per TR review: these are
#              normally the COMPLETE-data df (df_com = n - k, or Kenward-Roger /
#              Satterthwaite df) as extracted from the fits in 05. The Barnard–
#              Rubin (1999) correction then derives df_obs internally from df_com
#              (obs = FALSE, default). If instead you already supply df_obs, set
#              obs = TRUE. The minimum supplied df is used (most conservative:
#              the smaller the df, the stronger the Barnard–Rubin adjustment,
#              which is monotonic). Otherwise df = Inf and CIs use a normal approx.
#   conf.level: confidence level for CI bounds (default 0.95).
#   obs:       FALSE (default) = supplied dfs are df_com and df_obs is derived;
#              TRUE = supplied dfs are already df_obs (legacy behaviour).
# Output columns:
#   estimate, se, df, lower, upper, t, p, fmi, m
# NA estimates/SEs are dropped before pooling. m < 2 returns NA-filled tibble.
pool_rubin <- function(estimates, ses, dfs = NULL, conf.level = 0.95, obs = FALSE) {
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
  # FIX TO TR COMMENT: use the MINIMUM supplied df (most conservative), warn if the
  # supplied dfs differ, and derive df_obs from the complete-data df (df_com)
  # unless obs = TRUE (in which case the supplied df is treated as df_obs).
  has_df <- !is.null(dfs) && length(dfs) > 0 &&
            all(!is.na(dfs)) && all(is.finite(dfs)) && all(dfs > 0)
  if (has_df) {
    if (length(unique(dfs)) != 1)
      warning("Different dfs given for the different estimates. Minimum df used.")
    df_com <- min(dfs)
    if (!isTRUE(obs)) {
      lambda <- if (total_v > 0) ((1 + 1/m) * b) / total_v else 0
      df_obs <- ((df_com + 1) / (df_com + 3)) * df_com * (1 - lambda)
    } else {
      df_obs <- df_com
    }
    r      <- if (ubar > 0) (1 + 1/m) * b / ubar else 0
    df_old <- if (r > 0) (m - 1) * (1 + 1/r)^2 else Inf
    df     <- if (is.finite(df_old)) (df_old * df_obs) / (df_old + df_obs) else df_old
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
