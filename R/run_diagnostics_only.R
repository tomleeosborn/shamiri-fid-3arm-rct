# Quick diagnostic plot runner — loads saved imp object, generates per-scale plots
# Usage: Source this entire file in RStudio (Ctrl+Shift+S or Source button)

# ---- Detect project root ----
if (requireNamespace("rstudioapi", quietly = TRUE) &&
    rstudioapi::isAvailable() &&
    !is.null(tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) NULL))) {
  proj_root <- normalizePath(file.path(dirname(rstudioapi::getSourceEditorContext()$path), ".."))
} else {
  proj_root <- normalizePath(getwd())
  if (basename(proj_root) == "R") proj_root <- dirname(proj_root)
}

setwd(proj_root)
cat("Project root:", proj_root, "\n")

source(file.path("R", "00_setup.R"))

cat(sprintf("Output directory: %s\n", DIR_OUTPUT))
stopifnot(dir.exists(DIR_OUTPUT))

# ---- Load imp object ----
cat("Loading imp object...\n")
imp <- readRDS(file.path(DIR_OUTPUT, "imp_mice_object.rds"))
cat(sprintf("Loaded mice object: m=%d, maxit=%d\n", imp$m, imp$maxit))

# Check what variables were actually imputed
imputed_varnames <- names(imp$imp)[sapply(imp$imp, function(x) ncol(x) > 0)]
cat(sprintf("Variables with imputed values (%d): %s\n",
            length(imputed_varnames), paste(imputed_varnames, collapse = ", ")))

# ---- Item references ----
phq_items  <- paste0("PHQ_", 1:8)
gad_items  <- paste0("GAD_", 1:7)
swem_items <- paste0("SWEMBS_", 1:7)

# ---- Scale groups ----
scale_groups <- list(
  PHQ     = list(items = phq_items,  label = "PHQ-8",   tag = "phq"),
  GAD     = list(items = gad_items,  label = "GAD-7",   tag = "gad"),
  SWEMWBS = list(items = swem_items, label = "SWEMWBS", tag = "swemwbs")
)

# ---- Helper: safe plot to PNG with error reporting ----
safe_png_plot <- function(fname, width, height, plot_expr) {
  cat(sprintf("  Writing %s ... ", basename(fname)))
  tryCatch({
    png(fname, width = width, height = height, units = "in", res = FIG_DPI)
    result <- tryCatch({
      p <- eval(plot_expr, envir = parent.frame())
      # Lattice/trellis objects must be print()ed inside a device
      if (inherits(p, c("trellis", "lattice"))) print(p) else print(p)
    },
      error = function(e) {
        cat(sprintf("PLOT ERROR: %s\n", e$message))
        NULL
      }
    )
    dev.off()
    if (file.exists(fname) && file.info(fname)$size > 1000) {
      cat(sprintf("OK (%s KB)\n", round(file.info(fname)$size / 1024)))
    } else {
      cat("WRITTEN but file is tiny/empty — plot may have failed\n")
    }
  }, error = function(e) {
    try(dev.off(), silent = TRUE)
    cat(sprintf("DEVICE ERROR: %s\n", e$message))
  })
}

# =============================================================================
# TRACE PLOTS (per scale)
# =============================================================================
cat("\n=== Trace plots ===\n")
for (sg in scale_groups) {
  items_in_imp <- intersect(sg$items, imputed_varnames)
  if (length(items_in_imp) == 0) {
    cat(sprintf("  %s: no imputed items found, skipping\n", sg$label))
    next
  }
  cat(sprintf("  %s: found %d imputed items: %s\n",
              sg$label, length(items_in_imp), paste(items_in_imp, collapse = ", ")))

  n_items <- length(items_in_imp)
  n_cols  <- min(n_items, 4)
  n_rows  <- ceiling(n_items / n_cols)

  fname <- file.path(DIR_OUTPUT, sprintf("03_trace_%s.png", sg$tag))
  # mice::plot.mids uses y= for variable selection
  safe_png_plot(fname, 3 * n_cols, 2.5 * n_rows, bquote(
    plot(imp, y = .(items_in_imp), layout = c(.(n_cols), .(n_rows)))
  ))
}

# =============================================================================
# DENSITY PLOTS (per scale)
# =============================================================================
cat("\n=== Density plots ===\n")
for (sg in scale_groups) {
  n_items <- length(sg$items)
  n_cols  <- min(n_items, 4)
  n_rows  <- ceiling(n_items / n_cols)

  density_formula <- as.formula(paste("~", paste(sg$items, collapse = " + ")))
  cat(sprintf("  %s formula: %s\n", sg$label, deparse(density_formula)))

  fname <- file.path(DIR_OUTPUT, sprintf("03_density_%s.png", sg$tag))
  safe_png_plot(fname, 3 * n_cols, 3 * n_rows, bquote(
    densityplot(imp, .(density_formula),
                layout = c(.(n_cols), .(n_rows)))
  ))
}

# =============================================================================
# STRIP PLOTS (per scale)
# =============================================================================
cat("\n=== Strip plots ===\n")
for (sg in scale_groups) {
  n_items <- length(sg$items)
  n_cols  <- min(n_items, 4)
  n_rows  <- ceiling(n_items / n_cols)

  strip_formula <- as.formula(paste(paste(sg$items, collapse = " + "), "~ .imp"))
  cat(sprintf("  %s formula: %s\n", sg$label, deparse(strip_formula)))

  fname <- file.path(DIR_OUTPUT, sprintf("03_strip_%s.png", sg$tag))
  safe_png_plot(fname, 3 * n_cols, 3 * n_rows, bquote(
    stripplot(imp, .(strip_formula),
              layout = c(.(n_cols), .(n_rows)), jitter = TRUE)
  ))
}

# =============================================================================
# VERIFICATION
# =============================================================================
cat("\n=== Final verification ===\n")
expected <- c(
  "03_trace_phq.png", "03_trace_gad.png", "03_trace_swemwbs.png",
  "03_density_phq.png", "03_density_gad.png", "03_density_swemwbs.png",
  "03_strip_phq.png", "03_strip_gad.png", "03_strip_swemwbs.png"
)
ok_count <- 0
for (f in expected) {
  fpath <- file.path(DIR_OUTPUT, f)
  if (file.exists(fpath) && file.info(fpath)$size > 1000) {
    cat(sprintf("  OK      %s (%s KB)\n", f, round(file.info(fpath)$size / 1024)))
    ok_count <- ok_count + 1
  } else if (file.exists(fpath)) {
    cat(sprintf("  EMPTY   %s (%s bytes)\n", f, file.info(fpath)$size))
  } else {
    cat(sprintf("  MISSING %s\n", f))
  }
}
cat(sprintf("\n%d / %d plots generated successfully.\n", ok_count, length(expected)))
cat(sprintf("Output folder: %s\n", normalizePath(DIR_OUTPUT)))
cat("=== Done ===\n")
