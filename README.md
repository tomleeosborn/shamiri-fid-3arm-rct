# Shamiri FID 3-Arm RCT — Analysis Pipeline
Reproducible R analysis pipeline for the Shamiri FID three-arm randomised controlled
trial. This repository contains the full analytical code, a de-identified analysis
dataset, and the generated figures and tables. It is shared for independent methods
review.

- **Trial:** Non-inferiority + superiority RCT of three delivery models for a brief,
  lay-provider-delivered school-based mental-health intervention in Kenya.
- **Registration:** PACTR202305589854478. Statistical Analysis Plan pre-registered on OSF.
- **Status:** Pipeline built and run end-to-end. Manuscript in preparation (target:
  *Lancet Global Health*).
- **PI:** Tom Osborn, Shamiri Institute.

---

## 1. Study at a glance

|                       |                                                                                                                                            |
| --------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ |
| **Design**            | Three-arm RCT, individual randomisation within school                                                                                      |
| **N**                 | 1,426 adolescents (5,704 observations)                                                                                                     |
| **Arms**              | Centralised (Shamiri Institute direct delivery, n = 428); Decentralised (AFRIMEB train-the-trainer, n = 511); Treatment-as-usual (n = 487) |
| **Setting**           | 7 public secondary schools, Machakos & Makueni counties, Kenya, 2023                                                                       |
| **Participants**      | Forms 1–3, ages 12–21 (mean 15·4), 48·8% female                                                                                            |
| **Intervention**      | 4-session group programme (growth mindset, gratitude, values affirmation), delivered by 18–22 yr-old lay providers                         |
| **Timepoints**        | Baseline (Wk 0) → Midpoint (Wk 2) → **Endpoint (Wk 4, primary)** → 1-Month Follow-up (Wk 8)                                                |
| **Primary outcomes**  | PHQ-8 (depression), GAD-7 (anxiety)                                                                                                        |
| **Secondary outcome** | SWEMWBS (wellbeing)                                                                                                                        |

## 2. Hypotheses

| \\#                | Hypothesis                                                                   | Framework                                             | Primary population                                                  |
| ------------------ | ---------------------------------------------------------------------------- | ----------------------------------------------------- | ------------------------------------------------------------------- |
| **H1**             | Centralised *and* Decentralised superior to TAU on PHQ-8 & GAD-7 at endpoint | Superiority (NHST), EMM contrasts, FDR-corrected      | Clinical subsample (PHQ ≥ 10 *or* GAD ≥ 10); full sample supportive |
| **H2** *(primary)* | Decentralised non-inferior to Centralised on PHQ-8 & GAD-7                   | TOST on pooled 90% CI; margin Δ = 2·0 (≈ 50% of MCID) | Clinical + full                                                     |
| **H3**             | Effects sustained at 1-month follow-up                                       | As H1                                                 | Clinical + full                                                     |
| **H4**             | Wellbeing (SWEMWBS) superiority vs TAU                                       | As H1 (superiority only)                              | Clinical + full                                                     |
| **H5**             | Characterisation of spillover/contamination                                  | Dose-response; bias correction                        | TAU + full                                                          |

**Non-inferiority margin.** Δ = 2·0 points ≈ 50% of the minimal clinically important
difference (PHQ-8 MCID 3·7, Löwe 2004; GAD-7 MCID 4·0, Toussaint 2020). This is more
conservative than the median NI margin (*d* = 0·42) across the 38 psychotherapy NI trials
reviewed by Bliss et al. (2018).

## 3. Repository structure

	.
	├── AnansiTrial2_long.csv      # De-identified analysis dataset (raw input to the pipeline)
	├── R/                         # Analysis pipeline — run in numeric order
	│   ├── 00_setup.R                 # Packages, paths, constants, seed, ggplot theme
	│   ├── 01_data_cleaning.R         # Raw CSV → cleaned long dataset; psychometrics; QC log
	│   ├── 02_missingness.R           # Missingness patterns + MAR/MNAR diagnostics
	│   ├── 03_imputation.R            # MICE m = 50, multilevel predictive mean matching
	│   ├── 04_descriptives.R          # Baseline characteristics / Table 1 inputs
	│   ├── 05_primary_analyses.R      # Linear mixed models, EMMs, between-arm contrasts (full sample)
	│   ├── 05b_noninferiority.R       # TOST / equivalence on pooled 90% CIs (H2)
	│   ├── 06_clinical_subsamples.R   # H1 in elevated-baseline subsamples
	│   ├── 07_sensitivity.R           # Complete-case, spillover dose-response, bias correction
	│   ├── 08_implementation.R        # Fidelity, retention, acceptability
	│   ├── 09_cost_effectiveness.R    # Costs, NNT, ICERs, cost-effectiveness curves
	│   ├── 10_export_tables.R         # Writes the formatted tables document
	│   └── run_diagnostics_only.R     # Convenience wrapper for psychometric plots
	└── output/                    # Generated artefacts (figures + tables)
	    ├── *.png                      # ~60 figures: density, QQ, trajectories, forest/EMM panels, CEAC, tornado
	    ├── Shamiri_FID_RCT_Tables.docx / .md
	    └── 01_cleaning_log.md

## 4. Statistical approach

- **Software:** R ≥ 4.3. Packages loaded in `R/00_setup.R` (mice, miceadds, lme4,
  lmerTest, emmeans, broom.mixed, effectsize, performance, psych, ggplot2, flextable,
  officer, and tidyverse dependencies).
- **Missing data:** Multiple imputation by chained equations, m = 50, \*\*multilevel
  predictive mean matching\*\* with school as the clustering level (`03_imputation.R`).
  Imputation is performed de novo from the raw CSV; composites are passively imputed.
- **Models:** Linear mixed-effects models (school as random intercept):
  `outcome ~ arm × time + baseline covariates`.
- **Pooling:** Rubin's rules with **Barnard–Rubin small-sample degrees of freedom**
  (see `pool_rubin()` in `00_setup.R`).
- **Effect sizes:** within-arm Cohen's *d*; between-arm Morris *d*\~ppc2\~ (controlled
  pre–post–control); 95% CIs throughout.
- **Multiplicity:** Benjamini–Hochberg FDR within each outcome family.
- **Non-inferiority:** Two One-Sided Tests (TOST) on the pooled 90% CI. Non-inferiority
  declared if the upper bound \< +Δ; *equivalence* if the full 90% CI lies within ±Δ.
- **Sensitivity:** complete-case, spillover dose-response, and bias-correction scenarios
  (`07_sensitivity.R`).
- **Reproducibility:** global seed `54021`, set in `00_setup.R`.

## 5. How to reproduce

1. Clone the repository and open it in RStudio (the scripts resolve paths relative to the
   project root; opening the folder as the working directory is sufficient).
2. Install the packages listed in `R/00_setup.R`.
3. Source the scripts **in numeric order**, `00` → `10`. Each script sources `00_setup.R`
   at the top, so they can also be run individually once the upstream outputs exist.
4. All artefacts are written to `output/`.

**Note on runtime:** Step 3 (`03_imputation.R`, MICE m = 50 with multilevel PMM on
n ≈ 1,400) is the slow step and dominates total runtime. Downstream scripts read the
cached imputation objects it writes to `output/`, so it only needs to be run once.

The figures and tables currently in `output/` were generated by a full end-to-end run and
are provided so results can be inspected without re-running the pipeline.

## 6. Data availability & de-identification

The dataset in this repository (`AnansiTrial2_long.csv`) is a **de-identified** version
prepared for analysis review:

- `Participant_ID` and `Group_Leader_ID` have been replaced with fresh sequential
  anonymous codes (`P0001…`, `GL01…`). The remapping is bijective and consistent across
  the four timepoints, so referential integrity — and therefore every analytical result —
  is preserved exactly. No key linking these codes to the original identifiers is included.
- No participant names, contact details, or dates of birth are present in the dataset
  (age is recorded in whole years only).
- All other variables are the analysis covariates themselves (school, county, age, gender,
  and standard demographic and clinical items) and are retained unchanged so the pipeline
  reproduces.

The full pre-registered Statistical Analysis Plan and trial registration are available on
OSF / PACTR and can be provided on request.

## 7. Contact

Tom Osborn — osborn@shamiri.institute — Shamiri Institute.
