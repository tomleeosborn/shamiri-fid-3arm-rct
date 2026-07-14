# Step 1: Data Cleaning Log
Generated: 2026-07-14 01:04:14.782934

[1.1] Loading raw data...
[1.1] Dimensions: 5704 rows x 50 columns
[1.1] Unique participants: 1426
[1.1] Columns: Participant_ID, Condition, Time, School_Name, School_type, School_demographic, School_classification, School_county, Group_Leader_ID, Form, PHQ_1, PHQ_2, PHQ_3, PHQ_4, PHQ_5, PHQ_6, PHQ_7, PHQ_8, PHQ_Functioning, GAD_1, GAD_2, GAD_3, GAD_4, GAD_5, GAD_6, GAD_7, GAD_Check, GAD_Functioning, SWEMBS_1, SWEMBS_2, SWEMBS_3, SWEMBS_4, SWEMBS_5, SWEMBS_6, SWEMBS_7, Age, Gender, Home, Siblings, Religion, Parents_Home, Parents_Dead, Fathers_Education, Mothers_Education, Co_Curricular, Sports, Perceived_Academic_Abilities, Tribe, County, Spillover_EP
[1.2] Recoding Condition labels...
[1.2] Condition distribution: TAU=1948, Centralized=1712, Decentralized=2044
[1.3] Recoding Time variable...
[1.3] Time distribution: Baseline=1426, Midpoint=1426, Endpoint=1426, 1-Month FU=1426
[1.4] Recoding categorical variables...
[1.4] Gender: 76 NA values recovered from single-sex school demographic
[1.4] Gender: 20 NA values remaining (from mixed schools)
[1.4] Group_Leader_ID: 41 unique levels (excl NA)
[1.4] Group_Leader_ID_full: 528 unique levels (including TAU pseudo-IDs)
[1.4] All categorical variables recoded to labelled factors.
[1.5] Computing composite scores...
[1.5] PHQ_total: 4513 observed, 1191 NA
[1.5] GAD_total: 4516 observed, 1188 NA
[1.5] SWEMWBS_total: 4507 observed, 1197 NA
[1.6] Validating range constraints...
[1.6] Age: all values within 12-21 range
[1.6] No out-of-range values detected.
[1.7] Flagging attention check failures...
[1.7] Attention check failures by timepoint:
[1.7] Attention check failures by condition:
[1.7] Chi-square (condition × attention fail, baseline): X²=0.04, df=2, p=0.9798
[1.8] Processing Spillover variable...
[1.8] Spillover distribution (participant-level): None=154, Sometimes=455, Many times=223, NA=594
[1.9] Running structural integrity checks...
[1.9] Participants with ≠ 4 rows: 0
[1.9] Participants under multiple conditions: 0
[1.9] Participants under multiple schools: 0
[1.9] Non-TAU participants with NA Group_Leader_ID: 48
[1.9] TAU participants with non-NA Group_Leader_ID: 1936
[1.9] Group leaders assigned to multiple conditions: 0
[1.9] Schools with inconsistent attribute mappings: 0
[1.9] Exact duplicate rows: 0
[1.9] Duplicate Participant_ID × Time combinations: 0
[1.9] Structural integrity checks complete.
[1.10] Computing psychometric properties...
[1.10] PHQ-8 at Baseline: α = 0.689, glb = 0.740 (n = 1249)
[1.10] PHQ-8 at Midpoint: α = 0.730, glb = 0.741 (n = 1055)
[1.10] PHQ-8 at Endpoint: α = 0.760, glb = 0.787 (n = 1078)
[1.10] PHQ-8 at 1-Month FU: α = 0.790, glb = 0.836 (n = 1131)
[1.10] GAD-7 at Baseline: α = 0.734, glb = 0.774 (n = 1246)
[1.10] GAD-7 at Midpoint: α = 0.777, glb = 0.802 (n = 1055)
[1.10] GAD-7 at Endpoint: α = 0.794, glb = 0.839 (n = 1071)
[1.10] GAD-7 at 1-Month FU: α = 0.814, glb = 0.841 (n = 1144)
[1.10] SWEMWBS at Baseline: α = 0.665, glb = 0.707 (n = 1273)
[1.10] SWEMWBS at Midpoint: α = 0.749, glb = 0.769 (n = 1066)
[1.10] SWEMWBS at Endpoint: α = 0.745, glb = 0.764 (n = 1054)
[1.10] SWEMWBS at 1-Month FU: α = 0.807, glb = 0.835 (n = 1114)
[1.10] Baseline inter-scale correlations:
[1.11] Generating clean dataset...
[1.11] Age grand mean: 15.34 (used for centering)
[1.11] Clean dataset dimensions: 5704 rows x 58 columns
[1.11] Saved: AnansiTrial2_cleaned.csv and .rds
