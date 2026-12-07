Step 17c: Gopalkrishnan et al. main analysis, sensitivity analyses. Code: scripts/17c_gopalkrishnan_sensitivity.R (make step17).
Cohort: results/17_gopalkrishnan_main/participants.csv, eligible_exclude_positive_only == 1; eras 1999-2004 vs 2013-March 2020; crude;
  outcome FIB-4 > 2.67 (> 3.25 above age 65). JKn within era, strata nested in cycle, domains inside each replicate; t on summed era df (99).
  Reproduces Step 17 (16c) exclude_positive_only rows to 1e-8 (script stops otherwise).
group_difference.csv: both drinking groups are domains of one replicate vector, so the difference in points removed uses the full joint
  covariance; se_if_groups_treated_independent_pp is a diagnostic only. group_rows_primary.csv: per-group rows (read by Step 20d).
age35_65.csv: ages 35-65 inclusive as a domain of the main cohort; published 35-65 values are not in the repository.
prevalence_ratio.csv: 2013-March 2020 / 1999-2004 prevalence ratio by group, without and with boundary-based rescaling (main mapping); log-scale CI, eras independent.
alq121_mapping.csv: ALQ121 occasions/year: midpoint 365,286,182,104,52,30,12,9,4.5,1.5; lower 365,260,156,104,52,24,12,7,3,1; upper (main, assumed) 365,312,208,104,52,36,12,11,6,2.
  Crude prevalence above the authors' cut-off; JKn within era (cycle-nested strata), eras independent, t on summed df. Midpoints reproduce Table 4.
cohort_characteristics.csv: weighted characteristics (era-scaled weights as in Step 17), eligible main cohort; medians are weighted (Q1 to Q3).
converted_chemistry.csv: 2017-March 2020 AST/ALT converted with the CDC BIOPRO_J backward equations; same design.
Small domains leave some strata with one PSU; survey.lonely.psu = adjust and survey.adjust.domain.lonely = TRUE (warnings expected).
