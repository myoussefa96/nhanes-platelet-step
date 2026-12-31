# Rerun the analysis pipeline.
#
#   make            run steps 02-25 in order (raw data must already be in nhanes_data/raw)
#   make step16     rerun one step; assumes earlier steps' results are current,
#                   but rebuilds missing participant-level files (git-ignored) first
#   make download   fetch the raw CDC files (network)
#   make check      list result files that changed compared with git
#   make paper      build the supplement and Figures 1-2 from results/ into paper/build/
#
# Run without -j: `make` relies on the order of the steps listed in `all`.

PY := uv run
R  := Rscript

R09    := results/09_reproduce_fib4
HARM   := $(R09)/participants_harmonised.csv
POP    := $(R09)/participants_analysis_population.csv
SCEN   := results/11_fib4_sensitivity/participants_scenarios_mec.csv
SCORES := results/14_four_scores/adult_score_inputs.csv
GOP    := results/16_gopalkrishnan/participants.csv
FAST   := $(R09)/participants_analysis_population_fasting.csv
GOP17  := results/17_gopalkrishnan_main/main_harmonised.csv
SCENARIOS := results/08_correction_factors/sensitivity_scenarios.csv

STEPS := step02 step03 step04 step05 step05b step06 step07 step08 step09 \
         step10 step11 step12 step13 step14 step15 step16 step17 step18 step19 step20 step21 step22 step23 step24 step25

.PHONY: all download check paper $(STEPS)
.NOTPARALLEL:

all: $(STEPS)

download:
	$(PY) scripts/01_download_nhanes.py
	$(PY) scripts/09a_download_additional_data.py

check:
	git status --short results

# Main manuscript, supplement and Figures 1-2 (paper/build/): read results/ only
paper:
	$(PY) paper/build_supplement.py
	$(PY) paper/make_figures.py
	$(PY) paper/compile_pdfs.py

# --- participant-level files (git-ignored): built only when missing or out of date

$(HARM):
	$(PY) scripts/09b_harmonise_variables.py

$(POP): $(HARM)
	$(PY) scripts/09c_build_population.py

$(SCEN): $(POP) $(SCENARIOS)
	$(PY) scripts/11a_prepare_fib4_scenarios.py

$(SCORES): $(POP)
	$(PY) scripts/14a_prepare_four_scores.py

$(GOP): $(HARM)
	$(PY) scripts/16a_gopalkrishnan_prepare.py

# Lee et al. fasting-subsample cohort (Step 22); 09c also needs --approve-candidate-rules
$(FAST): $(HARM)
	$(PY) scripts/09c_build_population.py --scenario fasting

$(GOP17): $(HARM)
	$(PY) scripts/17a_gopalkrishnan_main_prepare.py

# --- steps

step02:
	$(PY) scripts/02_platelet_means.py

step03:
	$(PY) scripts/03_validate.py

step04:
	$(PY) scripts/04_percentiles.py

step05:
	$(PY) scripts/05_breakpoint.py

step05b:
	$(R) scripts/05b_validate_survey.R

step06:
	$(PY) scripts/06_standardisation.py

step07:
	$(PY) scripts/07_cbc_controls.py

# reads Steps 4, 5 and 6
step08:
	$(PY) scripts/08_correction_factors.py

step09:
	$(PY) scripts/09b_harmonise_variables.py
	$(PY) scripts/09c_build_population.py
	$(R) scripts/09d_reproduce_fib4.R
	$(PY) scripts/09e_replication_report.py

step10:
	$(PY) scripts/10_ast_alt.py

# reads Step 8 scenarios and the Step 9 population
step11: $(POP)
	$(PY) scripts/11a_prepare_fib4_scenarios.py
	$(R) scripts/11b_fib4_unadjusted.R
	$(R) scripts/11c_fib4_adjusted_margins.R

# 12b reads Step 11; 12 summarises 11c and 12b
step12: $(SCEN)
	$(R) scripts/12b_adjusted_replicate_ci_diagnostic.R
	$(R) scripts/12b_adjusted_replicate_ci_diagnostic.R cap80
	$(PY) scripts/12_summarize_fib4_impact.py

step13: $(POP)
	$(R) scripts/13_whole_population_age_standardized.R
	$(PY) scripts/13_validate_course_project.py

# 14b reads Step 13 age weights and Step 8 scenarios
step14: $(POP)
	$(PY) scripts/14a_prepare_four_scores.py
	$(R) scripts/14b_four_score_paired_ci.R

step15:
	$(R) scripts/15_cycle_boundaries.R

# 16c reads Step 8 scenarios and Step 13 age weights
step16: $(HARM)
	$(PY) scripts/16a_gopalkrishnan_prepare.py
	$(R) scripts/16b_gopalkrishnan_survey.R
	$(R) scripts/16c_gopalkrishnan_platelet_impact.R

# Gopalkrishnan main analysis 1999-March 2020 (P_ files in nhanes_data/raw/2017P);
# 16c applies the Step 8 correction to the Step 17 cohort; 17c: group differences, ages 35-65,
# alcohol-frequency values, cohort characteristics, converted 2017-March 2020 chemistry
step17: $(HARM)
	$(PY) scripts/17a_gopalkrishnan_main_prepare.py
	$(R) scripts/17b_gopalkrishnan_main_survey.R
	$(R) scripts/16c_gopalkrishnan_platelet_impact.R 17_gopalkrishnan_main 2013-2020
	$(R) scripts/17c_gopalkrishnan_sensitivity.R

# Table 1 (all adults) and Tables S6A (lee) and S6B (gop); reads Step 14a and 16a outputs
step18: $(SCORES)
	$(R) scripts/18_study_population_table1.R
	$(R) scripts/18_study_population_table1.R lee
	$(R) scripts/18_study_population_table1.R gop

# Platelet-step corroboration (P4, P7, P11 = Tables S3A/S3B, P14a prediction interval; 19b: P14b random cycle-effect model); raw DEMO and CBC files
# 19c: percentile ratios, AST/ALT at the boundary, platelet-free part of FIB-4, simultaneous CIs and
# cycle-level models, season/pregnancy/PSU checks; reads Steps 09, 13, 14a and 15 outputs
step19: $(SCORES)
	$(R) scripts/19_platelet_discontinuity_extras.R
	$(R) scripts/19b_platelet_random_effects.R
	$(R) scripts/19c_platelet_step_robustness.R

# FIB-4 sensitivity analyses (P2c single boundary, P5 age cap, P15 finer standardisation, P16 endpoints; Table S8A);
# reads the Step 9 population, Step 8 scenarios and Step 13 results.
# 20b: primary all-adult analysis, age capped at 80 (reads Steps 02, 08, 09, 13, 15)
# 20c: age as recorded: partial recovery, reverse scale, reclassified band, by cycle, decline needed (Steps 02, 08, 09, 13, 14a)
# 20d: multiplier and crossover-equation uncertainty, design audit (Steps 08, 09, 13, 14a, 15, 17, 17c, 20b)
# 20e: ages 35-65 (Steps 08, 09, 13, 15); 20f: 2017-2018 elastography (Steps 08, 09; raw LUX_J, BMX_J, DIQ_J)
step20: $(POP) $(SCORES) $(GOP17)
	$(R) scripts/20_fib4_sensitivity_analysis.R
	$(R) scripts/20b_primary_age_capped.R
	$(R) scripts/20c_scenarios_age_as_recorded.R
	$(R) scripts/20d_uncertainty_and_audit.R
	$(R) scripts/20e_ages_35_65.R
	$(R) scripts/20f_elastography.R

# Step 21: logit CIs for the Lee et al. Figure 2 / Figure S1 margins; reads Step 11c (needs se_pp)
# 21b: Lee et al. cohort, margins standardized to one common population; reads Steps 08 and 09
step21: $(POP)
	$(R) scripts/21_lee_logit_cis.R
	$(R) scripts/21b_lee_standardized.R

# Step 22: Lee et al. fasting subsample (fasting MetS and weights), paired JKn changes and share removed
step22: $(FAST)
	$(R) scripts/22_lee_fasting_paired_jkn.R

# Population flow for all four cohorts (Table S4); reads raw DEMO, Steps 9, 16a and 17a
# 23b: completeness by two-year cycle; reads Step 09
step23: $(HARM) $(GOP17) $(POP)
	$(PY) scripts/23_population_flow.py
	$(R) scripts/23b_completeness_by_cycle.R

# Gopalkrishnan main cohort, age > 45: prevalence with logit 95% CIs (Table S6C); reads Step 17a participants
step24: $(GOP17)
	$(R) scripts/24_gopalkrishnan_age45_logit_ci.R

# Adult platelets in the 2017-March 2020 pre-pandemic files vs 2015-2016; raw P_DEMO/P_CBC and 2015 files
# 25b: Gopalkrishnan et al. under partial recovery in 2017-March 2020; reads Steps 08, 17 and 25
step25: $(GOP17)
	$(R) scripts/25_prepandemic_platelets.R
	$(R) scripts/25b_gopalkrishnan_partial_recovery.R
