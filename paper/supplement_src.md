---
title: "Supplementary material for: Sensitivity of historical NHANES fibrosis-score trends to a platelet count discontinuity in 2009–2010"
author: "M. Youssef Abdelhamid"
header-includes:
  - \usepackage{pdflscape}
  - \newcommand{\blandscape}{\begin{landscape}}
  - \newcommand{\elandscape}{\end{landscape}}
  - \setlength{\tabcolsep}{3pt}
  - \renewcommand{\arraystretch}{1.1}
---

All tables were produced from the analysis result files that will be released with the code (see the Data Transparency Statement in the main article).

**Contents**

- Table S1. NHANES files used, with SHA-256 checksums
- Table S2. Documented laboratory history, with sources
- Table S3. Boundary changes for all ten blood-count indices, adults and children
- Table S4. Participant flow for the analytic populations, and completeness by cycle
- Table S5. Platelet step by age band, against other cycle boundaries, across percentiles and by subgroup
- Table S6. The Lee et al. and Gopalkrishnan et al. cohorts, and the Lee et al. reproduction
- Supplementary methods: data handling and statistical methods; Lee et al. reproduction definitions; rescaling factors and scenarios (Tables S7a–d); sensitivity analyses (Tables S8a–e)
- Table S9. Alternative explanations for the 2009–2010 platelet step
- Table S10. Other platelet-based scores in all adults
- Table S11. Adults reclassified by the boundary-based rescaling (measured and chemistry-adjusted)
- Table S12. Platelet percentiles near the FIB-4 threshold
- Table S13. FIB-4 > 2.67 by two-year cycle and by age band, with within-era trends
- Table S14. Assumed measurement-related decline needed for a given attenuation, with 95% CIs
- Table S15. Boundary-based rescaling with the multiplier's sampling uncertainty
- Table S16. Audit of survey design, degrees of freedom and multiplier variance
- Table S17. Scripts producing each table and figure
- Table S18. Liver stiffness in 2017–2018 by FIB-4 group
- STROBE checklist

Conventions. A value printed as −0.0 or −0.00 lies just below zero. Periods and cycles use NHANES two-year cycles (for example, "2009" or "2009–2010" is the cycle 2009–2010). All percentages and percentage-point changes are survey-weighted, with 95% confidence intervals using t on design degrees of freedom unless stated. "Boundary-based rescaling" (a counterfactual scenario, not a validated calibration) means platelet counts from 2009–2010 onward multiplied by 1.10627; "100% of the pre/post difference" means ×1.12583. "Attenuation" is the change without rescaling minus the rescaled change. "Converted" 2017–2018 AST and ALT are the main text's "chemistry-adjusted" values. The main-text all-adult analysis uses age capped at 80 in every cycle (Tables S13–S15 and main-text Table 3); Tables S7a, S8a and S10 also show age as recorded. Reference numbers refer to the main-text reference list. All values were taken from the analysis result files without re-estimation.

\newpage
\blandscape

## Table S1. NHANES files used, with SHA-256 checksums

All public NHANES data files read by the analysis code ({{S1_N}} files, including the 2017–2018 elastography file `LUX_J`, SHA-256 e6d79981c74d822b8e619ef47f327b85767a48796d636288278e68e4a46ef848, used only for Table S18): the demographic, complete blood count and standard biochemistry files of each cycle (all analyses), the questionnaire, examination and laboratory files used to construct the covariates of the two reproductions and the other scores (alcohol, smoking, body measures, blood pressure, diabetes, lipids, glucose, fasting status, hepatitis B and C), and the 2017–March 2020 pre-pandemic files used for the Gopalkrishnan et al. main analysis. The covariate files were downloaded by a script that retrieves every file matching these topics, so some listed files (for example ankle–brachial index, arthritis body measures, household smokers) are read but contribute no variable to the results. Checksums were computed from the files as used. The last column states whether the checksum equals the one recorded when the file was downloaded (download manifest of the analysis, or the checksum list of the 2017–March 2020 download, or the project data manifest); {{S1_CHK}} files with a recorded checksum agree (mismatches: {{S1_MISM}}). All files were also checked against versions archived by the Internet Archive in 2021–2023; their data values were identical.

\begingroup\scriptsize

{{S1}}

\endgroup

`SSHCV_E` (hepatitis C antibody reflex testing, surplus sera) is a single NHANES file covering participants examined from 2007 to 2012 (respondent sequence numbers 41,525–71,836); NHANES lists it under each of those cycles, so it appears three times with one checksum. None of its variables is used, and all files are merged by respondent sequence number within each cycle, so records cannot be attached to participants of another cycle.

\elandscape
\newpage

## Table S2. Documented laboratory history, with sources

Items are those cited in the main-text Methods, with the details given here. CBC, complete blood count; MEC, mobile examination center.

| Period | Documented item | Source |
|------------|------------------------------------------------------------|--------------------|
| 1999–2006 | Beckman Coulter MAXM analyzer | CBC_E documentation (ref. 12) |
| From 2007–2008 | Beckman Coulter HMX analyzer; "no basic changes in the principles" | CBC_E documentation (ref. 12) |
| 2009–2010 | No change in laboratory methods or laboratory site reported | CBC_F documentation (ref. 9) |
| 2009–2010, 2011–2012 | General text of CBC_F and CBC_G still names the MAXM, inconsistent with CBC_E and CBC_H | CBC_F, CBC_G documentation (refs. 9, 8) |
| 2005–2006 to 2011–2012 | Trends in several CBC tests since 2005–2006 "indicating possible method issues"; weighted mean platelet count about 290,000/µL in 2005–2006 and 245,000/µL in 2011–2012; trend acknowledged by the manufacturer and under investigation. No later documentation reports the outcome. The survey-weighted all-ages means in this analysis reproduce these figures ({{S2_MEANS}} ×10⁹/L) | CBC_G analytic notes (ref. 8) |
| Not dated | Lower hematocrit and red-cell counts attributed to a change from K2 to K3 EDTA tubes; no date given; not linked to platelets | CBC_G analytic notes (ref. 8) |
| During 2012 | Beckman Coulter DxH 800 introduced; 2011–2012 therefore measured partly on the HMX and partly on the DxH; exact switch date not given | CBC_H analytic notes (ref. 13) |
| 2007–2008 vs 2009–2010 | Laboratory procedure manuals: procedure sections identical apart from formatting and dates. Both name the Coulter HMX analyzer, S-CAL calibrator, 5C and Latron controls, EDTA tubes, specimen held on a rocker and run as soon as possible in the mobile examination center (room-temperature storage up to 24 h if the analyzer fails), and the same platelet reportable range, calibration limits and flag rules. Quality-control lot numbers change routinely in both; neither gives software versions | CBC procedure manuals 2007–2008 and 2009–2010 (refs. 14, 15) |
| 2007–2008 onward | Manuals contradict themselves on tube type (K3 in the collection step, K2 in the supplies list); the K2 wording first appears in 2007–2008, and its implied direction (K3 → K2) is the reverse of the CBC_G note | CBC procedure manuals (refs. 14, 15) |
| 2011–2012 | Procedure manual still describes the HMX, so the manuals may not record every change | 2011–2012 CBC procedure manual (ref. 16) |
| All cycles | NHANES uses three MECs, each with its own analyzer; a change at one instrument need not appear as a documented method change | CBC_H analytic notes (ref. 13) |
| Within 2001–2002 | Standard biochemistry analyzer changed from Hitachi 704 to Synchron LX20; AST and ALT not adjusted | L40_B documentation (ref. 18) |
| 2008 | Standard biochemistry analyzer changed from Synchron LX20 to UniCel DxC800; AST and ALT not adjusted | BIOPRO_E documentation (ref. 19) |
| 2017–2018 | Change in the standard biochemistry (AST, ALT) method; CDC crossover equations provided | BIOPRO_J documentation (ref. 17) |

\newpage
\blandscape

## Table S3. Boundary changes for all ten blood-count indices

Age- and sex-adjusted change (%, 95% CI) between adjacent cycles, from survey-weighted regression of the log index on a later-cycle indicator, age and sex, fitted to the two cycles only (design df {{S3_DF}}). Column headings give the first years of the two cycles (1999→2001 = 1999–2000 to 2001–2002). Bold: the 2007–2008 → 2009–2010 boundary. MPV, mean platelet volume; WBC, white blood cells; RBC, red blood cells; MCV, mean corpuscular volume; MCH, mean corpuscular hemoglobin; MCHC, MCH concentration; RDW, red-cell distribution width.

**A. Adults ≥ 20 years**

\begingroup\scriptsize

{{S3A}}

\endgroup

**B. Children 6–19 years**

\begingroup\scriptsize

{{S3B}}

\endgroup

\elandscape

## Table S4. Participant flow for the analytic populations, and completeness by cycle

Sequential exclusions from all NHANES participants to each analytic sample; each cell gives the number remaining after the step, with the number excluded at that step in brackets (unweighted counts). Steps are applied in the order shown; a person excluded for several reasons is counted at the first. MEC, mobile examination center.

**Population 1: all adults ≥ 20 years with complete FIB-4 components (primary analysis).**

\begingroup\footnotesize

{{S4_P1}}

\endgroup

**Population 2: Lee et al. reproduction cohort.** Hepatitis step: HBsAg positive or current HCV infection excluded; participants without a result retained. Metabolic syndrome step: participants with any component missing excluded. Smoking step: unknown status counted as non-smoker, so no participant is excluded.

\begingroup\footnotesize

{{S4_P2}}

\endgroup

**Population 3: Gopalkrishnan et al. main analysis, 1999–March 2020 (exclude-positive-only hepatitis rule).** Eras: 1999–2004, 2005–2012 and 2013–2014, 2015–2016 plus the 2017–March 2020 pre-pandemic files. The first row counts all records in the merged demographic files; the first exclusion combines interview-only participants and those without a positive pooled weight or design identifiers. Analytic sample by group: {{S4_P3_GROUPS}} (published, summed over the three eras of Table S6C: {{S4_P3_PUB}}).

\begingroup\footnotesize

{{S4_P3}}

\endgroup

**Population 3b: Gopalkrishnan et al. sensitivity analysis, 1999–2018 (exclude-positive-only rule).** Analytic sample: increased alcohol use {{GOP_SENS_INC}}, other adults {{GOP_SENS_OTH}} (published 2,275 and 39,944).

\begingroup\footnotesize

{{S4_P3B}}

\endgroup

**Table S4B. Completeness by two-year cycle.** Examined participants (MEC); adults are included when platelets, AST and ALT are all available, children when a platelet count is available. Weighted with 2-year examination weights.

\begingroup\footnotesize

{{S4B}}

\endgroup

\newpage

## Table S5. Platelet step by age band, against other cycle boundaries, across percentiles and by subgroup; FIB-4 components; season and sampling units

**A. Change in platelet count between 2007–2008 and 2009–2010 by age band** (age- and sex-adjusted within band, %). Test of heterogeneity (Wald F, design-based): {{S5A_HET}}. In the 80+ band one stratum had a single PSU in the domain, and the `adjust` rule was applied.

{{S5A}}

**B. Platelet change at every adjacent cycle boundary** (%, 95% CI), unadjusted and age/sex-adjusted. Bold: 2007–2008 → 2009–2010.

\begingroup\footnotesize

{{S5B}}

\endgroup

**C. The 2009 step against variation at the other eight boundaries.** Descriptive comparison with the eight other age/sex-adjusted boundary changes (not adjusted for selection of the 2009 boundary). Random-effects model: cycle log-means (10 cycles) with a post-2009 step term, REML, Knapp–Hartung intervals.

\begingroup\footnotesize

{{S5C}}

\endgroup

**D. Persistence: all cycles from 2009 versus all earlier cycles** (crude means, ×10⁹/L; design df 153).

\begingroup\footnotesize

{{S5D}}

\endgroup

**E. Shape of the distribution, population composition and subgroups.** (1) Survey-weighted platelet percentiles and their ratios (point estimates). (2) Change in mean platelet count after direct standardization to the pooled distribution of age, sex and race/ethnicity. (3) Age- and sex-adjusted pre/post difference by sex and race/ethnicity (design df 153); results by age band are in Tables S5A and S7c. Percentiles in (1) use all adults or children with a platelet count (adults 2007–2008, n = 5,358), so they can differ slightly from Table S12, which uses the FIB-4 analysis population. In (2), the crude pre/post difference compares the unweighted averages of the cycle means (as in Table S7b), not the pooled means of Table S5D.

\begingroup\footnotesize

{{S5E1}}

{{S5E2}}

{{S5E3}}

\endgroup

**F. Platelet-independent part of FIB-4 by cycle.** min(age, 80) × AST / √ALT, adults in the FIB-4 analysis, 2017–2018 AST and ALT chemistry-adjusted (the measured-chemistry 2017–2018 row is shown separately). Survey-weighted mean and percentiles (95% CI; 2-year examination weights, cycle design). The last rows give the change from 2007–2008 to 2009–2010 for this component and for platelets (log scale; cycles independent). Percentile intervals use the survey quantile (Woodruff) method with Taylor linearization; Table S12 uses jackknife replicate weights for platelet percentile ratios, so intervals for the same percentile differ slightly.

\begingroup\footnotesize

{{S5F}}

\endgroup

**G. All nine boundaries: simultaneous intervals, and cycle-level models.** (1) Age- and sex-adjusted change at each boundary (Figure 1B) with pointwise and Bonferroni-adjusted (9 comparisons) 95% CIs; *p* Bonferroni-adjusted. (2) Generalized least squares fits to the 10 cycle log means, weighted by their design variances (cycles are independent samples): χ² lack of fit, residual df and AIC (χ² + 2 × parameters). Steps are placed at the first cycle after a boundary; documented analyzer changes: HMX from 2007–2008 and DxH 800 during 2012 (step at 2013–2014). Descriptive: the 2009 boundary was identified from these data.

\begingroup\footnotesize

{{S5G1}}

{{S5G2}}

\endgroup

**H. 2007–2008 to 2009–2010 step by examination season, excluding pregnancy, and by sampling unit.** Survey regression of log platelets on cycle, age band (6–11, 12–19, 20–39, 40–59, 60–79, ≥ 80 years) and sex (strata nested in cycle). Because age enters in bands rather than linearly as in Table S5B, the overall estimates differ slightly from Table S5B (for children by 0.2 percentage points). Season from `RIDEXMON` (1 = November–April, 2 = May–October). Leave-one-out: point estimate after dropping each primary sampling unit (PSU) of either cycle in turn. PSU means: weighted mean platelet count (×10⁹/L) of each PSU.

\begingroup\footnotesize

{{S5H}}

\endgroup

\newpage

## Table S6. The Lee et al. and Gopalkrishnan et al. cohorts, and the Lee et al. reproduction

Survey-weighted; age and BMI mean (SD), laboratory values and FIB-4 median (Q1–Q3), categorical variables %. Laboratory values as measured (no platelet rescaling). Weights: Lee cohort `WTMEC4YR` for 1999–2002 and `WTMEC2YR`/2 thereafter; Gopalkrishnan cohort era-scaled MEC weights. Metabolic syndrome (MetS) uses the overclassifying rule described in the Supplementary methods (Lee et al. reproduction: definitions). Race/ethnicity from `RIDRETH1`.

**A. Lee et al. reproduction cohort (n = {{LEE_N}})**

\begingroup\footnotesize

{{S6A}}

\endgroup

**B. Gopalkrishnan et al. cohort, 1999–2018 sensitivity analysis (exclude-positive-only rule; n = {{GOP_SENS_N}}).** The main-analysis cohort (1999–March 2020, n = {{GOP_N}}) is described in panel D.

\begingroup\footnotesize

{{S6B}}

\endgroup

**C. Gopalkrishnan et al. main analysis (1999–March 2020): unweighted size, cases and crude FIB-4 prevalence above the authors' cut-off** (> 2.67, or > 3.25 above age 65), with the published values.

\begingroup\footnotesize

{{S6C}}

\endgroup

**D. Gopalkrishnan et al. main-analysis cohort (1999–March 2020; n = {{GOP_N}}): weighted characteristics by era.** Era-scaled examination weights, so each era's weighted population is that era's average; the all-eras column pools the participants. Laboratory values as measured; FIB-4 with age as recorded.

\begingroup\footnotesize

{{S6D}}

\endgroup

**E. Lee et al. reproduction: change in FIB-4 > 2.67 from 1999–2002 to 2015–2018** (adjusted predictive margins, percentage points, 95% CI), without and with the boundary-based rescaling, with 2017–2018 AST and ALT as measured, as published, and converted. One survey logistic model per four-year period (group, age < 45/≥ 45 years, sex, smoking), with margins averaged over that period's own eligible population. The reproduction is approximate: metabolic syndrome was reconstructed with an inferred, overclassifying rule (Supplementary methods, Lee et al. reproduction: definitions), and the heavy-alcohol groups were not reproduced closely; it is shown for transparency and cannot test the original findings.

\begingroup\footnotesize

{{S6E}}

{{LEE_N}} participants (published 42,224); group sizes differed by up to {{LEE_N_MAXDIFF}}, and across 30 group-period estimates the mean absolute difference from the published values was {{LEE_F2_MAD}} points. Published heavy-alcohol changes: +2.8 (−3.7 to 9.2) without and +7.8 (−1.4 to 17.1) with metabolic syndrome. Rescaled CIs are conditional on the multiplier.

\endgroup

**F. Lee et al. cohort: comparison standardized to one common population (not the reproduction estimand).** One survey logistic model per four-year period with the six groups, a natural spline of age (4 df, knots from the pooled cohort), sex and smoking; predictive margins averaged over the same pooled 1999–2018 eligible cohort (survey-weighted) in every period, without and with the boundary-based rescaling. Jackknife replicates refit every model, so changes and attenuation are paired; t on summed design df; CIs conditional on the standard population and the multiplier. Age as recorded; change 1999–2002 to 2015–2018, percentage points (95% CI). Heavy-alcohol groups: few cases (2 and 4 in 1999–2002), estimates unstable.

\begingroup\footnotesize

{{S6F}}

\endgroup

\newpage

## Supplementary methods

### Data handling

Platelet count (`LBXPLTSI`, 10⁹/L) was analyzed as recorded. A few values coded 999.9 or 1000, at most one per cycle, were retained. Whether these values are measurement limits is unresolved; their effect is negligible. In the modified NFS, self-reported diabetes or borderline diabetes was defined as `DIQ010` = 1 or 3. In main-text Table 1, self-reported diabetes is `DIQ010` = 1. Gopalkrishnan et al.: two rules are not stated in their report and were inferred, because in searches over up to 175 million combinations of plausible choices they gave the closest fit across all 80 counts in the published Table 1 (cohort {{GOP_N}}, published 44,628). They may be what the authors did, but neither is stated. The closest fit on group sizes alone used a different blood-pressure medicine question (`BPQ020`), and the closest fits also excluded pregnant and missing-BMI participants in the 2017–March 2020 files only, which were not applied here. First, participants whose metabolic syndrome could not be classified were excluded: no waist circumference, or blood pressure unknown (no complete readings, no reading ≥ 130/85 mm Hg and not told to take blood-pressure medicine, `BPQ040A`). Blood pressure is the mean of the available auscultatory readings (`BPXSY1–4`, `BPXDI1–4`), with a diastolic reading of 0 treated as missing; in 2017–2018 these come from `BPX_J`, not the oscillometric `BPXO_J`, and in the 2017–March 2020 files from the oscillometric readings. The authors report metabolic syndrome and BMI for every participant in their Table 1, which is consistent with this rule. Second, from 2017–2018 the alcohol frequency question (`ALQ121`) has categorical answers, which were converted to occasions per year with the upper end of each range (every day 365; nearly every day 312; 3–4 times a week 208; 2 times a week 104; once a week 52; 2–3 times a month 36; once a month 12; 7–11 times a year 11; 3–6 times a year 6; 1–2 times a year 2). These are not NHANES values; they determine who counts as an increased consumer in the last era. Midpoints and lower ends of each category were tested as alternatives (Table S8e, continued).

### Statistical methods

**Shape and location of the step (exploratory).** Constant, linear, step and linear-plus-step models were fitted to the 10 cycle-level values and compared by BIC. The fits used equal weights and ignored sampling variance, so this comparison is descriptive only; the random-effects model in Table S5C allows for sampling variance. The step-only model at 2009–2010 had the lowest BIC in all 16 series examined (mean and seven percentiles, in adults and children). The 16 series come from the same data and are not independent confirmations. The 2011–2012 CBC documentation (main-text ref. 8) described a decline between 2005–2006 and 2011–2012 but did not locate it. The 2009–2010 location was identified from these data, so its confidence interval is conditional on that choice.

**The 2009 step against other boundaries.** The 2009 change is described alongside the range of the eight other adjacent-cycle changes, together with a random-effects model of cycle means (REML, Knapp–Hartung intervals) with a step term (Table S5C). Both are descriptive: the 2009 boundary was identified from these data, the other boundaries include the documented analyzer changes, and adjacent changes share a cycle. No test adjusted for the selection of the boundary was performed.

**Weights.**
- Platelet analyses used 2-year MEC weights divided by a single constant, so in pooled models each cycle contributes in proportion to its weighted population. NCHS pooled weights (`WTMEC4YR` for 1999–2002) gave the same result: the pre/post difference was −11.2% (−12.0 to −10.4) in adults and −10.8% (−11.9 to −9.8) in children.
- Lee et al.: `WTMEC4YR` for 1999–2002 and `WTMEC2YR`/2 thereafter.
- Gopalkrishnan et al., main analysis: `WTMEC2YR` × 2/7.2 for 2013–2014 and 2015–2016, and `WTMECPRP` × 3.2/7.2 for the 2017–March 2020 files. Earlier eras used 1/k per cycle, with `WTMEC4YR` × 2/3 for 1999–2002.

**Variance.**
- Strata and PSUs were nested within cycle.
- Platelet contrasts used Taylor linearization.
- Rescaled versus unrescaled contrasts used paired stratified jackknife (JKn) replicate weights (`mse = TRUE`), which keep the covariance between scenarios. Periods were treated as independent samples.
- Shares attenuated have delta-method CIs. Values above 100% indicate a rescaled trend below zero.
- All intervals use t on design degrees of freedom: 153 pooled, 29–33 per cycle pair, and for a difference between independent periods the sum of their degrees of freedom.
- Strata with a single PSU were handled with the `adjust` rule. None occurred in the cycle-pair boundary models, and no stratum of the full design had a single PSU, so replicate-based intervals were unaffected. The rule applied only to Taylor-linearized variances in small domain cells (heavy and increased drinkers, increased consumers > 45, adults ≥ 80, the reclassified band in Tables S11 and S18), and was also applied to single-PSU strata within domains (`survey.adjust.domain.lonely = TRUE`).
- Lee et al. cell prevalences use logit-transformed intervals.

### Lee et al. reproduction: definitions

Lee et al. state "without viral hepatitis" and the NCEP ATP III cut-offs but not how missing data were handled. The handling of missing data below was therefore chosen by searching about 4.5 million combinations of plausible choices for the one that best reproduced the published group sizes. The error of each combination is the sum of absolute differences from the six published group sizes. Two rules fitted clearly better than every alternative (inferred rules): exclude only confirmed hepatitis (error 69, against 110 or more for the alternatives), and classify metabolic syndrome only when all five components are known (69, against 219 or more). Three came from the best-fitting combination but fitted only slightly better than the alternatives (assumed rules): unknown smoking status counted as non-smoker; drinkers with no reported drinks per occasion counted as non-heavy; and blood pressure from the first available reading. Two were fixed coding choices, not searched: a missing answer about blood-pressure or diabetes medicine counts as untreated, and blood pressure is classifiable when either the systolic or the diastolic reading is available. These rules may be what Lee et al. did, but none is stated in their report. With them the cohort is {{LEE_N}} (published 42,224; group sizes within {{LEE_N_MAXDIFF}}). The use of non-fasting values overclassifies metabolic syndrome. Code: `scripts/09c_build_population.py`.

- **Cohort.** Examined adults ≥ 20 years with a positive MEC weight and design variables; participants with hepatitis B surface antigen or current hepatitis C (HCV RNA positive; in 2003–2004, antibody positive unless the surplus-sera RNA test, `SSHCVR_C`, was negative) excluded; participants without a hepatitis result retained (inferred rule). Alcohol group, metabolic syndrome and smoking known; valid FIB-4 (age, AST, ALT > 0 and platelets > 0). Pregnant participants retained (no rule reported; excluded in Table S8b).
- **Alcohol.** Grams per day = occasions per year (`ALQ120Q` × 52, 12 or 1 for a week, month or year in `ALQ120U`) × drinks per occasion (`ALQ130`, 1–95) × 14 g / 365. Zero if `ALQ120Q` = 0, or if frequency was missing because the participant reported fewer than 12 drinks in a lifetime and in the past year. From 2017–2018, the categorical `ALQ121` answers were assigned 365, 286, 182, 104, 52, 30, 12, 9, 4.5 and 1.5 occasions per year (approximate midpoints), and zero for "never in the last year" or never having drunk (`ALQ111` = 2). No alcohol: 0 g/day (no drinks in the past 12 months); heavy: > 42 g/day for men and > 28 g/day for women; non-heavy: any other positive intake. Participants who reported a drinking frequency but not the number of drinks per occasion were counted as non-heavy (assumed rule); other participants whose intake could not be computed were excluded.
- **Metabolic syndrome (NCEP ATP III; ≥ 3 of 5 components).** Waist > 102 cm (men) or > 88 cm (women); HDL cholesterol < 40 mg/dL (men) or < 50 mg/dL (women); triglycerides ≥ 150 mg/dL; blood pressure ≥ 130 mm Hg systolic or ≥ 85 mm Hg diastolic at the first available reading (assumed rule), or currently taking blood-pressure medicine (`BPQ050A`); glucose ≥ 100 mg/dL, or taking diabetes pills (`DIQ070`) or insulin (`DIQ050`). **Non-fasting values:** the fasting-subsample glucose (`LBXGLU`) and triglycerides (`LBXTR`) were used where present; otherwise the routine, mostly non-fasting serum chemistry values (`LBXSGL`, `LBXSTR`) were compared with the same fasting cut-offs. This is the overclassifying step. **Medication:** an answer of 1 counts as treated; any other or missing answer counts as untreated (assumed rule). **Missing components:** a component is present if any of its parts is present and otherwise absent if it was measured (for blood pressure, if either reading is available; assumed rule); otherwise it is unknown. Metabolic syndrome is classified only when all five components are known ("yes" with ≥ 3 present, otherwise "no"); participants with any unknown component are excluded (inferred rule).
- **Smoking.** Current smoker: ≥ 100 lifetime cigarettes and now smoking every day or some days; otherwise non-smoker, including participants with unknown status (assumed rule).
- **Fasting variant (Table S8c).** Morning fasting subsample with fasting glucose and triglycerides only and fasting weights; no non-fasting substitution.

### Rescaling factors and scenarios

Every scenario multiplies platelet counts from 2009–2010 onward by a factor and leaves earlier cycles unchanged. Because platelets enter the FIB-4 denominator, each rescaled FIB-4 equals the measured FIB-4 divided by the multiplier. Rescaling places post-2009 values on the pre-2009 scale.

- **Boundary-based rescaling.** The adult age- and sex-adjusted change at the 2007–2008 → 2009–2010 boundary was −9.606% (Table S5B), giving a multiplier of 1/(1 − 0.09606) = 1.10627. Both cycles were measured on the HMX analyzer according to the documentation (Table S2). This change is 86% of the pre/post difference below.
- **100% of the pre/post difference.** The adult age- and sex-adjusted pre/post difference (all cycles from 2009 versus all earlier cycles; −11.18%) gives ×1.12583 (95% CI of the multiplier {{MULT_CI}}).
- **Shares of the pre/post difference (25%, 50%, 75%).** A fraction *f* of the proportional decline is attributed to measurement: multiplier 1/(1 − *f* × 0.1118).
- **Children-based.** The children's (6–19 years) age- and sex-adjusted pre/post difference (−10.73%, ×1.1202), and cycle-specific factors equal to the ratio of the pre-2009 children's mean to each later cycle's children's mean (Table S7b).
- **Age-band.** Separate adult pre/post factors for 20–39, 40–59, 60–79 and ≥ 80 years (Table S7c). At the 2009 boundary itself no heterogeneity by age band was detected (Table S5A), so the uniform factor is primary.
- **Percentile-matched.** Post-2009 adult percentiles P5–P95 were mapped to the corresponding pre-2009 values; rescaled counts were interpolated linearly between these anchors, with the end multipliers applied outside P5–P95 (Table S7d).
- **Fixed** 5%, 8% and 15% declines are illustrative.

**Table S7a. All rescaling scenarios and the all-adult FIB-4 > 2.67 trend** (age-standardized, 1999–2002 to 2015–2018, percentage points; FIB-4 with age as recorded; the main scenarios with age capped at 80 are in main-text Table 3). Change without rescaling: {{S7A_RAW}} with AST/ALT as measured; {{S7A_RAWB}} with 2017–2018 AST/ALT converted. Attenuation: paired jackknife replicate weights.

\begingroup\scriptsize

{{S7A}}

\endgroup

Using the 95% confidence limits of the 100% multiplier changed the rescaled rise (measured chemistry) from 0.19 to 0.23 and 0.14 points (the two "100% scenario" limit rows).

**Table S7b. Children-based cycle-specific factors.** The pre-2009 children's mean here is the unweighted average of the five cycle means (297.3); Table S5D pools the cycles by weighted population (297.4).

\begingroup\footnotesize

{{S7B}}

\endgroup

**Table S7c. Adult age-band factors** (pre/post contrast, design df 153).

\begingroup\footnotesize

{{S7C}}

\endgroup

**Table S7d. Adult percentile anchors.**

\begingroup\footnotesize

{{S7D}}

\endgroup

**Additional rescaling scenarios.** *Partial recovery*: for all adults, 2009–2016 counts were multiplied by 1.10627 and 2017–2018 counts by 1.10627 × 237.65 / 244.77 = 1.0741 (adult weighted means of 2015–2016 and 2017–2018); for the Gopalkrishnan et al. analysis, the 2017–March 2020 files were multiplied by 1.10627 / (246.63 / 237.65) = 1.0660. *Reverse scale*: 1999–2008 counts were divided by 1.10627 and later counts left unchanged. *Group differences*: differences between increased consumers and other adults in the change without rescaling, rescaled change and attenuation were estimated within one set of jackknife replicates, so their covariance is kept (t on 99 df). *Ages 35–65*: a domain of the main Gopalkrishnan et al. cohort, threshold 2.67. *Reclassified band*: adults from 2009 onward with 2.67 < FIB-4 ≤ 2.67 × 1.10627 (Table S11). Multipliers derived from sample means are treated as fixed.

### Sensitivity analyses

**All adults: chemistry, age handling, endpoint and single boundary (Table S8a).** Converted chemistry applies the CDC crossover equations to 2017–2018 AST and ALT. Age cap: FIB-4 computed with age capped at 80 in every cycle (NHANES top-coded age at 85 until 2005–2006 and at 80 thereafter). Variance: paired stratified jackknife replicate weights within each period, periods independent. The main-text primary analysis is the age-capped row with converted chemistry: under the boundary-based rescaling the remaining rise was 0.54 (0.13 to 0.94), against 0.44 (0.04 to 0.84) with age as recorded and 0.35 (−0.04 to 0.74) with age capped and AST/ALT as measured. With age as recorded and the 2011–2014 endpoint it was 0.69 (0.25 to 1.12); with age capped, 0.79 (0.35 to 1.23; main-text Table 3). Across the single 2007–2008 to 2009–2010 boundary it was 0.35 (−0.24 to 0.95); the multiplier was estimated from these two cycles, so this is not independent evidence.

\begingroup\scriptsize

**Table S8a.** All adults ≥ 20, FIB-4 > 2.67, change in percentage points (95% CI).

{{S8A}}

\endgroup

**Lee et al.: pregnancy and age cap (Table S8b).** The original report does not state a pregnancy rule. The main analysis retains pregnant participants; the sensitivity analysis excludes them (n = {{LEE_N_PREG}}; pregnant: `RIDEXPRG` = 1, or `RIDPREG` = 1 in 1999–2002). Its intervals for the change with and without rescaling use Taylor linearization; the other columns of Table S8b use paired jackknife replicate weights. For the pregnancy-excluded analysis the paired interval for attenuation was not computed (only the point estimate is given).

\begingroup\scriptsize

**Table S8b.** Lee et al. groups, 1999–2002 to 2015–2018 change in FIB-4 > 2.67 (adjusted predictive margins, percentage points, 95% CI), boundary-based rescaling.

{{S8B}}

\endgroup

**Lee et al.: fasting subsample (Table S8c).** Metabolic syndrome was classified with fasting glucose and triglycerides only, in the morning fasting subsample with fasting weights (`WTSAF4YR` for 1999–2002, `WTSAF2YR`/2 thereafter); n = {{FAST_N}}. Because everyone in this subsample has fasting values, no inferred rule for non-fasting values is needed; the smaller sample makes the estimates less precise. Shares are shown only when the change without rescaling excluded zero.

\begingroup\scriptsize

**Table S8c.** Fasting subsample, 1999–2002 to 2015–2018 change (percentage points, 95% CI), boundary-based rescaling.

{{S8C}}

\endgroup

**Gopalkrishnan et al.: relative change.** The published report states that prevalence among increased consumers "more than doubled". Ratio of 2013–March 2020 to 1999–2004 prevalence (main analysis, AST/ALT as measured; eras are independent samples, so the CI is computed on the log scale from the two eras' variances): increased consumers {{GOP_RATIO_INC_RAW}} without rescaling and {{GOP_RATIO_INC_RES}} with the boundary-based rescaling; other adults {{GOP_RATIO_OTH_RAW}} and {{GOP_RATIO_OTH_RES}}.

**Gopalkrishnan et al.: hepatitis rule (Table S8d).** The main analysis excludes participants positive for hepatitis B surface antigen or HCV RNA (in 2003–2004, the surplus-sera RNA test, `SSHCVR_C`) and retains those with unknown status; the variant also excludes unknown status. The main rule gave counts closer to the published ones. In these groups the boundary-based and 100% scenarios gave identical results among increased consumers.

\begingroup\scriptsize

**Table S8d.** Gopalkrishnan et al. main analysis, 1999–2004 to 2013–March 2020 change in crude prevalence above the authors' FIB-4 cut-off (percentage points, 95% CI; paired jackknife, t on 99 df), boundary-based rescaling.

{{S8D}}

\endgroup

**Reproductions: selected sensitivity analyses (Table S8e).** The Lee et al. rows use converted 2017–2018 AST and ALT, or age capped at 80; the Gopalkrishnan et al. rows use eras ending in 2015–2018, as in the authors' supplement ({{GOP18_N_INC}} increased consumers and {{GOP18_N_OTH}} others; published {{GOP18_PUB_INC}} and {{GOP18_PUB_OTH}}). In that analysis the published values for other adults (1.5% to 2.7%) were not reproduced (ours {{GOP18_OTH_PREV}}).

\begingroup\scriptsize

**Table S8e.** Selected sensitivity analyses of the reproductions: change in FIB-4 > 2.67 prevalence (percentage points, 95% CI), boundary-based rescaling unless stated. Lee et al. rows use age as recorded.

| Analysis | Group | Change without rescaling | Rescaled change | Attenuation (share) |
|---|---|---|---|---|
{{S8E_LEE}}
{{S8E_GOP}}

Shares are given only when the change without rescaling excluded zero; values above 100% indicate a rescaled change below zero. —, not shown. With 100% of the pre/post difference (×1.126), attenuation in the Lee et al. main analysis were {{LEE_100}}.

\endgroup

**Table S8e (continued). Gopalkrishnan et al.: occasions per year assigned to the categorical 2017–March 2020 alcohol frequency answers.** Main analysis (upper ends), boundary-based rescaling, AST/ALT as measured. Midpoints: 365, 286, 182, 104, 52, 30, 12, 9, 4.5, 1.5; lower ends: 365, 260, 156, 104, 52, 24, 12, 7, 3, 1; upper ends: 365, 312, 208, 104, 52, 36, 12, 11, 6, 2 (for every day, nearly every day, 3–4 times a week, twice a week, once a week, 2–3 times a month, once a month, 7–11, 3–6 and 1–2 times a year). Only the 2017–March 2020 part of the last era changes. Counts are shown once per block. Paired jackknife, t on 99 df; conditional on the multiplier.

\begingroup\footnotesize

{{S8F}}

\endgroup

\newpage

## Table S9. Alternative explanations for the 2009–2010 platelet step

Expected signatures are approximate and several mechanisms could act together; the last column states relative compatibility with the observations, not exclusion. Normal or stable aminotransferases do not exclude advanced fibrosis, and a non-significant change in MPV does not establish that MPV was unchanged.

| Candidate | Expected effect on platelets | Expected in children? | Other expected signature | Compatibility with the observations |
|---|---|---|---|---|
| Rising alcohol-related or metabolic liver disease | Fall concentrated in the low tail | Little | Gradual change; AST/ALT may rise | Less compatible: whole distribution shifted, similar in children, adult AST/ALT unchanged |
| Obesity, iron deficiency | Rise | Partly | Gradual | Less compatible: wrong direction |
| Antiplatelet drugs, statins | Little change in count | Little | — | Less compatible |
| 2009 H1N1 influenza | Short-lived fall | Yes | Transient | Less compatible: lower level persisted |
| EDTA-dependent pseudothrombocytopenia | Fall in about 0.1% of people (ref. 29) | Yes | Clumping flags; WBC rise | Less compatible: too rare; WBC did not rise in adults |
| Specimen storage or delay | Fall with MPV rise | Yes | MPV rise | Less compatible: MPV change small and uncertain (+1.3%, CI includes zero) |
| Change in tube or dilution | Small fall in all counts | Yes | RBC fall similar to platelets; hemoglobin may fall | Partly compatible: small RBC fall, hemoglobin change uncertain |
| Change in platelet calibration or counting | Proportional fall, MPV little changed | Yes | Platelet-specific; concentrated at one boundary | Most compatible, but undocumented (hypothesis) |
| Real population change or sampling | Variable | Not necessarily equal | Composition change | Less compatible: standardization changed the step by ≤ 0.3 points; similar in every age band and in both sexes |

MPV, mean platelet volume; RBC, red blood cells; WBC, white blood cells.

\newpage

## Table S10. Other platelet-based scores in all adults

**Table S10.** Other platelet-based score categories, all adults ≥ 20, age-standardized: change from 1999–2002 to 2015–2018 in the prevalence of platelet-based score categories (percentage points, 95% CI), with laboratory values as measured and with 2017–2018 AST, ALT, albumin and GGT converted to the earlier method.

{{S10}}

APRI uses an AST upper limit of normal of 40 U/L. FIB-4 rows use age as recorded; with age capped at 80, see main-text Table 3. Modified NFS uses self-reported diabetes or borderline diabetes in place of impaired fasting glucose. CIs are conditional on each multiplier; for FIB-4 > 2.67, the boundary-based rows including the multiplier's sampling uncertainty are in Table S15. With converted chemistry, the rise in APRI > 1.0 was small and imprecise even without rescaling. APRI, Forns and NFS were not derived in unselected adults and are exploratory. Forns uses total cholesterol from the lipid files, which were not affected by the 2017–2018 chemistry change.

\newpage

## Table S11. Adults reclassified by the boundary-based rescaling

The boundary-based rescaling divides every FIB-4 from 2009 onward by 1.10627, so adults with 2.67 < FIB-4 ≤ 2.954 move below the threshold. **Tables S11a and S11b use AST and ALT as measured.** Percentages in Table S11b have logit-scale (bounded) intervals. Converting 2017–2018 AST and ALT changes only the 2017–2018 row and the pooled profile; the chemistry-adjusted values are in Table S11c. Age capping does not affect this table, because NHANES top-coded age at 80 from 2007–2008. The profile is descriptive: the band is defined by FIB-4, so its characteristics reflect that selection. Survey-weighted estimates (95% CI); per-cycle estimates use each cycle's design (df 15–17); the pooled 2009–2018 profile uses strata nested in cycle (df 78). Medians with survey quantile CIs. Alcohol categories as in Lee et al.

**Table S11a.** Adults in the reclassified band, by cycle.

{{S11A}}

**Table S11b.** Characteristics, pooled 2009–2018.

{{S11B}}


**Table S11c.** Reclassified band with 2017–2018 AST and ALT chemistry-adjusted (main analysis); 2009–2016 rows are unchanged from Table S11a.

{{S11C}}

\newpage

## Table S12. Platelet percentiles near the FIB-4 threshold

Ratio of survey-weighted platelet percentiles, 2009–2010 / 2007–2008 (95% CI), with the percentiles (×10⁹/L) below. Age × AST / √ALT is the part of FIB-4 that does not involve platelets (2007–2010 chemistry is unaffected by the 2017–2018 conversion); its top tenth is defined within each cycle and contained 78% of the adults reclassified by the boundary-based rescaling (Table S11). Variance of each log ratio is the sum of the jackknife variances of the two independent cycles; t on 32 df. The top tenth is defined with ≥ at the weighted 90th percentile; with >, one fewer person per cycle is included and the P5 ratio in the last row becomes {{S12_STRICT_P5}}, within its CI.

{{S12}}

## Table S13. FIB-4 > 2.67 by two-year cycle and by age band, with within-era trends

All adults ≥ 20 years, FIB-4 with age capped at 80 in every cycle (unchanged from 2007–2008 onward, when NHANES already top-coded age at 80).

**A. By two-year cycle.** Prevalence age-standardized to the pooled 1999–2018 distribution (%, 95% CI; 2-year examination weights; jackknife within cycle, t on cycle design df). Chemistry adjustment changes only 2017–2018. Boundary-based rescaling multiplies platelet counts from 2009 onward by 1.10627.

\begingroup\footnotesize

{{S13A}}

\endgroup

**B. Within age bands.** Crude prevalence within each band, chemistry-adjusted; change between periods (percentage points, 95% CI; paired jackknife, t on summed df). The age-standardized all-adult change is the weighted sum of the band changes (standard shares 37%, 38%, 21% and 4%).

\begingroup\footnotesize

{{S13B}}

\endgroup

**C. Linear trend within each era.** Least-squares slope of the age-standardized cycle prevalences (panel A) on cycle start year, within 1999–2008 and within 2009–2018 (five cycles each). Cycles are independent samples, so the variance of the slope combines the cycle variances; t on Satterthwaite df. Rescaling does not change 1999–2008.

\begingroup\footnotesize

{{S13T}}

\endgroup

**D. Contribution of adults aged 60 and older.** Each age band's change weighted by its share of the standard population (the four bands add up to the age-standardized change).

\begingroup\footnotesize

{{S13G}}

\endgroup

## Table S14. Assumed measurement-related decline needed for a given attenuation, with 95% CIs

All adults, 1999–2002 to 2015–2018, age-standardized FIB-4 > 2.67, age capped at 80. Counts from 2009 onward are multiplied by 1/(1 − *d*) for an assumed measurement-related decline *d*. The point value is read from a grid of *d* in steps of 0.005 percentage points on a step-shaped curve. The 95% CI for the decline is the set of declines, on a grid of 0.1 percentage points from 0% to 13%, at which the target share lies inside the paired jackknife 95% CI for the share attenuated (test inversion); "> 13, beyond the range evaluated" means that the target share was still inside the CI at the largest decline evaluated (13%), so the upper limit was not determined; it is not an unbounded interval. The boundary-based rescaling corresponds to *d* = 9.6% (86% of the pre/post difference of 11.18%; shares of the pre/post difference use the unrounded 11.177%) and attenuates the rise by 68% (chemistry-adjusted) or 72% (as measured); the 75% targets need a decline larger than the observed 9.6% fall.

\begingroup\footnotesize

{{S14}}

\endgroup

\newpage

## Table S15. Boundary-based rescaling with the multiplier's sampling uncertainty

The boundary-based multiplier is exp(−b), where b is the adult age- and sex-adjusted log change from 2007–2008 to 2009–2010 (b = −0.1010, SE 0.0084, 32 df; multiplier 1.106, 95% range of draws 1.088 to 1.125). These two cycles are independent samples from the contrast periods (1999–2002 and 2015–2018; 1999–2004 and 2013–March 2020), so the total variance is the conditional paired-jackknife variance plus the variance of the contrast over 4,000 multiplier draws (t with 32 df). Total CIs use t on the conditional design df. The conditional variance is evaluated at the point multiplier; Table S16 shows that re-evaluating it across the multiplier draws changes the total standard errors by less than 1%. Not propagated for the Lee et al. margins. All-adult rows use age capped at 80; with age as recorded and chemistry adjustment, the rescaled change was 0.44 (conditional 0.04 to 0.84; total 0.00 to 0.87). Percentage points (95% CI).

\begingroup\footnotesize

{{S15}}

\endgroup

**Table S15 (continued). Uncertainty of the chemistry crossover equations.** All adults, chemistry-adjusted, 1999–2002 to 2015–2018, age capped at 80. The four published coefficients (AST slope 1.018, 95% CI 1.003 to 1.034, intercept 3.762, 3.409 to 4.115; ALT slope 1.013, 1.002 to 1.024, intercept 2.688, 2.443 to 2.934) were drawn independently from normal distributions matching their CIs (2,000 draws), which ignores their correlation because it is not published; the effect of this on the FIB-4 contrast is not known; the variance over draws was added to the conditional variance. Percentage points.

{{S15B}}

With converted 2017–March 2020 AST and ALT (Gopalkrishnan et al., same design, conditional on the multiplier): increased alcohol use {{GOPCONV_INC_RAW}} without and {{GOPCONV_INC_RES}} with rescaling, attenuation {{GOPCONV_INC_ATT}}; other adults {{GOPCONV_OTH_RAW}} and {{GOPCONV_OTH_RES}}, attenuation {{GOPCONV_OTH_ATT}}; difference in attenuation {{GOPCONV_DIFF}}.

\newpage

## Table S16. Audit of survey design, degrees of freedom and multiplier variance

**A. Design construction and degrees of freedom.** "Analytic design": jackknife replicates built from the analytic sample in each period (as reported). "Full design": replicates built from all examined participants in the period, with the analytic sample as a domain. df: primary sampling units minus strata in the periods compared ("summed", as reported) and in the later period only. Attenuation depends only on the later period, because rescaling leaves the earlier period unchanged. Half-widths of 95% CIs in percentage points (share in %).

\begingroup\footnotesize

{{S16A}}

\endgroup

**B. Conditional variance across the multiplier distribution (Table S15).** All adults, 1999–2002 to 2015–2018, age capped at 80. Conditional (paired-jackknife) standard errors were re-evaluated at 22 multipliers spanning the 4,000 multiplier draws and interpolated to each draw. "Total, as reported" adds the multiplier variance to the conditional variance at the point multiplier, as in Table S15; "total, full" uses the mean conditional variance over draws (law of total variance). In this table both totals use the multiplier variance interpolated from the 22 multipliers, so they can differ from Table S15 in the third decimal.

\begingroup\footnotesize

{{S16B}}

\endgroup

\newpage

## Table S17. Scripts producing each table and figure

Scripts are in `scripts/`; each writes only to its own `results/` folder, and `make` with the target shown reruns that step, including its lettered sub-steps (for example, `make step20` runs 20 and 20b–20f). Supplementary tables are assembled from the result files by `paper/build_supplement.py`, which checks each value against its source, and figures by `paper/make_figures.py`; `make paper` runs both.

| Output | Make target(s) | Main script(s) |
|---|---|---|
| Table S1 (files, checksums) | download | `01_download_nhanes.py`, `09a_download_additional_data.py` |
| Figure 1; Table 2; Tables S3, S5A–E | step02, step04, step06, step07, step15, step19, step25 | `02_platelet_means.py`, `04_percentiles.py`, `06_standardisation.py`, `07_cbc_controls.py`, `15_cycle_boundaries.R`, `19_platelet_discontinuity_extras.R`, `19b_platelet_random_effects.R`, `25_prepandemic_platelets.R` |
| Tables S5F–H (platelet-free part of FIB-4, simultaneous CIs and cycle-level models, season and sampling units); percentile ratios (S12); AST/ALT at the boundary | step19, step10 | `19c_platelet_step_robustness.R`, `10_ast_alt.py` |
| Table 1; Tables S6A–B | step18 | `18_study_population_table1.R` |
| Table S4 (participant flow); S4B | step23 | `23_population_flow.py`, `23b_completeness_by_cycle.R` |
| Rescaling factors (Tables S7a–d) | step08 | `08_correction_factors.py` |
| Figure 2A, 2C; Table 3; Tables S13–S14 | step20 | `20b_primary_age_capped.R` (primary analysis) |
| Figure 2B; ages 35–65 in Table 3 | step20 | `20e_ages_35_65.R` |
| Tables S15 (multiplier and crossover-equation uncertainty) and S16 (design audit) | step20 | `20d_uncertainty_and_audit.R` |
| Reclassified adults (Tables S11a–c); scenarios with age as recorded | step20 | `20c_scenarios_age_as_recorded.R` |
| Table S18 (liver stiffness) | step20 | `20f_elastography.R` (elastography file downloaded by `01_download_nhanes.py`) |
| All-adult sensitivity analyses (Table S8a), other scores (S10) | step13, step14, step20 | `13_whole_population_age_standardized.R`, `14b_four_score_paired_ci.R`, `20_fib4_sensitivity_analysis.R` |
| Lee et al. reproduction (Tables S6E, S8b–c) | step09, step11, step12, step21, step22 | `09c_build_population.py`, `09d_reproduce_fib4.R`, `11c_fib4_adjusted_margins.R`, `12b_adjusted_replicate_ci_diagnostic.R`, `21_lee_logit_cis.R`, `22_lee_fasting_paired_jkn.R` |
| Lee et al. standardized comparison (Table S6F) | step21 | `21b_lee_standardized.R` |
| Gopalkrishnan et al. reproduction (Table 4; Tables S6C–D, S8d–e) | step17, step24, step25, step20 | `17a_gopalkrishnan_main_prepare.py`, `17b_gopalkrishnan_main_survey.R`, `17c_gopalkrishnan_sensitivity.R`, `24_gopalkrishnan_age45_logit_ci.R`, `25b_gopalkrishnan_partial_recovery.R`, `20d_uncertainty_and_audit.R` |

\newpage

## Table S18. Liver stiffness in 2017–2018 by FIB-4 group

Adults ≥ 20 years in the 2017–2018 FIB-4 analysis with a complete elastography exam (`LUAXSTAT` = 1: fasting ≥ 3 hours, ≥ 10 valid measurements, interquartile range/median < 30%). FIB-4 with age capped at 80. Groups: A, FIB-4 ≤ 2.67; B, 2.67 < FIB-4 ≤ 2.954, the band that the boundary-based rescaling (÷ 1.10627) moves below the threshold; C, FIB-4 > 2.954. 2-year examination weights; single-cycle design (df 15). Medians with survey quantile CIs; other rows % or mean (95% CI); percentages and adjusted margins have logit-scale intervals, which stay between 0% and 100%, and differences have symmetric intervals. Diabetes: told by a doctor (`DIQ010` = 1). Heavy alcohol: Lee et al. definition. Cut-offs: 9.7 kPa (advanced fibrosis) and 13.6 kPa (cirrhosis) in NAFLD (main-text ref. 22), and 8.0 kPa, a commonly used level below which advanced fibrosis is unlikely. Because B lies between A and C on FIB-4, some difference from C is expected; the comparison cannot establish which platelet scale is correct. This is an exploratory characterization: group B was older than group A (mean 71 against 47 years), so the age-adjusted margins partly rely on the model; the share with a complete exam differed between groups (first rows), which may introduce selection; and with AST and ALT as measured, group B had only {{S18_MEAS_B_N}} adults with complete exams and an adjusted prevalence of ≥ 9.7 kPa of {{S18_MEAS_B}}%. The intervals for group B are compatible with a clinically meaningful excess over group A.

**A. Chemistry-adjusted AST and ALT (main).**

\begingroup\footnotesize

{{S18A}}

\endgroup

**B. Age- and sex-adjusted predictive margins** (survey logistic model with group, natural spline of age with 3 df, and sex; margins averaged over all adults with a complete exam; paired jackknife contrasts; t on 15 df). Percent.

\begingroup\footnotesize

{{S18B}}

\endgroup

**C. AST and ALT as measured** (groups re-defined with measured values).

\begingroup\footnotesize

{{S18C}}

\endgroup

\newpage

## STROBE checklist (cross-sectional studies)

Sections refer to the main manuscript unless marked "Suppl.".

\begingroup\footnotesize

| Item | No. | Recommendation (abridged) | Where reported |
|----------------|----|----------------------------------------------|----------------------------------------|
| Title and abstract | 1 | (a) Study design in title or abstract; (b) informative, balanced summary | Title; Abstract, Methods ("serial cross-sectional study", NHANES cycles 1999–2018) |
| Background/rationale | 2 | Scientific background and rationale | Introduction, paragraphs 1–2 |
| Objectives | 3 | Specific objectives, including hypotheses | Introduction, paragraph 3 |
| Study design | 4 | Key elements of design early in the paper | Methods: Data; Introduction, paragraph 3 (post hoc design) |
| Setting | 5 | Setting, locations, periods of recruitment and data collection | Methods: Data; Reproduction of Gopalkrishnan et al. (2017–March 2020 files) |
| Participants | 6 | Eligibility criteria and selection of participants | Methods: All adults; Reproduction of Gopalkrishnan et al.; Suppl. Tables S4 and S6 |
| Variables | 7 | Outcomes, exposures, predictors, confounders, effect modifiers | Methods: Characterizing the step; Counterfactual rescaling; All adults; Reproduction of Gopalkrishnan et al.; Other scores |
| Data sources/measurement | 8 | Sources of data and measurement methods; comparability across groups | Methods: Data; Documented laboratory history; 2017–2018 chemistry adjustment; Suppl. Tables S1–S2 |
| Bias | 9 | Efforts to address potential sources of bias | Methods: Counterfactual rescaling; 2017–2018 chemistry adjustment; Statistics; Suppl. methods: Statistical methods; Discussion, paragraph 5 (limitations) |
| Study size | 10 | How the study size was arrived at | Results: Participants; Table 1; Suppl. Table S4 (all eligible participants; no sample-size calculation) |
| Quantitative variables | 11 | Handling of quantitative variables; groupings chosen | Methods: All adults (age cap, age bands); Reproduction of Gopalkrishnan et al. (alcohol and FIB-4 thresholds); Other scores |
| Statistical methods | 12 | (a) Methods incl. confounding control; (b) subgroups and interactions; (c) missing data; (d) sampling strategy; (e) sensitivity analyses | (a) Methods: Statistics; Characterizing the step; Suppl. methods: Statistical methods; (b) Methods: Characterizing the step; All adults (age bands); Reproduction of Gopalkrishnan et al. (ages 35–65); Suppl. Tables S5A, S5E, S8e, S13B; (c) complete-case: Methods (complete FIB-4 components), Suppl. Table S4 and S4B; (d) Methods: Statistics; Suppl. methods: Statistical methods (weights, strata, PSUs, replicate weights); (e) Methods: Counterfactual rescaling, 2017–2018 chemistry adjustment, All adults; Suppl. methods |
| Participants | 13 | (a) Numbers at each stage; (b) reasons for non-participation; (c) flow diagram | Results: Participants; Suppl. Table S4 (tabular flow) |
| Descriptive data | 14 | (a) Characteristics of participants; (b) missing data per variable | Table 1; Suppl. Table S6; (b) Suppl. Table S4 (exclusions for missing data) |
| Outcome data | 15 | Numbers of outcome events or summary measures | Results: FIB-4 > 2.67 in all adults; Table 1; Tables 3–4; Suppl. Tables S6C, S11 |
| Main results | 16 | (a) Unadjusted and adjusted estimates with precision; (b) category boundaries; (c) absolute risk | Results; Tables 2–4; Figures 1–2; (b) Methods (thresholds, age bands); (c) changes reported in percentage points |
| Other analyses | 17 | Subgroups, interactions, sensitivity analyses | Results (sensitivity analyses, other blood counts, other scores); Suppl. Tables S3, S5, S7–S8, S10–S15, S18 |
| Key results | 18 | Summarize key results with reference to objectives | Discussion, paragraph 1 |
| Limitations | 19 | Sources of bias or imprecision; direction and magnitude | Discussion, paragraph 5 (limitations) |
| Interpretation | 20 | Cautious overall interpretation | Discussion, paragraphs 2–4 and 6; Suppl. Table S9 |
| Generalizability | 21 | External validity | Discussion, paragraphs 5 and 6 |
| Funding | 22 | Funding source and role of funders | Declarations: Funding |

\endgroup
