# NHANES platelet step

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25025036.svg)](https://doi.org/10.5281/zenodo.25025036)

Analysis code for the paper *The rise in high Fibrosis-4 prevalence among American adults is sensitive to a 2009–2010 fall in survey platelet counts*.

Mean platelet counts in NHANES fell by about 10% between the 2007–2008 and 2009–2010 cycles, by a similar amount in adults and children, without change in adult AST or ALT and without explanation in the survey documentation. FIB-4 and related fibrosis scores treat a lower platelet count as worse liver disease, so a shift in measured platelets changes the estimated prevalence of high scores. This repository characterizes the step and estimates how sensitive trends in high FIB-4 are to hypothetical rescaling of platelet counts from 2009 onward. It also approximately reproduces two published NHANES trend analyses (Gopalkrishnan et al., the worked example in the paper; and Lee et al., in the supplement).

The cause of the step is not known. Rescaling is a counterfactual sensitivity analysis, not a validated calibration or an estimate of measurement error.

## Requirements

- **Python 3.11 or later**, run through [uv](https://docs.astral.sh/uv/). Each Python script lists its packages at the top, and `uv run` installs them. Package resolution is fixed to 7 December 2026 (`exclude-newer` in each script), so a later run gets the same versions. The committed results were made with slightly earlier versions; rerunning the Python steps with the fixed versions reproduces them to floating-point rounding (differences below 10⁻¹¹), except one weighted 90th percentile of platelets in Step 10 (2009–2010: 320.0 against 319.8) that depends on how tied values are sorted and is not used in the paper.
- **R 4.5.2** with `survey`, `metafor` and `haven`. [`R_packages.txt`](R_packages.txt) lists the exact versions of these packages and their dependencies used for the current results.
- **GNU make**.
- About 2 GB of disk space for the raw data, and 8–16 GB of RAM for the paired replicate-weight steps (12b, 14b, 22).

## Data

All data are public NHANES files from the CDC: 1999–2018 and the 2017–March 2020 prepandemic files.

```
make download
```

This fetches the files into `nhanes_data/raw/<cycle>/` (`2017P/` for the prepandemic files). Their SHA-256 checksums are listed in Supplementary Table S1 and checked by `make paper`.

The raw data and the participant-level files that the scripts make are not tracked by git. Everything under `results/` that is tracked is aggregated output.

## Running

```
make            # every analysis step, in order
make step20     # one step with its lettered sub-steps (20, 20b-20f)
make paper      # supplement and Figures 1-2, built from results/ into paper/build/
make check      # list result files that differ from the committed versions
```

Run without `-j`: later steps read the results of earlier ones.

**One manual step.** Step 09c builds the Lee et al. cohort. Lee et al. did not publish every exclusion rule, so some rules are inferred. The script refuses to run until you have read those rules and pass `--approve-candidate-rules`:

```
uv run scripts/09c_build_population.py --approve-candidate-rules
uv run scripts/09c_build_population.py --approve-candidate-rules --scenario fasting   # Step 22 only
```

The Makefile does not pass this flag for you.

## Paper → code

| Paper item | Step(s) |
|---|---|
| Table 1; Supplementary Tables S6A–B | 18 |
| Table 2; Figure 1; Supplementary Tables S3, S5A–E | 02, 04, 06, 07, 15, 19, 19b, 25 |
| Table 3; Figure 2A, 2C; Supplementary Tables S13–S14 | 20b (ages 35–65: 20e) |
| Figure 2B | 20e |
| Table 4 (Gopalkrishnan et al.); Supplementary Tables S6C–D, S8d–e | 17a–17c, 24, 25b, 20d |
| Supplementary Table S1 (files and checksums) | 01, 09a |
| Supplementary Table S4 (participant flow and completeness) | 23, 23b |
| Supplementary Tables S5F–H, S12 (robustness of the step) | 19c, 10 |
| Supplementary Tables S6E, S8b–c (Lee et al. reproduction) | 09c, 09d, 11c, 12b, 21, 22 |
| Supplementary Table S6F (Lee et al., standardized) | 21b |
| Supplementary Tables S7a–d (rescaling factors) | 08 |
| Supplementary Tables S8a, S10 (all-adult sensitivity, other scores) | 13, 14b, 20 |
| Supplementary Table S11 (adults reclassified by rescaling) | 20c |
| Supplementary Tables S15–S16 (uncertainty, design audit) | 20d |
| Supplementary Table S18 (liver stiffness) | 20f |

Supplementary Table S17 gives the same map by script.

## Steps

| Step | What it does |
|---|---|
| 01, 09a | Download the CDC files |
| 02–04 | Platelet means and percentiles by cycle, adults and children; check against published CDC figures |
| 05, 05b | Breakpoint search; check against the R `survey` package |
| 06 | Age- and sex-standardised platelet means |
| 07 | Other blood counts (haemoglobin, white cells, MPV and so on) by cycle |
| 08 | Rescaling factors: the boundary-based factor (×1.106 from 2009, the adult 2007–08 → 2009–10 step) and the alternatives |
| 09b–09e | Harmonise variables; build the Lee et al. cohort; reproduce their FIB-4 results |
| 10 | AST and ALT by cycle |
| 11a–11c | FIB-4 under each rescaling scenario; unadjusted and adjusted margins (Lee et al. groups) |
| 12, 12b | Lee et al. groups: change from 1999–2002 to 2015–2018 with paired replicate-weight CIs; `12b cap80` caps age at 80 |
| 13 | All adults, age as recorded: age-standardised prevalence of FIB-4 > 2.67 and attenuation under rescaling; `13_validate_course_project.py` compares it with an earlier benchmark |
| 14a, 14b | Other platelet-based scores (APRI, NFS, Forns) |
| 15 | Change at every cycle boundary, adults and children |
| 16a–16c | Gopalkrishnan et al., 1999–2018 cohort (earlier version of the worked example) |
| 17a–17c | Gopalkrishnan et al., 1999–March 2020 (worked example): cohort, prevalence, difference between drinking groups, sensitivity analyses |
| 18 | Study population tables (all adults and the two published cohorts) |
| 19, 19b, 19c | Platelet step: age bands, all blood counts at every boundary, random cycle-effect model; robustness (percentiles, platelet-free part of FIB-4, simultaneous CIs, season, pregnancy, sampling units) |
| 20 | All adults: sensitivity analyses (single boundary, age capping, finer standardisation, other endpoints) |
| **20b** | **Primary analysis**: all adults, age capped at 80 in every cycle; by period and cycle; decline needed for 25/50/75% attenuation; age bands |
| 20c | All adults with age as recorded: further scenarios and the adults reclassified by rescaling |
| 20d | Uncertainty of the multiplier and of the CDC chemistry equations; survey-design audit |
| 20e | Adults aged 35–65 |
| 20f | 2017–2018 liver stiffness by FIB-4 group (exploratory) |
| 21, 21b | Lee et al.: logit CIs for the group margins; groups standardized to one common population |
| 22 | Lee et al.: fasting subsample |
| 23, 23b | Participant flow for every cohort; completeness by two-year cycle |
| 24 | Gopalkrishnan et al., age > 45, with logit CIs |
| 25, 25b | Adult platelets in the 2017–March 2020 files; Gopalkrishnan et al. with the partial recovery of counts |

Each step writes only to `results/<step>_<name>/`, and most folders contain a methods or notes file that describes the design choices. Lettered sub-steps run with their parent step.

## Methods in brief

- **Survey design.** All estimates use the NHANES strata, PSUs and MEC weights. Pooled weights follow NCHS rules (1999–2002 uses `WTMEC4YR`). Strata with one PSU use `survey.lonely.psu = "adjust"`.
- **Confidence intervals.** These use *t* on the design degrees of freedom. Rescaled and unrescaled estimates come from the same participants, so attenuation and differences between groups use paired jackknife replicate weights.
- **Rescaling.** Platelet counts from 2009–2010 onward are multiplied by 1/(1 − *d*) for assumed measurement-related declines *d* from 0% to 13% (the sensitivity curve, the main result), or by fixed scenario factors such as the boundary-based ×1.106. Scores are then recomputed.
- **Chemistry.** 2017–2018 AST and ALT are converted to the earlier scale with the published CDC crossover equations in the primary analysis; results with values as measured are reported alongside.
- **SAS zeros.** SAS transport files store zero as about 5 × 10⁻⁷⁹, so weights are tested with `≥ 1e-70`, not `> 0`.

## Layout

```
scripts/        analysis code, numbered by step
results/        aggregated outputs, one folder per step
paper/          builds the supplement and Figures 1-2 from results/ (make paper)
  inputs/       recorded download checksums used by Supplementary Table S1
literature/     extraction table and published estimates for the two reanalysed papers
nhanes_data/    raw CDC files (not tracked)
R_packages.txt  exact R package versions
Makefile        runs the steps in order
```

## Licence and citation

The code is released under the [MIT licence](LICENSE). To cite this work, see [CITATION.cff](CITATION.cff) (GitHub shows it as "Cite this repository").
