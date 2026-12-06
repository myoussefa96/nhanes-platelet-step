# NHANES platelet step

Analysis code for the paper *An unexplained 10% fall in NHANES platelet counts in 2009–2010 can inflate trends in platelet-based fibrosis scores*.

Mean platelet counts in NHANES fall by about 10% between the 2007–2008 and 2009–2010 cycles. The fall is seen in adults and children and at every age, and it is not explained by the other blood counts. FIB-4 and other fibrosis scores divide by the platelet count, so the fall raises the share of people with high scores. This repository measures the fall, corrects for it under several assumptions, and shows how much of the published rise in high FIB-4 it explains. It also reproduces two published NHANES trend analyses (Lee et al.; Gopalkrishnan et al.) and applies the same correction to them.

The cause of the fall is not known. The correction is a sensitivity analysis, not a claim that the fall is a measurement error.

## Requirements

- **Python 3.11 or later**, run through [uv](https://docs.astral.sh/uv/). Each Python script lists its own packages at the top (pandas, numpy, matplotlib, scipy, statsmodels and, for downloads, requests), and `uv run` installs them.
- **R 4.3 or later** with the packages `survey` and `metafor` (`splines` comes with R). The results in this repository were made with R 4.5.2, survey 4.4-8 and metafor 4.8.
- **GNU make**.
- About 2 GB of disk space for the raw data, and 8–16 GB of RAM for the paired replicate-weight steps (12b, 14b, 22).

## Data

All data are public NHANES files from the CDC, years 1999–2018, plus the 2017–March 2020 pre-pandemic files.

```
make download
```

This fetches the 1999–2018 files into `nhanes_data/raw/<year>/`. The pre-pandemic files (`P_DEMO`, `P_ALQ`, `P_BIOPRO`, `P_CBC`, `P_HEPBD`, `P_HEPC`) are used only by Steps 17 and 25. Download them from the CDC's 2017–March 2020 page into `nhanes_data/raw/2017P/`.

The raw data and the participant-level files that the scripts make are not tracked by git. Everything under `results/` that is tracked is aggregated output.

## Running

```
make            # every step, in order
make step13     # one step
make check      # list result files that differ from the committed versions
```

Run without `-j`: later steps read the results of earlier ones.

**One manual step.** Step 09c builds the Lee et al. cohort. Lee et al. did not publish every exclusion rule, so some rules are inferred. The script refuses to run until you have read those rules and pass `--approve-candidate-rules`:

```
uv run scripts/09c_build_population.py --approve-candidate-rules
uv run scripts/09c_build_population.py --approve-candidate-rules --scenario fasting   # Step 22 only
```

The Makefile does not pass this flag for you.

## Steps

| Step | What it does | Paper |
|---|---|---|
| 01, 09a | Download the CDC files | |
| 02–04 | Platelet means and percentiles by cycle, adults and children | Figure 1A |
| 05, 05b | Breakpoint search; check against the R `survey` package | |
| 06 | Age/sex-standardised platelet means | |
| 07 | Other blood counts (haemoglobin, white cells, MPV and so on) by cycle | Figure 1C |
| 08 | Correction factors: the primary one (×1.106 from 2009, the size of the adult 2007–08 → 2009–10 step) and the alternatives | Tables S7b–S7d |
| 09b–09e | Harmonise variables; build the Lee et al. cohort; reproduce their FIB-4 results | |
| 10 | AST and ALT by cycle | |
| 11a–11c | FIB-4 under each correction scenario; unadjusted and adjusted margins | Figure S1 |
| 12, 12b | Change in high FIB-4 from 1999–2002 to 2015–2018, with paired replicate-weight CIs; `12b cap80` caps age at 80 | Table 2A, Table S8B |
| 13 | All adults: age-standardised high-FIB-4 prevalence and the share of the rise removed by the correction | Figure 2, Table S7a |
| 14a, 14b | Four scores (FIB-4, APRI, NFS, Forns) | Table 3 |
| 15 | Change at every cycle boundary, adults and children | Figure 1B, Table S5B |
| 16a–16c | Gopalkrishnan et al., 1999–2018 cohort, and the correction applied to it | |
| 17a, 17b | Gopalkrishnan et al. main analysis, 1999–March 2020 | Table 2B, Tables S4, S6C, S8D |
| 17c | Gopalkrishnan et al.: difference between drinking groups, ages 35–65, other alcohol-frequency values, cohort characteristics, converted 2017–March 2020 chemistry | Table 4, Tables S6D, S8e |
| 18 | Study population tables (`18 … lee`, `18 … gop` for the two published cohorts) | Table 1, Tables S6A/S6B |
| 19, 19b | Platelet step: age bands, all blood counts at every boundary, prediction interval and random cycle-effect model | Tables S3, S5A, S5C |
| 19c | Platelet step robustness: percentile ratios, AST/ALT at the boundary, platelet-free part of FIB-4, simultaneous CIs and cycle-level models, season, pregnancy and sampling units | Tables S5F–H, S12 |
| 20 | FIB-4 sensitivity analyses: single boundary, age capping, finer standardisation, other endpoints | Table S8A |
| **20b** | **Primary analysis**: all adults, age capped at 80 in every cycle; by period and cycle, decline needed for 25/50/75% attenuation, age bands | Figure 2A, 2C, Table 3, Tables S13–S14 |
| 20c | All adults with age as recorded: partial recovery, reverse scale, reclassified band, decline needed | Table S11 |
| 20d | Uncertainty of the multiplier and of the CDC chemistry equations; survey-design audit | Tables S15–S16 |
| 20e | Adults aged 35–65 | Figure 2B, Table 3 |
| 20f | 2017–2018 liver stiffness by FIB-4 group (exploratory) | Table S18 |
| 21 | Logit CIs for the Lee et al. group margins | Figure S1 |
| 21b | Lee et al. groups standardized to one common population | Table S6F |
| 22 | Lee et al. fasting subsample | Table S8C |
| 23 | Participant flow for every cohort, by period | Table S4 |
| 23b | Completeness by two-year cycle | Table S4B |
| 24 | Gopalkrishnan et al., age > 45, with logit CIs | Table S6C |
| 25 | Adult platelets in the 2017–March 2020 files against 2015–2016 | |
| 25b | Gopalkrishnan et al. with the partial recovery of counts in 2017–March 2020 | |

Each step writes to `results/<step>_<name>/`; lettered sub-steps (19c, 20b–20f and so on) have their own folders and run with their parent step (`make step20` runs 20 and 20b–20f). Most folders contain a methods or notes file that describes the design choices.

## Methods in brief

- **Survey design.** All estimates use the NHANES strata, PSUs and MEC weights. Pooled weights follow NCHS rules (1999–2002 uses `WTMEC4YR`). Strata with one PSU use `survey.lonely.psu = "adjust"`.
- **Confidence intervals.** These use *t* on the design degrees of freedom. Differences between periods, and the share of a change removed by the correction, use paired jackknife replicate weights, so the corrected and uncorrected estimates share one variance calculation.
- **Correction.** Platelet counts from 2009–2010 onward are multiplied by a factor, then the scores are recomputed. The primary factor (1.106) equals the adult 2007–08 → 2009–10 step. The other factors assume that 0–100% of the step is unrelated to liver disease.
- **SAS zeros.** SAS transport files store zero as about 5 × 10⁻⁷⁹, so weights are tested with `≥ 1e-70`, not `> 0`.

## Layout

```
scripts/       analysis code, numbered by step
results/       aggregated outputs, one folder per step
literature/    extraction table for the two reanalysed papers
nhanes_data/   raw CDC files (not tracked)
Makefile       runs the steps in order
```

## Licence and citation

The code is released under the [MIT licence](LICENSE). To cite this work, see [CITATION.cff](CITATION.cff) (GitHub shows it as "Cite this repository").
