Step 20c: all adults, age as recorded: further scenarios, reclassified band, by-cycle prevalence, decline needed.
Code: scripts/20c_scenarios_age_as_recorded.R (make step20). Nothing in earlier steps is modified.
All rescalings are hypothetical sensitivity analyses, not CDC calibrations.
Check: Step 13, all adults, measured, boundary_86 reproduced to 1e-8: raw 1.1760, rescaled 0.2537.
Cohort: results/14_four_scores/adult_score_inputs.csv with the Step 13 rules (MEC-examined, age >= 20, valid AST/ALT/platelets/weight/design).
  "bridged" = 2017-2018 AST/ALT converted with the CDC BIOPRO_J backward equations.
partial_recovery.csv (A): m_2017 = 1.10627 x 237.650741 / 244.772478 = 1.074083 (Step 02 adult weighted means, 2015-2016 / 2017-2018); treated as fixed.
  Age-standardized (Step 13 standard), 1999-2002 vs 2015-2018, JKn within period, t on summed df (59); share by delta method, suppressed if the
  unrescaled CI includes zero. removed_minus_primary = paired difference in points removed (partial recovery minus boundary-based).
reverse_scale.csv (B): pre-2009 platelets divided by 1.10627; 2009-2018 unchanged; only the 1999-2002 endpoint changes.
reclassified_band_measured.csv (C): 2.67 < FIB-4 <= 2.953741, measured chemistry: exactly the 2009-2018 adults reclassified by the
  boundary-based rescaling. Per cycle: single-cycle design, Wald t CI on the cycle df (logit CI also given). Pooled 2009-2018 profile: strata
  nested in cycle; all 2009+ cycles carry WTMEC2YR/2. Medians: svyquantile. Alcohol = Lee et al. category (none/nonheavy/heavy/unknown).
fib4_by_cycle.csv (D): per-cycle age-standardized FIB-4 > 2.67, WTMEC2YR, fixed Step 13 standard, JKn within cycle, t on cycle df.
share_needed.csv (E): fraction p of the adult pre/post proportional decline (11.18%) attributed to measurement; multiplier 1/(1 - p x 0.1118)
  from 2009; point estimates; boundary-based (x1.10627) corresponds to p = 0.859.
share_at_declines.csv (F): attenuation and share at the declines in E and the reference, paired JKn CIs in one replicate design for both
  periods, t on design df; conditional on the assumed decline.
reclassified_band_chemistry_adjusted.csv (G): the band with 2017-2018 chemistry adjusted; single-cycle designs.
Small domains leave some strata with one PSU; survey.lonely.psu = adjust and survey.adjust.domain.lonely = TRUE (warnings expected).

R version 4.5.2 (2025-10-31)
Platform: x86_64-pc-linux-gnu
Running under: Ubuntu 26.04.1 LTS

Matrix products: default
BLAS:   /usr/lib/x86_64-linux-gnu/blas/libblas.so.3.12.1 
LAPACK: /usr/lib/x86_64-linux-gnu/lapack/liblapack.so.3.12.1;  LAPACK version 3.12.0

locale:
 [1] LC_CTYPE=en_US.UTF-8       LC_NUMERIC=C              
 [3] LC_TIME=en_US.UTF-8        LC_COLLATE=en_US.UTF-8    
 [5] LC_MONETARY=en_US.UTF-8    LC_MESSAGES=en_US.UTF-8   
 [7] LC_PAPER=en_US.UTF-8       LC_NAME=C                 
 [9] LC_ADDRESS=C               LC_TELEPHONE=C            
[11] LC_MEASUREMENT=en_US.UTF-8 LC_IDENTIFICATION=C       

time zone: Europe/Berlin
tzcode source: system (glibc)

attached base packages:
[1] grid      stats     graphics  grDevices utils     datasets  methods  
[8] base     

other attached packages:
[1] survey_4.4-8   survival_3.8-6 Matrix_1.7-4  

loaded via a namespace (and not attached):
[1] compiler_4.5.2 tools_4.5.2    DBI_1.2.3      Rcpp_1.1.1     splines_4.5.2 
[6] lattice_0.22-9 mitools_2.4   
