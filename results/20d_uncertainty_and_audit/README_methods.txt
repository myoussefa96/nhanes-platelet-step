Step 20d: uncertainty of the rescaling inputs and design audit. Code: scripts/20d_uncertainty_and_audit.R (make step20).
A: multiplier exp(-b), b = -0.100993 (SE 0.008397, 32 df; Step 15, adults, age/sex-adjusted, 2007-2008 to 2009-2010); B = 4000 t-draws; seed 20261206.
   Total variance = conditional paired-jackknife variance (Steps 13 and 17c) + Monte Carlo variance of the point contrast over multiplier draws.
   Valid because the multiplier comes from the 2007-2008 and 2009-2010 cycles, independent samples from the contrast periods/eras.
   mc_2.5/mc_97.5: spread of the point contrast over multiplier draws alone. Total CIs use t on the conditional df. Age as recorded.
B1: design on all examined participants (domain estimation) vs analytic-sample design. B2: later-period df for attenuation.
   B3: conditional variance over 4,000 multiplier draws (seed 20261206, as A), interpolated from 22 multipliers. Age-capped primary analysis (Step 20b).
C: CDC BIOPRO_J backward-equation coefficients drawn independently from normals matching published 95% CIs (2,000 draws, seed 20261207).
Files: multiplier_uncertainty_age_as_recorded.csv (A); design_and_df_audit.csv, conditional_variance_over_multiplier.csv (B);
   crossover_equation_uncertainty.csv (C).
