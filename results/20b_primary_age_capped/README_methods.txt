Step 20b: primary all-adult analysis with age capped at 80 in every cycle. Code: scripts/20b_primary_age_capped.R (make step20).
FIB-4 uses min(age, 80); standardization bands 20-39/40-59/60-79/80+ and the Step 13 pooled standard are unchanged.
Checks: an uncapped run reproduces Step 13 to 1e-6; the capped run reproduces the Step 20 (Table S8a) capped rows.
A/B: Step 13 machinery (period JKn, joint scenario covariance, periods independent, t on summed df).
C: two-year cycles, WTMEC2YR, JKn within cycle. D: decline point from a 0.005% grid; CI by inverting the paired share CI over a 0.1% grid.
E: Step 20d method, 4,000 t(32) draws of log M, seed 20261206. F: crude prevalence within age bands, same design.
Files: period_prevalence (A), endpoint_impact (B), by_cycle (C), decline_needed, grid_<chemistry> and grid_to_2011_2014 (D), age60_contribution (F: share of rise and attenuation from ages >= 60), within_era_trend (C: linear slope within 1999-2008 and 2009-2018, pp per 10 years, independent cycles, Satterthwaite df), multiplier_uncertainty (E), age_band_changes (F).
