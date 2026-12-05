# Step 8: Hypothetical measurement-bias scenarios

Estimated correction, assuming the 2009–10 step is entirely non-biological. Adult age-sex adjusted geometric mean ratio from Step 5. Partial scenarios attribute a fraction of the proportional decline to bias. Fixed 5/8/15% values are illustrative, not prespecified. Regression confidence limits are conditional on model, breakpoint and full-bias assumption; they are not calibration uncertainty bounds. Step 5 weighting convention inherited.

Age-specific scenario uses adult age-band regressions from Step 6. Percentile scenario uses equal-cycle average post-period quantiles as observed anchors and pre-period quantiles as target anchors, not pooled quantiles. For a post-2009 adult platelet value, linearly interpolate target values between observed anchors; outside P5-P95 multiply by the nearest endpoint multiplier. This monotone mapping avoids rank reversals; do not interpolate multipliers directly. Pediatric anchors are retained for exploratory use. No uncertainty intervals are available for the percentile lookup.

Cycle-specific scenario uses the pediatric mean in each cycle relative to the equal-cycle pre-2009 pediatric mean; apply the reciprocal to adult platelets in the same cycle. This assumes pediatric secular variation is non-biological and transferable to adults; neither assumption is established. Factors are not clipped to one.

Supplementary constant-scaling plots illustrate arithmetic consequences, not independent validation. No raw measurements modified. Residual discontinuity output discontinued. Existing outputs from older runs may remain on disk.

              scenario  assumed_artificial_decline_pct  platelet_multiplier  fib4_multiplier  first_post_year                                                                                                           source
                  none                        0.000000             1.000000         1.000000             2009                                                                                                  No bias assumed
           boundary_86                        9.606154             1.106270         0.903938             2009 Fixed boundary-based sensitivity: platelet multiplier 1.10627 from 2009; hypothetical, not validated calibration
     adult_fraction_25                        2.794113             1.028744         0.972059             2009                                              Fraction of adult estimated proportional decline attributed to bias
     adult_fraction_50                        5.588227             1.059190         0.944118             2009                                              Fraction of adult estimated proportional decline attributed to bias
     adult_fraction_75                        8.382340             1.091493         0.916177             2009                                              Fraction of adult estimated proportional decline attributed to bias
    adult_fraction_100                       11.176454             1.125828         0.888235             2009                                       Estimated correction, assuming the 2009–10 step is entirely non-biological
            fixed_5pct                        5.000000             1.052632         0.950000             2009                                                                                  Illustrative sensitivity values
            fixed_8pct                        8.000000             1.086957         0.920000             2009                                                                                  Illustrative sensitivity values
           fixed_15pct                       15.000000             1.176471         0.850000             2009                                                                                  Illustrative sensitivity values
            child_full                       10.729229             1.120187         0.892708             2009                                                                                       Pediatric age-sex contrast
adult_ci_lower_decline                       10.400836             1.116082         0.895992             2009                                          Adult regression upper ratio confidence limit; conditional on full bias
adult_ci_upper_decline                       11.945357             1.135658         0.880546             2009                                          Adult regression lower ratio confidence limit; conditional on full bias

            scenario                     lookup                                                                                                                                                    rule
  adult_age_specific   age_specific_factors.csv                                                                                                    Adult age band; inclusive bounds; pre-2009 unchanged
percentile_age20plus     percentile_factors.csv Adult anchors: interpolate corrected platelet values linearly between observed anchors; constant endpoint multiplier outside P5-P95; pre-2009 unchanged
child_cycle_specific cycle_specific_factors.csv                                                                 Apply pediatric cycle multiplier to adults in matching survey cycle; pre-2009 unchanged

age_band  platelet_multiplier  multiplier_ci_lower  multiplier_ci_upper
   20-39             1.111490             1.099503             1.123608
   40-59             1.130914             1.117750             1.144232
   60-79             1.132591             1.118046             1.147325
     80+             1.176016             1.144386             1.208521
