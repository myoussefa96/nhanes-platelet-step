# Step 8: Hypothetical correction scenarios

Primary scenario: adult age-sex adjusted geometric mean ratio from Step 5; same multiplier for adults and children. Partial scenarios attribute a fraction of the proportional decline to bias. Regression confidence limits are conditional on model, breakpoint and full-bias assumption; they are not calibration uncertainty bounds. Descriptive mean and percentile ratios use equal cycle averages, not pooled quantiles. Step 5 weighting convention inherited. Percentile-specific factors are diagnostics only, not individual correction rules. Scaling summaries is exact for positive constant multipliers; apparent alignment is not independent validation. No raw measurements modified.

              scenario  assumed_artificial_decline_pct  platelet_multiplier  fib4_multiplier  first_post_year                                                                  source
                  none                        0.000000             1.000000         1.000000             2009                                                         No bias assumed
     adult_fraction_25                        2.794113             1.028744         0.972059             2009     Fraction of adult estimated proportional decline attributed to bias
     adult_fraction_50                        5.588227             1.059190         0.944118             2009     Fraction of adult estimated proportional decline attributed to bias
     adult_fraction_75                        8.382340             1.091493         0.916177             2009     Fraction of adult estimated proportional decline attributed to bias
    adult_fraction_100                       11.176454             1.125828         0.888235             2009     Fraction of adult estimated proportional decline attributed to bias
            fixed_5pct                        5.000000             1.052632         0.950000             2009                                     Prespecified sensitivity assumption
            fixed_8pct                        8.000000             1.086957         0.920000             2009                                     Prespecified sensitivity assumption
           fixed_15pct                       15.000000             1.176471         0.850000             2009                                     Prespecified sensitivity assumption
            child_full                       10.729229             1.120187         0.892708             2009                                              Pediatric age-sex contrast
adult_ci_lower_decline                       10.400836             1.116082         0.895992             2009 Adult regression upper ratio confidence limit; conditional on full bias
adult_ci_upper_decline                       11.945357             1.135658         0.880546             2009 Adult regression lower ratio confidence limit; conditional on full bias
