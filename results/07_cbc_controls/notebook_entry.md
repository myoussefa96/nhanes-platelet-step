# Step 7: CBC controls

Marker-specific available cases; positive values for log regression only. Full examined PSU structure, two-year MEC weights matching Step 5. BIC search descriptive; Fixed period contrasts are not estimates of abrupt marker-specific breaks. CIs refer to the fixed period contrast. No formal between-marker contrast or multiplicity adjustment. CBC indices are correlated and some are derived from others. All ten CDC codebook headings and methodology notes reviewed; early count units inferred where ambiguous. See variable_audit.csv for URLs, instrument contradictions and marker warnings. Cross-cycle method equivalence is not established; separate laboratory procedure manuals were not reviewed.

age_group      marker  immediate_pct  pre_post_pct
age20plus   Platelets      -9.379921    -11.396662
age20plus         MPV       1.368415      1.913839
age20plus         WBC      -2.266754     -0.581495
age20plus         RBC      -1.802774     -1.186661
age20plus Haemoglobin      -1.091391     -1.978461
age20plus Haematocrit      -0.510906     -1.730622
age20plus         MCV       1.336120     -0.502790
age20plus         MCH       0.795560     -0.765934
age20plus        MCHC      -0.521751     -0.276264
age20plus         RDW       0.441460      5.188055
 age6to19   Platelets      -9.921887    -10.941055
 age6to19         MPV       0.316656      1.528188
 age6to19         WBC      -3.463285     -1.881681
 age6to19         RBC      -1.509500     -0.492511
 age6to19 Haemoglobin      -0.539267     -1.789833
 age6to19 Haematocrit      -0.329394     -1.352190
 age6to19         MCV       1.199559     -0.812006
 age6to19         MCH       1.033245     -1.255351
 age6to19        MCHC      -0.160759     -0.464761
 age6to19         RDW       0.156425      5.315656

age_group      marker     n status  log_period_contrast       se  df  singleton_strata  n_psu  n_strata  change_pct   ci_lower   ci_upper                                                      contrast   selected_model  selected_first_post_year
age20plus   Platelets 49775     ok            -0.118518 0.004401 153                 0    301       148  -11.176454 -11.945357 -10.400836 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio             step                    2009.0
age20plus         MPV 49775     ok             0.020000 0.003004 153                 0    301       148    2.020113   1.416419   2.627400 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2011.0
age20plus         WBC 49775     ok            -0.005438 0.006124 153                 0    301       148   -0.542300  -1.738403   0.668363 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2013.0
age20plus         RBC 49776     ok            -0.009894 0.002337 153                 0    301       148   -0.984548  -1.440590  -0.526395 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2015.0
age20plus Haemoglobin 49776     ok            -0.019462 0.002885 153                 0    301       148   -1.927386  -2.484741  -1.366845 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio             step                    2009.0
age20plus Haematocrit 49776     ok            -0.016261 0.002667 153                 0    301       148   -1.612925  -2.130026  -1.093091 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2007.0
age20plus         MCV 49776     ok            -0.006292 0.001521 153                 0    301       148   -0.627230  -0.925358  -0.328204 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio           linear                       NaN
age20plus         MCH 49776     ok            -0.009570 0.002113 153                 0    301       148   -0.952417  -1.364945  -0.538164 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio             step                    2015.0
age20plus        MCHC 49792     ok            -0.003217 0.001519 153                 0    301       148   -0.321219  -0.619813  -0.021728 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2013.0
age20plus         RDW 49776     ok             0.049125 0.001538 153                 0    301       148    5.035160   4.716502   5.354787 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2013.0
 age6to19   Platelets 24973     ok            -0.113496 0.005671 153                 0    301       148  -10.729229 -11.723860  -9.723391 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio             step                    2009.0
 age6to19         MPV 24973     ok             0.014402 0.003496 153                 0    301       148    1.450618   0.752295   2.153781 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2011.0
 age6to19         WBC 24973     ok            -0.018481 0.007562 153                 0    301       148   -1.831153  -3.286755  -0.353643 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2013.0
 age6to19         RBC 24973     ok            -0.005265 0.002591 153                 0    301       148   -0.525165  -1.033019  -0.014705 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2015.0
 age6to19 Haemoglobin 24973     ok            -0.018879 0.003178 153                 0    301       148   -1.870236  -2.484450  -1.252152 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio             step                    2009.0
 age6to19 Haematocrit 24973     ok            -0.014127 0.003081 153                 0    301       148   -1.402742  -2.001068  -0.800763 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2007.0
 age6to19         MCV 24973     ok            -0.008756 0.001665 153                 0    301       148   -0.871743  -1.197339  -0.545074 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2009.0
 age6to19         MCH 24973     ok            -0.013465 0.002234 153                 0    301       148   -1.337446  -1.772012  -0.900958 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio             step                    2015.0
 age6to19        MCHC 24986     ok            -0.004660 0.001605 153                 0    301       148   -0.464898  -0.779944  -0.148852 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2013.0
 age6to19         RDW 24973     ok             0.050781 0.001672 153                 0    301       148    5.209225   4.862252   5.557346 2009-2018 vs 1999-2008; age/sex-adjusted geometric mean ratio linear_plus_step                    2013.0
