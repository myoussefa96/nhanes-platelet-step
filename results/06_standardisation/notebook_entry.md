# Step 6: Direct standardisation

Reference: examined pre-break population, including those without CBC. First two cycles use WTMEC4YR/2 for reference pooling; later cycles use WTMEC2YR. Cycle estimates use WTMEC2YR. All models use common valid demographic and platelet sample. RIDRETH1 categories 1-5 retained. Age bands coded from zero in diagnostics. Sparse cells (<30) flagged, empty reference cells invalidate estimate; no renormalisation. Taylor intervals retain full examined PSU structure, conditional on fixed reference shares; reference estimation uncertainty omitted. Changes are descriptive, no change CI.

age_group        model  change_2007_2009_pct   pre_mean  post_mean  pre_post_pct
age20plus          age             -9.338026 269.755515 239.822444    -11.096370
age20plus      age_sex             -9.316308 269.738586 239.854516    -11.078901
age20plus age_sex_race             -9.311776 269.771543 239.676617    -11.155708
age20plus        crude             -9.379921 269.895766 239.136658    -11.396662
 age6to19          age            -10.079965 297.981448 265.579062    -10.873961
 age6to19      age_sex            -10.092394 298.111975 265.548500    -10.923236
 age6to19 age_sex_race            -10.184150 298.041541 264.982710    -11.092021
 age6to19        crude             -9.921887 297.348823 264.815725    -10.941055

## Subgroup inference
All ten cycles; log platelet WLS, WTMEC2YR normalized globally within each fit to match Step 5. Age and sex adjusted, except sex is omitted within sex strata. Full examined PSU structure retained with zero scores outside domains. Interaction models include subgroup main effects and post-by-subgroup terms; joint Wald F uses design degrees of freedom. Nominal p-values and CIs, no multiplicity correction. Non-significance does not establish equivalence. Forest benchmark -11.2% is supplied, not estimated here. CIs conditional on 2009 selection.

age_group variable level               label     n  n_pre  n_post  log_step       se  df  change_pct   ci_lower   ci_upper status
age20plus  overall   all             Overall 49775  23381   26394 -0.118518 0.004401 153  -11.176454 -11.945357 -10.400836     ok
age20plus      sex     1                Male 23922  11188   12734 -0.118117 0.004927 153  -11.140776 -12.001553 -10.271579     ok
age20plus      sex     2              Female 25853  12193   13660 -0.118802 0.005228 153  -11.201654 -12.114024 -10.279812     ok
age20plus age_band     0               20-39 16924   8183    8741 -0.105701 0.005489 153  -10.030675 -11.000974  -9.049797     ok
age20plus age_band     1               40-59 15886   7114    8772 -0.123026 0.005926 153  -11.575924 -12.605146 -10.534581     ok
age20plus age_band     2               60-79 13490   6291    7199 -0.124508 0.006543 153  -11.706855 -12.840733 -10.558227     ok
age20plus age_band     3                 80+  3475   1793    1682 -0.162133 0.013801 153  -14.967156 -17.254227 -12.616872     ok
age20plus     race     1    Mexican American  8800   4923    3877 -0.115703 0.007376 153  -10.926040 -12.214689  -9.618474     ok
age20plus     race     2      Other Hispanic  4105   1352    2753 -0.129780 0.010493 153  -12.171126 -13.973031 -10.331480     ok
age20plus     race     3  Non-Hispanic White 22148  11652   10496 -0.119513 0.005371 153  -11.264717 -12.201223 -10.318221     ok
age20plus     race     4  Non-Hispanic Black 10152   4573    5579 -0.112300 0.007385 153  -10.622389 -11.916938  -9.308814     ok
age20plus     race     5 Other / multiracial  4570    881    3689 -0.129126 0.012219 153  -12.113677 -14.209756  -9.966386     ok
 age6to19  overall   all             Overall 24973  14271   10702 -0.113496 0.005671 153  -10.729229 -11.723860  -9.723391     ok
 age6to19      sex     1                Male 12683   7194    5489 -0.121913 0.007313 153  -11.477472 -12.747216 -10.189250     ok
 age6to19      sex     2              Female 12290   7077    5213 -0.104652 0.005892 153   -9.936228 -10.978442  -8.881813     ok
 age6to19 age_band     0                 6-9  6385   3099    3286 -0.110447 0.008628 153  -10.456633 -11.969991  -8.917258     ok
 age6to19 age_band     1               10-14  9152   5267    3885 -0.119851 0.007189 153  -11.294712 -12.545677 -10.025852     ok
 age6to19 age_band     2               15-19  9436   5905    3531 -0.109667 0.007647 153  -10.386731 -11.730360  -9.022650     ok
 age6to19     race     1    Mexican American  7242   4739    2503 -0.123743 0.008794 153  -11.639348 -13.161283 -10.090739     ok
 age6to19     race     2      Other Hispanic  1943    755    1188 -0.144085 0.016720 153  -13.418622 -16.231807 -10.510961     ok
 age6to19     race     3  Non-Hispanic White  6635   3736    2899 -0.115459 0.008163 153  -10.904279 -12.329638  -9.455747     ok
 age6to19     race     4  Non-Hispanic Black  6981   4430    2551 -0.103583 0.008295 153   -9.839858 -11.305350  -8.350152     ok
 age6to19     race     5 Other / multiracial  2172    611    1561 -0.094159 0.016559 153   -8.986225 -11.915520  -5.959514     ok

age_group variable     n        reference   wald_f  df_num  df_den  p_value status
age20plus      sex 49775             Male 0.009445       1     153 0.922706     ok
age20plus age_band 49775            20-39 5.984401       3     153 0.000697     ok
age20plus     race 49775 Mexican American 0.750387       4     153 0.559196     ok
 age6to19      sex 24973             Male 6.733632       1     153 0.010381     ok
 age6to19 age_band 24973              6-9 0.907757       2     153 0.405589     ok
 age6to19     race 24973 Mexican American 2.300693       4     153 0.061236     ok
