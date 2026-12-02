# Step 5: Structural breakpoint search

Ten cycle estimates per series; equal cycle weights in regression. Survey weights used within cycles. All seven eligible splits searched with at least two cycles per side. Four models compared by approximate BIC; the searched breakpoint counts as one additional parameter. Negative break-minus-no-break BIC favors a break. No-break winners have no selected break year; best candidate is reported separately.

```text
age_group metric model  first_post_year  best_break_first_post_year  break_bic_minus_best_no_break
age20plus   mean  step           2009.0                      2009.0                     -11.694130
age20plus     P5  step           2009.0                      2009.0                     -16.536069
age20plus    P10  step           2009.0                      2009.0                     -15.881770
age20plus    P25  step           2009.0                      2009.0                     -14.890368
age20plus    P50  step           2009.0                      2009.0                     -13.515137
age20plus    P75  step           2009.0                      2009.0                      -9.751772
age20plus    P90  step           2009.0                      2009.0                      -9.384975
age20plus    P95  step           2009.0                      2009.0                      -9.717110
 age6to19   mean  step           2009.0                      2009.0                     -13.109352
 age6to19     P5  step           2009.0                      2009.0                      -7.617931
 age6to19    P10  step           2009.0                      2009.0                     -10.732790
 age6to19    P25  step           2009.0                      2009.0                     -11.090817
 age6to19    P50  step           2009.0                      2009.0                     -11.113056
 age6to19    P75  step           2009.0                      2009.0                     -10.910639
 age6to19    P90  step           2009.0                      2009.0                     -11.919376
 age6to19    P95  step           2009.0                      2009.0                     -11.274989
```

Cycle-level search is descriptive: no formal change-point significance or causal attribution. The first post-break cycle does not identify an exact calendar date. Percentiles are correlated.

## Fixed 2009 person-level regression

Weighted log platelet regression, globally normalized MEC weights; age and sex adjustment, quadratic age and common time-trend sensitivity models. Cluster IDs nest PSU within cycle and stratum. Cluster-robust and stratified Taylor intervals are reported; Taylor intervals are withheld for singleton strata. Taylor variance uses observed eligible PSUs (not a full survey-domain implementation). Intervals are conditional on the selected breakpoint and do not account for breakpoint selection or cycle-level shocks. Effects concern geometric means, not arithmetic means. No causal inference.

```text
age_group             model   variance_method  change_pct  ci_lower  ci_upper
age20plus        unadjusted    cluster_robust     -11.482   -12.367   -10.588
age20plus        unadjusted stratified_taylor     -11.482   -12.274   -10.682
age20plus           age_sex    cluster_robust     -11.176   -12.049   -10.295
age20plus           age_sex stratified_taylor     -11.176   -11.945   -10.401
age20plus age_sex_nonlinear    cluster_robust     -11.173   -12.048   -10.290
age20plus age_sex_nonlinear stratified_taylor     -11.173   -11.950   -10.390
age20plus      age_sex_time    cluster_robust     -13.427   -15.195   -11.622
age20plus      age_sex_time stratified_taylor     -13.427   -14.857   -11.973
 age6to19        unadjusted    cluster_robust     -10.841   -11.868    -9.802
 age6to19        unadjusted stratified_taylor     -10.841   -11.879    -9.790
 age6to19           age_sex    cluster_robust     -10.729   -11.715    -9.733
 age6to19           age_sex stratified_taylor     -10.729   -11.724    -9.723
 age6to19 age_sex_nonlinear    cluster_robust     -10.725   -11.713    -9.727
 age6to19 age_sex_nonlinear stratified_taylor     -10.725   -11.723    -9.717
 age6to19      age_sex_time    cluster_robust     -13.455   -15.452   -11.410
 age6to19      age_sex_time stratified_taylor     -13.455   -15.405   -11.459
```
