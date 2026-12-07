Step 20f: 2017-2018 liver stiffness by FIB-4 group (exploratory). Code: scripts/20f_elastography.R (make step20).
LUX_J complete exams (LUAXSTAT = 1); groups by FIB-4 (age capped 80): A <= 2.67, B (2.67, 2.954], C > 2.954; WTMEC2YR.
by_group.csv: weighted medians (svyquantile CIs), percentages and means by group, chemistry-adjusted (bridged) and measured.
adjusted.csv: margins adjusted for ns(age, 3) + sex, averaged over all adults with a complete exam; JKn refits; paired contrasts; t on 15 df. Percentages and margins have logit-scale (bounded) CIs; differences have symmetric CIs. count_* rows are unweighted counts.
Groups are ordered by FIB-4, so the comparison cannot validate either platelet scale.
