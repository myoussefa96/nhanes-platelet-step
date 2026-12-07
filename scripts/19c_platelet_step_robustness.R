# Step 19c: robustness of the 2007-2008 -> 2009-2010 platelet step.
# Run: Rscript scripts/19c_platelet_step_robustness.R   (part of make step19)
# Reads (does not modify): Step 14a all-adult inputs, Step 13 age standard and counts, Step 09 full
# MEC population, Step 15 boundary estimates. Writes only to results/19c_platelet_step_robustness/.
#
# A. Proportionality near the FIB-4 threshold: ratio of weighted platelet percentiles, 2009-2010 vs
#    2007-2008, in all adults, ages >= 60, ages >= 70, and the top decile (within cycle) of the
#    platelet-free part of FIB-4, k = age x AST / sqrt(ALT). JKn within cycle; cycles independent.
# B. Adult AST and ALT, 2009-2010 minus 2007-2008, in the all-adult FIB-4 cohort (pregnant
#    participants retained, as in every other analysis), unadjusted and adjusted for linear age and
#    sex (as for the platelet step in Step 15), 2-year MEC weights; t on design df.
# C. Platelet-independent part of FIB-4, min(age, 80) x AST / sqrt(ALT), by cycle (adults): weighted
#    mean and P50/P90/P95 with CIs, chemistry-adjusted and measured; change 2007-2008 -> 2009-2010.
# D. Adjacent-cycle platelet boundaries: Bonferroni simultaneous 95% CIs (9 boundaries) from Step 15;
#    and survey-variance-aware comparison of cycle-level models (generalised least squares on the
#    10 cycle log means, with their design variances; cycles are independent samples).
# E. The step by examination season (RIDEXMON), excluding pregnant participants, and
#    leave-one-PSU-out influence; distribution of PSU-level means.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '19c_platelet_step_robustness')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
design_df <- function(stratum, psu) length(unique(paste(stratum, psu, sep='#'))) - length(unique(stratum))
qt975 <- function(df) qt(.975, df)

# ------------------------------------------------------- all-adult cohort (Step 13 rules)
d <- read.csv(file.path(res, '14_four_scores', 'adult_score_inputs.csv'), stringsAsFactors=FALSE)
d <- d[d$RIDSTATR == 2, ]
d <- d[is.finite(d$RIDAGEYR) & d$RIDAGEYR >= 20 & is.finite(d$ast) & d$ast >= 0 &
       is.finite(d$alt) & d$alt > 0 & is.finite(d$platelets) & d$platelets > 0 &
       is.finite(d$weight) & d$weight > 0 & !is.na(d$stratum) & !is.na(d$psu), ]
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
cc <- read.csv(file.path(res, '13_whole_population', 'cohort_counts.csv'), stringsAsFactors=FALSE)
if (!identical(as.integer(table(d$period)[periods]), as.integer(cc$n[match(periods, cc$period)])))
  stop('All-adult cohort does not match Step 13 counts')

# =========================================== A. percentile ratios near the threshold
wq <- function(x, w, p) { o <- order(x); x <- x[o]; cw <- cumsum(w[o])/sum(w); x[which(cw >= p)[1]] }
probs <- c(0.05, 0.10, 0.25, 0.50)
kpart <- d$RIDAGEYR*d$ast/sqrt(d$alt)   # measured chemistry; decile defined within cycle
groups <- function(z, kz, strict=FALSE) {
  w <- z$weight; top <- if (strict) kz > wq(kz, w, 0.90) else kz >= wq(kz, w, 0.90)
  list(all_adults=rep(TRUE, nrow(z)), age_60plus=z$RIDAGEYR >= 60, age_70plus=z$RIDAGEYR >= 70,
       top_decile_k=top, top_decile_k_age_60plus=top & z$RIDAGEYR >= 60) }
ratios <- function(strict) {
fitC <- list()
for (yr in c(2007, 2009)) {
  ii <- which(d$year == yr); z <- d[ii, ]; G <- groups(z, kpart[ii], strict)
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  theta <- function(w, data) { w <- as.numeric(w)
    unlist(lapply(G, function(g) sapply(probs, function(p) log(wq(z$platelets[g], w[g], p))))) }
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  fitC[[as.character(yr)]] <- list(mean=as.numeric(coef(est)), var=diag(as.matrix(vcov(est))),
    df=design_df(z$stratum, z$psu), n=sapply(G, sum)) }
nm <- as.vector(t(outer(names(groups(d[d$year == 2007, ], kpart[d$year == 2007])), paste0('P', 100*probs), paste, sep='|')))
a <- fitC[['2007']]; b <- fitC[['2009']]
lr <- b$mean - a$mean; se <- sqrt(a$var + b$var); q <- qt(.975, a$df + b$df)
C <- data.frame(group=sub('\\|.*', '', nm), percentile=sub('.*\\|', '', nm),
  platelets_2007_2008=exp(a$mean), platelets_2009_2010=exp(b$mean),
  ratio=exp(lr), ratio_ci_lower=exp(lr - q*se), ratio_ci_upper=exp(lr + q*se),
  n_2007_2008=rep(a$n, each=length(probs)), n_2009_2010=rep(b$n, each=length(probs)), df=a$df + b$df)
C }
write.csv(ratios(FALSE), file.path(out, 'percentile_ratios.csv'), row.names=FALSE)
# Sensitivity: top tenth defined with > instead of >= at the weighted 90th percentile (top-tenth groups only)
CS <- ratios(TRUE); CS <- CS[grepl('^top_decile', CS$group), ]
write.csv(CS, file.path(out, 'percentile_ratios_top_tenth_strict.csv'), row.names=FALSE)

# =========================================== B. AST and ALT at the boundary
p <- d[d$year %in% c(2007, 2009), ]
p$weight <- p$WTMEC2YR; p$later <- as.integer(p$year == 2009); p$female <- as.integer(p$RIAGENDR == 2)
des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=p, nest=TRUE)
df <- design_df(p$stratum, p$psu); q <- qt(.975, df)
rowsB <- list()
for (v in c('ast','alt')) for (model in c('unadjusted','age_sex')) {
  f <- if (model == 'unadjusted') as.formula(paste(v, '~ later')) else as.formula(paste(v, '~ later + RIDAGEYR + female'))
  fit <- svyglm(f, design=des); b <- unname(coef(fit)['later']); s <- sqrt(vcov(fit)['later','later'])
  rowsB[[length(rowsB)+1]] <- data.frame(analyte=v, model=model, difference_U_L=b, ci_lower=b-q*s, ci_upper=b+q*s,
    n_2007_2008=sum(p$year == 2007), n_2009_2010=sum(p$year == 2009), df=df, row.names=NULL) }
write.csv(do.call(rbind, rowsB), file.path(out, 'ast_alt_boundary.csv'), row.names=FALSE)

# ------------------------------------------------------- full MEC population (Step 09)
EQ <- list(ast=c(a=1.018, b=3.762), alt=c(a=1.013, b=2.688))
conv <- function(x, yr, e) ifelse(yr == 2017, e[['a']]*x + e[['b']], x)
D0 <- read.csv(file.path(res, '09_reproduce_fib4', 'participants_analysis_population_mec.csv'), stringsAsFactors=FALSE)
D0 <- D0[D0$RIDSTATR == 2 & is.finite(D0$WTMEC2YR) & D0$WTMEC2YR > 0 & !is.na(D0$SDMVSTRA) & !is.na(D0$SDMVPSU), ]
D0$plt_ok <- is.finite(D0$platelets) & D0$platelets > 0
D0$analytic <- with(D0, is.finite(RIDAGEYR) & RIDAGEYR >= 20 & is.finite(ast) & ast >= 0 & is.finite(alt) & alt > 0 & plt_ok)
D0$cycle <- sprintf('%d-%d', D0$year, D0$year + 1)
A0 <- D0[D0$analytic, ]
A0$ageC <- pmin(A0$RIDAGEYR, 80)
A0$astB <- conv(A0$ast, A0$year, EQ$ast); A0$altB <- conv(A0$alt, A0$year, EQ$alt)
A0$compB <- A0$ageC*A0$astB/sqrt(A0$altB); A0$compM <- A0$ageC*A0$ast/sqrt(A0$alt)

# =========================================== C. platelet-independent component
rowsB <- list()
for (cy in sort(unique(A0$cycle))) {
  z <- A0[A0$cycle == cy, ]; des <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~WTMEC2YR, data=z, nest=TRUE)
  df <- design_df(z$SDMVSTRA, z$SDMVPSU)
  for (v in c('compB','compM','platelets')) {
    if (v == 'compM' && cy != '2017-2018') next
    m <- svymean(as.formula(paste0('~', v)), des)
    e1 <- as.numeric(coef(m)); s1 <- as.numeric(SE(m))
    rowsB[[length(rowsB)+1]] <- data.frame(cycle=cy, variable=v, statistic='mean', estimate=e1, ci_lower=e1 - qt975(df)*s1,
      ci_upper=e1 + qt975(df)*s1, se=s1, df=df, n=nrow(z), row.names=NULL)
    for (p in c(0.5, 0.9, 0.95)) { q <- svyquantile(as.formula(paste0('~', v)), des, p, ci=TRUE, df=df); ci <- confint(q)
      rowsB[[length(rowsB)+1]] <- data.frame(cycle=cy, variable=v, statistic=sprintf('P%d', round(100*p)), estimate=as.numeric(coef(q)), ci_lower=as.numeric(ci[1]),
        ci_upper=as.numeric(ci[2]), se=as.numeric(SE(q)), df=df, n=nrow(z), row.names=NULL) } } }
B <- do.call(rbind, rowsB)
for (v in c('compB','platelets')) for (st in c('mean','P50','P90','P95')) {
  a <- B[B$cycle == '2007-2008' & B$variable == v & B$statistic == st, ]; b <- B[B$cycle == '2009-2010' & B$variable == v & B$statistic == st, ]
  lr <- log(b$estimate/a$estimate); s <- sqrt((a$se/a$estimate)^2 + (b$se/b$estimate)^2); df <- a$df + b$df
  B <- rbind(B, data.frame(cycle='2007-2008 to 2009-2010', variable=v, statistic=paste0('pct_change_', st), estimate=100*(exp(lr) - 1),
    ci_lower=100*(exp(lr - qt975(df)*s) - 1), ci_upper=100*(exp(lr + qt975(df)*s) - 1), se=NA, df=df, n=NA, row.names=NULL)) }
write.csv(B, file.path(out, 'platelet_free_component.csv'), row.names=FALSE)
message('C done')

# =========================================== D. boundaries: simultaneous CIs and cycle-level models
bs <- read.csv(file.path(res, '15_cycle_boundaries', 'boundary_steps.csv'), stringsAsFactors=FALSE)
bs <- bs[bs$model == 'age_sex' & bs$age_group %in% c('age20plus','age6to19'), ]
rowsC <- list()
for (ag in c('age20plus','age6to19')) { z <- bs[bs$age_group == ag, ]; z <- z[order(z$earlier_year), ]
  if (nrow(z) != 9) stop('Expected 9 boundaries')
  qb <- qt(1 - 0.025/9, z$df)
  z$bonf_ci_lower_pct <- 100*(exp(z$log_coef - qb*z$log_se) - 1); z$bonf_ci_upper_pct <- 100*(exp(z$log_coef + qb*z$log_se) - 1)
  z$t <- z$log_coef/z$log_se; z$p_bonferroni <- pmin(1, 9*2*pt(-abs(z$t), z$df))
  rowsC[[ag]] <- z[, c('age_group','earlier_cycle','later_cycle','pct_change','ci_lower_pct','ci_upper_pct','bonf_ci_lower_pct','bonf_ci_upper_pct','t','df','p_bonferroni')] }
write.csv(do.call(rbind, rowsC), file.path(out, 'boundaries_simultaneous.csv'), row.names=FALSE)
# cycle-level log means with design variances
cl <- list()
for (ag in c('adults','children')) for (cy in sort(unique(D0$cycle))) {
  z <- D0[D0$cycle == cy & D0$plt_ok & (if (ag == 'adults') D0$RIDAGEYR >= 20 else D0$RIDAGEYR >= 6 & D0$RIDAGEYR <= 19), ]
  des <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~WTMEC2YR, data=z, nest=TRUE)
  m <- svymean(~log(platelets), des)
  cl[[length(cl)+1]] <- data.frame(group=ag, cycle=cy, year=z$year[1], log_mean=as.numeric(coef(m)), se=as.numeric(SE(m)), row.names=NULL) }
CL <- do.call(rbind, cl)
yrs <- seq(1999, 2017, 2); bnd <- yrs[-1]   # boundary = first year of later cycle
models <- list(constant=character(0), linear='trend', step_2009='s2009', linear_step_2009=c('trend','s2009'),
  documented_2007_2013=c('s2007','s2013'), documented_plus_2009=c('s2007','s2013','s2009'),
  linear_documented=c('trend','s2007','s2013'), linear_documented_plus_2009=c('trend','s2007','s2013','s2009'))
for (b in bnd) models[[paste0('best_single_step_', b)]] <- paste0('s', b)
rowsG <- list()
for (ag in c('adults','children')) { z <- CL[CL$group == ag, ]; z <- z[order(z$year), ]; w <- 1/z$se^2
  for (mn in names(models)) {
    X <- matrix(1, nrow(z), 1)
    for (term in models[[mn]]) X <- cbind(X, if (term == 'trend') (z$year - 2008)/2 else as.numeric(z$year >= as.numeric(sub('s', '', term))))
    f <- lm.wfit(X, z$log_mean, w); chi2 <- sum(w*f$residuals^2); k <- ncol(X)
    rowsG[[length(rowsG)+1]] <- data.frame(group=ag, model=mn, parameters=k, chi2=chi2, resid_df=nrow(z) - k,
      p_fit=pchisq(chi2, nrow(z) - k, lower.tail=FALSE), aic=chi2 + 2*k, row.names=NULL) } }
G <- do.call(rbind, rowsG)
for (ag in c('adults','children')) { s <- G$group == ag & grepl('^best_single_step_', G$model)
  best <- G[s, ][which.min(G$chi2[s]), 'model']; G$best_single_step[G$group == ag] <- best }
write.csv(G, file.path(out, 'cycle_model_comparison.csv'), row.names=FALSE)
message('D done')

# =========================================== E. season, pregnancy, PSU influence
P <- D0[D0$year %in% c(2007, 2009) & D0$plt_ok & D0$RIDAGEYR >= 6, ]
P$post <- as.numeric(P$year == 2009); P$female <- as.numeric(P$RIAGENDR == 2)
P$ageband <- cut(P$RIDAGEYR, c(6, 12, 20, 40, 60, 80, Inf), right=FALSE)
P$stratum2 <- P$year*1000 + P$SDMVSTRA; P$adult <- P$RIDAGEYR >= 20
stepfit <- function(z) { des <- svydesign(ids=~SDMVPSU, strata=~stratum2, weights=~WTMEC2YR, data=z, nest=TRUE)
  f <- svyglm(log(platelets) ~ post + ageband + female, design=des); df <- design_df(z$stratum2, z$SDMVPSU)
  b <- coef(f)[['post']]; s <- sqrt(vcov(f)['post','post'])
  c(pct=100*(exp(b) - 1), lo=100*(exp(b - qt975(df)*s) - 1), hi=100*(exp(b + qt975(df)*s) - 1), n=nrow(z), df=df) }
rowsD <- list()
for (ag in c('adults','children')) { base <- P[if (ag == 'adults') P$adult else !P$adult, ]
  for (nm in c('all','season_nov_apr','season_may_oct','exclude_pregnant')) {
    z <- switch(nm, all=base, season_nov_apr=base[!is.na(base$RIDEXMON) & base$RIDEXMON == 1, ],
                season_may_oct=base[!is.na(base$RIDEXMON) & base$RIDEXMON == 2, ],
                exclude_pregnant=base[is.na(base$RIDEXPRG) | base$RIDEXPRG != 1, ])
    r <- stepfit(z); rowsD[[length(rowsD)+1]] <- data.frame(group=ag, analysis=nm, pct_change=r[['pct']], ci_lower=r[['lo']], ci_upper=r[['hi']],
      n=r[['n']], df=r[['df']], row.names=NULL) }
  # leave-one-PSU-out (point estimates; weights not re-scaled)
  X <- model.matrix(~post + ageband + female, base); y <- log(base$platelets); unit <- paste(base$year, base$SDMVSTRA, base$SDMVPSU)
  full <- lm.wfit(X, y, base$WTMEC2YR)$coefficients[['post']]
  loo <- sapply(unique(unit), function(u) { k <- unit != u; lm.wfit(X[k, ], y[k], base$WTMEC2YR[k])$coefficients[['post']] })
  rowsD[[length(rowsD)+1]] <- data.frame(group=ag, analysis='leave_one_psu_out_range', pct_change=100*(exp(full) - 1),
    ci_lower=100*(exp(min(loo)) - 1), ci_upper=100*(exp(max(loo)) - 1), n=length(loo), df=NA, row.names=NULL)
  # PSU-level weighted means
  pm <- aggregate(cbind(wp=base$WTMEC2YR*base$platelets, w=base$WTMEC2YR), list(unit=unit, year=base$year), sum); pm$mean <- pm$wp/pm$w
  m07 <- pm$mean[pm$year == 2007]; m09 <- pm$mean[pm$year == 2009]
  rowsD[[length(rowsD)+1]] <- data.frame(group=ag, analysis='psu_means_2007_median_min_max', pct_change=median(m07), ci_lower=min(m07), ci_upper=max(m07), n=length(m07), df=NA, row.names=NULL)
  rowsD[[length(rowsD)+1]] <- data.frame(group=ag, analysis='psu_means_2009_median_min_max', pct_change=median(m09), ci_lower=min(m09), ci_upper=max(m09), n=length(m09), df=NA, row.names=NULL)
  rowsD[[length(rowsD)+1]] <- data.frame(group=ag, analysis='psu_2009_below_2007_median_count', pct_change=sum(m09 < median(m07)), ci_lower=NA, ci_upper=NA, n=length(m09), df=NA, row.names=NULL) }
Dd <- do.call(rbind, rowsD)
chk <- Dd[Dd$group == 'adults' & Dd$analysis == 'all', ]
if (abs(chk$pct_change - (-9.6)) > 0.6) stop('Adult step not close to Step 15 (-9.6%): ', chk$pct_change)
write.csv(Dd, file.path(out, 'season_pregnancy_psu.csv'), row.names=FALSE)
message('E done')

writeLines(c('Step 19c: robustness of the 2007-2008 -> 2009-2010 platelet step. Code: scripts/19c_platelet_step_robustness.R (make step19).',
  'percentile_ratios_top_tenth_strict.csv: as percentile_ratios.csv for the top-tenth groups, with the top tenth defined by > rather than >= the weighted 90th percentile.',
  'percentile_ratios.csv: weighted percentile (lower empirical quantile) ratios 2009-2010 / 2007-2008; log-ratio variance = sum of JKn variances of the two independent cycles; t on summed df. k = age x AST / sqrt(ALT), measured chemistry, top decile defined within each cycle with full-sample weights.',
  'ast_alt_boundary.csv: AST and ALT difference 2009-2010 minus 2007-2008 in the all-adult FIB-4 cohort (pregnant retained), unadjusted and adjusted for linear age and sex, WTMEC2YR, t on design df.',
  'platelet_free_component.csv: min(age,80) x AST / sqrt(ALT) by cycle, WTMEC2YR, svyquantile CIs; percent change 2007-08 -> 2009-10 on the log scale, cycles independent.',
  'boundaries_simultaneous.csv: Bonferroni over 9 boundaries (Step 15 age/sex model). cycle_model_comparison.csv: GLS on cycle log means (WTMEC2YR, design SE), diagonal covariance. Descriptive: the 2009 boundary was identified from these data.',
  'season_pregnancy_psu.csv: 2007-08 vs 2009-10, svyglm log(platelets) ~ post + age band + sex, strata nested in cycle; RIDEXMON 1 = Nov-Apr, 2 = May-Oct; RIDEXPRG = 1 excluded; leave-one-PSU-out point estimates; PSU-level weighted means.'),
  file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 19c outputs to ', out)
