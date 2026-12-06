# Step 20c: all adults, age as recorded (Step 13 conventions): further rescaling scenarios, the
# reclassified band, prevalence by cycle and the decline needed for a given attenuation.
# Run: Rscript scripts/20c_scenarios_age_as_recorded.R   (part of make step20)
# Reads (does not modify):
#   results/14_four_scores/adult_score_inputs.csv      all-adult cohort (same participants as Step 13)
#   results/13_whole_population/age_standard_used.csv  fixed age standard (and Step 13 results for checks)
#   results/08_correction_factors/sensitivity_scenarios.csv  boundary_86 multiplier
#   results/02_platelet_means/platelet_summary_age20plus.csv  adult weighted means by cycle (A)
#   results/09_reproduce_fib4/participants_analysis_population_mec.csv  full MEC population (G)
# Writes only to results/20c_scenarios_age_as_recorded/.
#
# A. Partial recovery: 1.10627 for 2009-2016 and a smaller multiplier for 2017-2018.
# B. Reverse scale: pre-2009 values placed on the post-2009 scale.
# C. Reclassified band 2.67 < FIB-4 <= 2.67 x 1.10627 (measured chemistry): share per cycle and profile.
# D. FIB-4 > 2.67 by two-year cycle (age-standardized, fixed Step 13 standard), without and with the
#    boundary-based rescaling, chemistry as measured and converted; JKn within cycle, t on cycle df.
# E. Share of the adult pre/post platelet difference that must be attributed to measurement to
#    remove 25%, 50% and 75% of the 1999-2002 to 2015-2018 rise (point estimates, grid).
# F. Share attenuated at the declines in E, with paired JKn CIs (both periods in one replicate design);
#    reproduces the age-as-recorded reference attenuation as a check.
# G. Reclassified band with chemistry-adjusted 2017-2018 values.
#
# A-C reuse Step 13 (age-standardized, JKn within period, joint replicate vector over all scenarios,
# t on summed design df); every contrast is a linear combination of one jointly estimated vector.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '20c_scenarios_age_as_recorded')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
tq <- function(df) qt(0.975, df)
design_df <- function(stratum, psu) length(unique(paste(stratum, psu, sep='#'))) - length(unique(stratum))

# ---------------------------------------------------------------- multipliers
sc <- read.csv(file.path(res, '08_correction_factors', 'sensitivity_scenarios.csv'), stringsAsFactors=FALSE)
M <- sc$platelet_multiplier[sc$scenario == 'boundary_86']
if (length(M) != 1 || abs(M - 1.10627) > 1e-8) stop('Unexpected boundary_86 multiplier')

pm <- read.csv(file.path(res, '02_platelet_means', 'platelet_summary_age20plus.csv'), stringsAsFactors=FALSE)
mean_2015 <- pm$weighted_mean[pm$year == 2015]; mean_2017 <- pm$weighted_mean[pm$year == 2017]
if (length(mean_2015) != 1 || length(mean_2017) != 1) stop('Missing Step 02 adult means')
m2017 <- M * mean_2015 / mean_2017
message(sprintf('m_2017 (2017-2018, A) = %.6f', m2017))

# ------------------------------------------------- generic endpoint contrasts
# est: list(mean, cov, df) for first and last period, named vectors with common keys.
# L: named list of contrast weight vectors (names = keys) on the period-level vector.
endpoint_contrast <- function(first, last, w) {
  w <- w[names(first$mean)]; w[is.na(w)] <- 0
  delta <- last$mean - first$mean; V <- last$cov + first$cov
  est <- sum(w * delta); se <- sqrt(max(0, as.numeric(t(w) %*% V %*% w)))
  df <- first$df + last$df; q <- tq(df)
  c(estimate=est, se=se, ci_lower=est - q*se, ci_upper=est + q*se, df=df)
}
# Share removed with the Step 12b/13/16c delta method and guard.
share_removed <- function(first, last, raw_key, cor_key) {
  delta <- last$mean - first$mean; V <- last$cov + first$cov
  df <- first$df + last$df; q <- tq(df)
  a <- delta[raw_key]; b <- delta[cor_key]
  Vaa <- V[raw_key, raw_key]; Vbb <- V[cor_key, cor_key]; Vab <- V[raw_key, cor_key]
  se_a <- sqrt(max(0, Vaa))
  ok <- abs(a) > 1e-10 && (a - q*se_a > 0 || a + q*se_a < 0)
  if (!ok) return(c(share=NA, share_lo=NA, share_hi=NA, guard=FALSE))
  s <- 100*(a - b)/a; g <- c(100*b/a^2, -100/a)
  se <- sqrt(max(0, g[1]^2*Vaa + g[2]^2*Vbb + 2*g[1]*g[2]*Vab))
  c(share=unname(s), share_lo=unname(s - q*se), share_hi=unname(s + q*se), guard=TRUE)
}
vec <- function(...) { x <- c(...); x }

# =================================================================== all adults
message('Reading all-adult cohort (Step 14a inputs; Step 13 inclusion rules)...')
d <- read.csv(file.path(res, '14_four_scores', 'adult_score_inputs.csv'), stringsAsFactors=FALSE)
d <- d[d$RIDSTATR == 2, ]
d <- d[is.finite(d$RIDAGEYR) & d$RIDAGEYR >= 20 & is.finite(d$ast) & d$ast >= 0 &
       is.finite(d$alt) & d$alt > 0 & is.finite(d$platelets) & d$platelets > 0 &
       is.finite(d$weight) & d$weight > 0 & !is.na(d$stratum) & !is.na(d$psu), ]
if (anyDuplicated(d$SEQN)) stop('Duplicate SEQN')
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
cc <- read.csv(file.path(res, '13_whole_population', 'cohort_counts.csv'), stringsAsFactors=FALSE)
if (!identical(as.integer(table(d$period)[periods]), as.integer(cc$n[match(periods, cc$period)])))
  stop('All-adult cohort does not match Step 13 counts')
age_levels <- c('20-39','40-59','60-79','80+')
d$age_band <- cut(d$RIDAGEYR, c(20,40,60,80,Inf), right=FALSE, labels=age_levels)
std <- read.csv(file.path(res, '13_whole_population', 'age_standard_used.csv'), stringsAsFactors=FALSE)
std <- std[match(age_levels, std$age_band), ]
if (anyNA(std$share) || abs(sum(std$share) - 1) > 1e-8) stop('Bad age standard')

# FIB-4 under measured and converted ("bridged", Step 13) chemistry
fib4_raw <- function(chem) {
  ast <- d$ast; alt <- d$alt
  if (chem == 'bridged') {
    b <- d$year == 2017
    ast[b] <- 1.018*ast[b] + 3.762; alt[b] <- 1.013*alt[b] + 2.688
  }
  d$RIDAGEYR*ast/(d$platelets*sqrt(alt))
}
# Platelet multipliers per scenario (FIB-4 is divided by the multiplier)
pmult <- list(
  none             = rep(1, nrow(d)),
  boundary_86      = ifelse(d$year >= 2009, M, 1),
  partial_recovery = ifelse(d$year >= 2017, m2017, ifelse(d$year >= 2009, M, 1)),
  reverse_scale    = ifelse(d$year < 2009, 1/M, 1))
chems <- c('measured','bridged')
keys <- as.vector(outer(names(pmult), chems, paste, sep='|'))
FIB <- list(measured=fib4_raw('measured'), bridged=fib4_raw('bridged'))
Y <- sapply(keys, function(k) { p <- strsplit(k, '|', fixed=TRUE)[[1]]
  as.numeric(FIB[[p[2]]]/pmult[[p[1]]] > 2.67) })

fitA <- list()
for (p in periods) {
  message('All adults, age-standardized JKn: ', p)
  ii <- which(d$period == p); z <- d[ii, ]; yy <- Y[ii, , drop=FALSE]
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  band_idx <- lapply(age_levels, function(a) which(z$age_band == a))
  theta <- function(w, data) {
    w <- as.numeric(w); r <- numeric(ncol(yy))
    for (a in seq_along(age_levels)) { ix <- band_idx[[a]]
      r <- r + std$share[a]*colSums(yy[ix, , drop=FALSE]*w[ix])/sum(w[ix]) }
    100*r
  }
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  mu <- setNames(as.numeric(coef(est)), keys); V <- as.matrix(vcov(est)); dimnames(V) <- list(keys, keys)
  fitA[[p]] <- list(mean=mu, cov=V, df=design_df(z$stratum, z$psu), n=nrow(z))
}
f1 <- fitA[['1999-2002']]; f5 <- fitA[['2015-2018']]
impact_row <- function(scen, chem) {
  rk <- paste('none', chem, sep='|'); ck <- paste(scen, chem, sep='|')
  raw <- endpoint_contrast(f1, f5, vec(setNames(1, rk)))
  cor <- endpoint_contrast(f1, f5, vec(setNames(1, ck)))
  rem <- endpoint_contrast(f1, f5, setNames(c(1, -1), c(rk, ck)))
  sh <- share_removed(f1, f5, rk, ck)
  data.frame(scenario=scen, chemistry=chem,
    prev_1999_2002_raw=f1$mean[rk], prev_2015_2018_raw=f5$mean[rk],
    prev_1999_2002_corrected=f1$mean[ck], prev_2015_2018_corrected=f5$mean[ck],
    raw_change_pp=raw['estimate'], raw_ci_lower_pp=raw['ci_lower'], raw_ci_upper_pp=raw['ci_upper'],
    corrected_change_pp=cor['estimate'], corrected_ci_lower_pp=cor['ci_lower'], corrected_ci_upper_pp=cor['ci_upper'],
    removed_pp=rem['estimate'], removed_ci_lower_pp=rem['ci_lower'], removed_ci_upper_pp=rem['ci_upper'],
    share_removed_pct=sh['share'], share_ci_lower_pct=sh['share_lo'], share_ci_upper_pct=sh['share_hi'],
    design_df=raw['df'], n_1999_2002=f1$n, n_2015_2018=f5$n, row.names=NULL)
}
# Difference in points removed between a scenario and the primary one (paired)
vs_primary <- function(scen, chem) {
  pk <- paste('boundary_86', chem, sep='|'); ck <- paste(scen, chem, sep='|')
  # removed(scen) - removed(primary) = corrected_change(primary) - corrected_change(scen)
  endpoint_contrast(f1, f5, setNames(c(1, -1), c(pk, ck)))
}

# ---------- reproduction check against Step 13
chk13 <- read.csv(file.path(res, '13_whole_population', 'age_standardized_endpoint_impact.csv'), stringsAsFactors=FALSE)
for (ch in chems) {
  mine <- impact_row('boundary_86', ch); ref <- chk13[chk13$platelet_scenario == 'boundary_86' & chk13$chemistry == ch, ]
  dif <- max(abs(c(mine$raw_change_pp - ref$raw_change_pp, mine$corrected_change_pp - ref$corrected_change_pp,
                   mine$removed_ci_lower_pp - ref$removed_ci_lower_pp, mine$corrected_ci_lower_pp - ref$corrected_ci_lower_pp)))
  message(sprintf('Step 13 check (%s): raw %.4f corrected %.4f (%.4f to %.4f); max abs diff vs Step 13 = %.2e',
                  ch, mine$raw_change_pp, mine$corrected_change_pp, mine$corrected_ci_lower_pp, mine$corrected_ci_upper_pp, dif))
  if (dif > 1e-8) stop('Failed to reproduce Step 13 headline')
}

add_mult_cols <- function(x, scen) {
  x$multiplier_2009_2016 <- ifelse(x$scenario %in% c('boundary_86','partial_recovery'), M, NA)
  x$multiplier_2017_2018 <- ifelse(x$scenario == 'boundary_86', M, ifelse(x$scenario == 'partial_recovery', m2017, NA))
  x$multiplier_1999_2008 <- ifelse(x$scenario == 'reverse_scale', 1/M, NA)
  x
}
# ======================================================== A. partial recovery
A <- do.call(rbind, lapply(chems, function(ch) rbind(impact_row('partial_recovery', ch), impact_row('boundary_86', ch))))
A$row_role <- ifelse(A$scenario == 'partial_recovery', 'partial_recovery', 'primary_for_comparison')
A <- add_mult_cols(A)
A$adult_weighted_mean_2015_2016 <- mean_2015; A$adult_weighted_mean_2017_2018 <- mean_2017
A$m_2017_derivation <- sprintf('1.10627 x %.6f / %.6f = %.6f (Step 02 adult >=20 weighted means)', mean_2015, mean_2017, m2017)
dv <- t(sapply(A$chemistry, function(ch) vs_primary('partial_recovery', ch)))
A$removed_minus_primary_pp <- ifelse(A$scenario == 'partial_recovery', dv[, 'estimate'], NA)
A$removed_minus_primary_ci_lower_pp <- ifelse(A$scenario == 'partial_recovery', dv[, 'ci_lower'], NA)
A$removed_minus_primary_ci_upper_pp <- ifelse(A$scenario == 'partial_recovery', dv[, 'ci_upper'], NA)
A$ci_method <- 'Age-standardized (Step 13 standard); paired JKn covariance within period; t on summed design df; delta method for share'
write.csv(A, file.path(out, 'partial_recovery.csv'), row.names=FALSE)

# ======================================================== B. reverse scale
B <- do.call(rbind, lapply(chems, function(ch) rbind(impact_row('reverse_scale', ch), impact_row('boundary_86', ch))))
B$row_role <- ifelse(B$scenario == 'reverse_scale', 'reverse_scale', 'primary_for_comparison')
B <- add_mult_cols(B)
dv <- t(sapply(B$chemistry, function(ch) vs_primary('reverse_scale', ch)))
B$removed_minus_primary_pp <- ifelse(B$scenario == 'reverse_scale', dv[, 'estimate'], NA)
B$removed_minus_primary_ci_lower_pp <- ifelse(B$scenario == 'reverse_scale', dv[, 'ci_lower'], NA)
B$removed_minus_primary_ci_upper_pp <- ifelse(B$scenario == 'reverse_scale', dv[, 'ci_upper'], NA)
B$note <- ifelse(B$scenario == 'reverse_scale',
  'Pre-2009 (1999-2008) platelets divided by 1.10627 (FIB-4 x 1.10627); 2009-2018 unchanged; threshold 2.67', '')
B$ci_method <- A$ci_method[1]
write.csv(B, file.path(out, 'reverse_scale.csv'), row.names=FALSE)

# ======================================================== C. reclassified band (measured chemistry)
upper <- 2.67*M
fm <- FIB[['measured']]
d$fib4_m <- fm; d$high <- as.numeric(fm > 2.67); d$band <- as.numeric(fm > 2.67 & fm <= upper)
if (any(d$year >= 2009 & (d$high - Y[, 'boundary_86|measured']) != d$band)) stop('Band does not equal reclassified set')
d$plt_lt150 <- as.numeric(d$platelets < 150)
Crows <- list()
addC <- function(...) {
  a <- lapply(list(...), function(v) if (is.numeric(v)) as.numeric(v)[1] else v)
  Crows[[length(Crows) + 1]] <<- as.data.frame(a, stringsAsFactors=FALSE)
}
cycles <- c(2009, 2011, 2013, 2015, 2017)
for (y in cycles) {
  z <- d[d$year == y, ]
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
  df <- design_df(z$stratum, z$psu); q <- tq(df)
  m1 <- svymean(~band, des); e1 <- 100*coef(m1); s1 <- 100*SE(m1)
  lg1 <- confint(svyciprop(~band, des, method='logit', df=df))
  addC(section='per_cycle', cycle=paste0(y, '-', y + 1), group='all_adults',
       measure='pct_adults_in_band', estimate=e1, ci_lower=e1 - q*s1, ci_upper=e1 + q*s1,
       logit_ci_lower=100*lg1[1], logit_ci_upper=100*lg1[2],
       n_unweighted=sum(z$band), n_denominator=nrow(z), design_df=df)
  m0 <- svymean(~high, des); e0 <- 100*coef(m0); s0 <- 100*SE(m0)
  addC(section='per_cycle', cycle=paste0(y, '-', y + 1), group='all_adults',
       measure='pct_adults_fib4_gt_2.67', estimate=e0, ci_lower=e0 - q*s0, ci_upper=e0 + q*s0,
       logit_ci_lower=NA, logit_ci_upper=NA, n_unweighted=sum(z$high), n_denominator=nrow(z), design_df=df)
  sh <- subset(des, high == 1)
  m2 <- svymean(~band, sh); e2 <- 100*coef(m2); s2 <- 100*SE(m2)
  lg2 <- confint(svyciprop(~band, sh, method='logit', df=df))
  addC(section='per_cycle', cycle=paste0(y, '-', y + 1), group='fib4_gt_2.67',
       measure='pct_of_high_fib4_in_band', estimate=e2, ci_lower=e2 - q*s2, ci_upper=e2 + q*s2,
       logit_ci_lower=100*lg2[1], logit_ci_upper=100*lg2[2],
       n_unweighted=sum(z$band), n_denominator=sum(z$high), design_df=df)
}
# Pooled 2009-2018 profile. Weights are WTMEC2YR/2 in every 2009+ cycle, so pooling is proportional.
zp <- d[d$year >= 2009, ]
zp$design_stratum <- interaction(zp$year, zp$stratum, drop=TRUE)
desP <- svydesign(ids=~psu, strata=~design_stratum, weights=~weight, data=zp, nest=TRUE)
dfP <- design_df(zp$design_stratum, zp$psu); qP <- tq(dfP)
zp$alc <- factor(zp$alcohol, levels=c('none','nonheavy','heavy','unknown'))
desP <- update(desP, alc=factor(alcohol, levels=c('none','nonheavy','heavy','unknown')), male=as.numeric(RIAGENDR == 1))
groupsC <- list(reclassified_band=quote(band == 1), all_fib4_gt_2.67=quote(high == 1),
                fib4_gt_band_upper=quote(high == 1 & band == 0))
for (g in names(groupsC)) {
  sd <- subset(desP, eval(groupsC[[g]], desP$variables))
  n <- sum(eval(groupsC[[g]], zp))
  m <- svymean(~RIDAGEYR, sd)
  addC(section='pooled_2009_2018', cycle='2009-2018', group=g, measure='mean_age_years',
       estimate=coef(m), ci_lower=coef(m) - qP*SE(m), ci_upper=coef(m) + qP*SE(m),
       logit_ci_lower=NA, logit_ci_upper=NA, n_unweighted=n, n_denominator=n, design_df=dfP)
  for (v in c('platelets','ast','alt','fib4_m')) {
    qq <- svyquantile(as.formula(paste0('~', v)), sd, 0.5, ci=TRUE, df=dfP)
    ci <- confint(qq)
    addC(section='pooled_2009_2018', cycle='2009-2018', group=g, measure=paste0('median_', ifelse(v == 'fib4_m', 'fib4', v)),
         estimate=coef(qq), ci_lower=ci[1], ci_upper=ci[2],
         logit_ci_lower=NA, logit_ci_upper=NA, n_unweighted=n, n_denominator=n, design_df=dfP)
  }
  for (v in c('plt_lt150', 'male')) {
    m <- svymean(as.formula(paste0('~', v)), sd)
    addC(section='pooled_2009_2018', cycle='2009-2018', group=g,
         measure=ifelse(v == 'plt_lt150', 'pct_platelets_lt_150', 'pct_male'),
         estimate=100*coef(m), ci_lower=100*(coef(m) - qP*SE(m)), ci_upper=100*(coef(m) + qP*SE(m)),
         logit_ci_lower=NA, logit_ci_upper=NA, n_unweighted=sum(sd$variables[[v]][sd$prob < Inf] == 1),
         n_denominator=n, design_df=dfP)
  }
  m <- svymean(~alc, sd)
  for (k in seq_along(coef(m))) {
    lev <- sub('^alc', '', names(coef(m))[k])
    addC(section='pooled_2009_2018', cycle='2009-2018', group=g, measure=paste0('pct_alcohol_', lev),
         estimate=100*coef(m)[k], ci_lower=100*(coef(m)[k] - qP*SE(m)[k]), ci_upper=100*(coef(m)[k] + qP*SE(m)[k]),
         logit_ci_lower=NA, logit_ci_upper=NA, n_unweighted=sum(eval(groupsC[[g]], zp) & zp$alcohol == lev),
         n_denominator=n, design_df=dfP)
  }
}
C <- do.call(rbind, Crows); rownames(C) <- NULL
C$band_definition <- sprintf('2.67 < FIB-4 <= %.6f (= 2.67 x 1.10627), measured chemistry', upper)
write.csv(C, file.path(out, 'reclassified_band_measured.csv'), row.names=FALSE)

M100 <- sc$platelet_multiplier[sc$scenario == 'adult_fraction_100']
decl100 <- 1 - 1/M100   # adult pre/post proportional decline (0.1118)

chem_ast_alt <- function(chem) {
  ast <- d$ast; alt <- d$alt
  if (chem == 'bridged') { b <- d$year == 2017; ast[b] <- 1.018*ast[b] + 3.762; alt[b] <- 1.013*alt[b] + 2.688 }
  list(ast=ast, alt=alt)
}
FIB <- lapply(c(measured='measured', bridged='bridged'), function(ch) { z <- chem_ast_alt(ch); d$RIDAGEYR*z$ast/(d$platelets*sqrt(z$alt)) })
post <- d$year >= 2009
std_prev <- function(y, w, band) { r <- 0
  for (a in seq_along(age_levels)) { ix <- band == age_levels[a]; r <- r + std$share[a]*sum(y[ix]*w[ix])/sum(w[ix]) }
  100*r }

# ======================================================== D. by two-year cycle
rowsA <- list()
for (yr in sort(unique(d$year))) {
  ii <- which(d$year == yr); z <- d[ii, ]
  # single two-year cycle: use the 2-year MEC weight (1999-2002 rows carry the 4-year weight)
  z$weight <- z$WTMEC2YR
  if (any(!is.finite(z$weight) | z$weight <= 0)) stop('Missing WTMEC2YR in ', yr)
  keys <- c(); Y <- NULL
  for (ch in c('measured','bridged')) for (s in c('none','boundary_86')) {
    m <- if (s == 'boundary_86') ifelse(post[ii], M, 1) else 1
    Y <- cbind(Y, as.numeric(FIB[[ch]][ii]/m > 2.67)); keys <- c(keys, paste(s, ch, sep='|')) }
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  theta <- function(w, data) apply(Y, 2, function(y) std_prev(y, as.numeric(w), z$age_band))
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  se <- sqrt(diag(as.matrix(vcov(est)))); df <- design_df(z$stratum, z$psu); q <- qt(.975, df)
  for (k in seq_along(keys)) { p <- strsplit(keys[k], '|', fixed=TRUE)[[1]]
    rowsA[[length(rowsA)+1]] <- data.frame(cycle=sprintf('%d-%d', yr, yr+1), scenario=p[1], chemistry=p[2],
      prevalence_pct=coef(est)[k], ci_lower=coef(est)[k]-q*se[k], ci_upper=coef(est)[k]+q*se[k], df=df, n=nrow(z), row.names=NULL) }
}
A <- do.call(rbind, rowsA)
write.csv(A, file.path(out, 'fib4_by_cycle.csv'), row.names=FALSE)

# ======================================================== E. share needed to remove 25/50/75%
grid <- seq(0, 1, by=0.0005)
rowsB <- list()
for (ch in c('measured','bridged')) {
  prev <- function(p, per) { ii <- d$period == per; m <- ifelse(post[ii], 1/(1 - p*decl100), 1)
    std_prev(as.numeric(FIB[[ch]][ii]/m > 2.67), d$weight[ii], d$age_band[ii]) }
  raw <- prev(0, '2015-2018') - prev(0, '1999-2002')
  chg <- sapply(grid, function(p) prev(p, '2015-2018') - prev(p, '1999-2002'))
  removed <- 100*(raw - chg)/raw
  for (target in c(25, 50, 75)) {
    j <- which(removed >= target)[1]; p <- grid[j]
    rowsB[[length(rowsB)+1]] <- data.frame(chemistry=ch, target_share_removed_pct=target,
      share_of_prepost_difference=p, platelet_multiplier=1/(1 - p*decl100),
      platelet_fall_attributed_pct=100*p*decl100, share_of_2009_step=100*(p*decl100)/(1 - 1/M),
      uncorrected_change_pp=raw, corrected_change_pp=chg[j], row.names=NULL) }
  pr <- (1 - 1/M)/decl100
  rowsB[[length(rowsB)+1]] <- data.frame(chemistry=ch, target_share_removed_pct=NA,
    share_of_prepost_difference=pr, platelet_multiplier=M, platelet_fall_attributed_pct=100*(1-1/M),
    share_of_2009_step=100, uncorrected_change_pp=raw,
    corrected_change_pp=prev(pr, '2015-2018') - prev(pr, '1999-2002'), row.names=NULL)
}
B <- do.call(rbind, rowsB)
chk <- B$corrected_change_pp[is.na(B$target_share_removed_pct) & B$chemistry == 'measured']
message(sprintf('Check primary corrected change (measured) = %.4f (Step 13: 0.2537)', chk))
if (abs(chk - 0.2537) > 0.002) stop('Fraction grid does not reproduce the primary estimate')
write.csv(B, file.path(out, 'share_needed.csv'), row.names=FALSE)

# ======================================================== F. share attenuated at the declines in E (paired CIs)
B27 <- read.csv(file.path(out, 'share_needed.csv'), stringsAsFactors=FALSE)   # as written above
z <- d[d$period %in% c('1999-2002','2015-2018'), ]
late <- z$period == '2015-2018'
rowsA <- list()
for (ch in c('measured','bridged')) {
  ast <- z$ast; alt <- z$alt
  if (ch == 'bridged') { b <- z$year == 2017; ast[b] <- 1.018*ast[b] + 3.762; alt[b] <- 1.013*alt[b] + 2.688 }
  fib <- z$RIDAGEYR*ast/(z$platelets*sqrt(alt))
  bb <- B27[B27$chemistry == ch, ]
  decl <- c(0, bb$platelet_fall_attributed_pct/100)        # 0 = no rescaling; last = reference
  lab <- c('none', ifelse(is.na(bb$target_share_removed_pct), 'reference', paste0('target_', bb$target_share_removed_pct)))
  if (abs(1/(1 - decl[lab == 'reference']) - M) > 1e-8) stop('Reference decline mismatch')
  theta <- function(w, data) { w <- as.numeric(w)
    ch_ <- sapply(decl, function(dd) { y <- as.numeric(fib*ifelse(late, 1 - dd, 1) > 2.67)
      sp <- function(ix) { r <- 0; for (a in seq_along(age_levels)) { k <- ix & z$age_band == age_levels[a]
        r <- r + std$share[a]*sum(y[k]*w[k])/sum(w[k]) }; 100*r }
      sp(late) - sp(!late) })
    att <- ch_[1] - ch_[-1]
    c(ch_, att, 100*att/ch_[1]) }
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  cf <- coef(est); se <- sqrt(diag(as.matrix(vcov(est)))); df <- design_df(z$stratum, z$psu); q <- qt(.975, df)
  k <- length(decl)
  for (i in 2:k) rowsA[[length(rowsA)+1]] <- data.frame(chemistry=ch, scenario=lab[i],
    assumed_decline_pct=100*decl[i], unrescaled_change_pp=cf[1], rescaled_change_pp=cf[i],
    attenuation_pp=cf[k+i-1], attenuation_ci_lower=cf[k+i-1]-q*se[k+i-1], attenuation_ci_upper=cf[k+i-1]+q*se[k+i-1],
    share_pct=cf[2*k+i-2], share_ci_lower=cf[2*k+i-2]-q*se[2*k+i-2], share_ci_upper=cf[2*k+i-2]+q*se[2*k+i-2],
    df=df, row.names=NULL)
}
A <- do.call(rbind, rowsA)
ref <- A[A$chemistry == 'bridged' & A$scenario == 'reference', ]
message(sprintf('Check reference attenuation (converted) = %.2f (%.2f to %.2f); Table 3: 1.16 (0.89 to 1.42)',
  ref$attenuation_pp, ref$attenuation_ci_lower, ref$attenuation_ci_upper))
if (abs(ref$attenuation_pp - 1.16) > 0.006 || abs(ref$attenuation_ci_lower - 0.89) > 0.006 || abs(ref$attenuation_ci_upper - 1.42) > 0.006)
  stop('Does not reproduce the Table 3 reference attenuation')
write.csv(A, file.path(out, 'share_at_declines.csv'), row.names=FALSE)

# ======================================================== G. reclassified band, chemistry-adjusted 2017-2018
convA <- function(ast, yr) ifelse(yr == 2017, 1.018*ast + 3.762, ast)
convL <- function(alt, yr) ifelse(yr == 2017, 1.013*alt + 2.688, alt)
D0 <- read.csv(file.path(res, '09_reproduce_fib4', 'participants_analysis_population_mec.csv'), stringsAsFactors=FALSE)
D0 <- D0[D0$RIDSTATR == 2 & is.finite(D0$weight) & D0$weight > 0 & !is.na(D0$stratum) & !is.na(D0$psu), ]
D0$analytic <- with(D0, is.finite(RIDAGEYR) & RIDAGEYR >= 20 & is.finite(ast) & ast >= 0 & is.finite(alt) & alt > 0 &
                    is.finite(platelets) & platelets > 0)
dA <- D0[D0$analytic & D0$year >= 2009, ]
fbA <- dA$RIDAGEYR*convA(dA$ast, dA$year)/(dA$platelets*sqrt(convL(dA$alt, dA$year)))
dA$high <- as.numeric(fbA > 2.67); dA$band <- as.numeric(fbA > 2.67 & fbA <= 2.67*M)
rowsD <- list()
for (y in c(2009, 2011, 2013, 2015, 2017)) { z <- dA[dA$year == y, ]
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE); q <- qt(.975, design_df(z$stratum, z$psu))
  m1 <- svymean(~band, des); m0 <- svymean(~high, des); m2 <- svymean(~band, subset(des, high == 1))
  un <- function(m) c(as.numeric(coef(m)), as.numeric(SE(m)))
  m1 <- un(m1); m0 <- un(m0); m2 <- un(m2)
  rowsD[[length(rowsD)+1]] <- data.frame(cycle=sprintf('%d-%d', y, y+1), n_band=sum(z$band), n_adults=nrow(z), n_high=sum(z$high),
    pct_band=100*m1[1], pct_band_lo=100*(m1[1] - q*m1[2]), pct_band_hi=100*(m1[1] + q*m1[2]),
    pct_high=100*m0[1], pct_high_lo=100*(m0[1] - q*m0[2]), pct_high_hi=100*(m0[1] + q*m0[2]),
    band_of_high=100*m2[1], band_of_high_lo=100*(m2[1] - q*m2[2]), band_of_high_hi=100*(m2[1] + q*m2[2]), row.names=NULL) }
D <- do.call(rbind, rowsD)
D$pooled_n_band <- sum(dA$band); D$pooled_mean_age_band <- sum(dA$weight*dA$RIDAGEYR*dA$band)/sum(dA$weight*dA$band)
write.csv(D, file.path(out, 'reclassified_band_chemistry_adjusted.csv'), row.names=FALSE)

writeLines(c(
'Step 20c: all adults, age as recorded: further scenarios, reclassified band, by-cycle prevalence, decline needed.',
'Code: scripts/20c_scenarios_age_as_recorded.R (make step20). Nothing in earlier steps is modified.',
'All rescalings are hypothetical sensitivity analyses, not CDC calibrations.',
sprintf('Check: Step 13, all adults, measured, boundary_86 reproduced to 1e-8: raw %.4f, rescaled %.4f.', impact_row('boundary_86','measured')$raw_change_pp, impact_row('boundary_86','measured')$corrected_change_pp),
'Cohort: results/14_four_scores/adult_score_inputs.csv with the Step 13 rules (MEC-examined, age >= 20, valid AST/ALT/platelets/weight/design).',
'  "bridged" = 2017-2018 AST/ALT converted with the CDC BIOPRO_J backward equations.',
sprintf('partial_recovery.csv (A): m_2017 = 1.10627 x %.6f / %.6f = %.6f (Step 02 adult weighted means, 2015-2016 / 2017-2018); treated as fixed.', mean_2015, mean_2017, m2017),
'  Age-standardized (Step 13 standard), 1999-2002 vs 2015-2018, JKn within period, t on summed df (59); share by delta method, suppressed if the',
'  unrescaled CI includes zero. removed_minus_primary = paired difference in points removed (partial recovery minus boundary-based).',
'reverse_scale.csv (B): pre-2009 platelets divided by 1.10627; 2009-2018 unchanged; only the 1999-2002 endpoint changes.',
sprintf('reclassified_band_measured.csv (C): 2.67 < FIB-4 <= %.6f, measured chemistry: exactly the 2009-2018 adults reclassified by the', upper),
'  boundary-based rescaling. Per cycle: single-cycle design, Wald t CI on the cycle df (logit CI also given). Pooled 2009-2018 profile: strata',
'  nested in cycle; all 2009+ cycles carry WTMEC2YR/2. Medians: svyquantile. Alcohol = Lee et al. category (none/nonheavy/heavy/unknown).',
'fib4_by_cycle.csv (D): per-cycle age-standardized FIB-4 > 2.67, WTMEC2YR, fixed Step 13 standard, JKn within cycle, t on cycle df.',
'share_needed.csv (E): fraction p of the adult pre/post proportional decline (11.18%) attributed to measurement; multiplier 1/(1 - p x 0.1118)',
'  from 2009; point estimates; boundary-based (x1.10627) corresponds to p = 0.859.',
'share_at_declines.csv (F): attenuation and share at the declines in E and the reference, paired JKn CIs in one replicate design for both',
'  periods, t on design df; conditional on the assumed decline.',
'reclassified_band_chemistry_adjusted.csv (G): the band with 2017-2018 chemistry adjusted; single-cycle designs.',
'Small domains leave some strata with one PSU; survey.lonely.psu = adjust and survey.adjust.domain.lonely = TRUE (warnings expected).',
'',
capture.output(sessionInfo())), file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 20c outputs to ', out)
