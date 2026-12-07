# Step 17c: Gopalkrishnan et al. main analysis, sensitivity analyses.
# Run: Rscript scripts/17c_gopalkrishnan_sensitivity.R   (part of make step17)
# Reads (does not modify): Step 08 scenarios; Step 17 participants, harmonised inputs and
# platelet_endpoint_impact.csv (check). Writes only to results/17c_gopalkrishnan_sensitivity/.
#
# Cohort: results/17_gopalkrishnan_main/participants.csv, eligible_exclude_positive_only == 1,
# eras 1999-2004 vs 2013-March 2020 (P files replace 2017-2018), Step 17a weights, crude prevalence,
# outcome FIB-4 > 2.67 (> 3.25 above age 65). As Step 16c: JKn within era on the eligible cohort,
# strata nested in cycle, groups and age domains computed inside each replicate; t on summed era df.
#
# A. Difference between drinking groups in the change and in the attenuation under the boundary-based
#    rescaling (both groups are domains of one replicate vector, so the full covariance is used);
#    per-group rows (group_rows_primary.csv, read by Step 20d).
# B. Ages 35-65 as a domain of the main cohort.
# C. Increased-consumer classification in 2017-March 2020 under other occasions-per-year values for
#    the categorical ALQ121 answers (main: upper category ends, an assumed rule; midpoints and lower category ends).
# D. Weighted characteristics of the main cohort by era.
# E. 2017-March 2020 AST and ALT converted with the CDC crossover equations.
# The partial-recovery scenario for this cohort is in Step 25b (it needs Step 25 outputs).
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '17c_gopalkrishnan_sensitivity')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
tq <- function(df) qt(0.975, df)
design_df <- function(stratum, psu) length(unique(paste(stratum, psu, sep='#'))) - length(unique(stratum))

sc <- read.csv(file.path(res, '08_correction_factors', 'sensitivity_scenarios.csv'), stringsAsFactors=FALSE)
M <- sc$platelet_multiplier[sc$scenario == 'boundary_86']
if (length(M) != 1 || abs(M - 1.10627) > 1e-8) stop('Unexpected boundary_86 multiplier')

endpoint_contrast <- function(first, last, w) {
  w <- w[names(first$mean)]; w[is.na(w)] <- 0
  delta <- last$mean - first$mean; V <- last$cov + first$cov
  est <- sum(w * delta); se <- sqrt(max(0, as.numeric(t(w) %*% V %*% w)))
  df <- first$df + last$df; q <- tq(df)
  c(estimate=est, se=se, ci_lower=est - q*se, ci_upper=est + q*se, df=df)
}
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

# =========================================================== A, B: group differences, ages 35-65
message('Gopalkrishnan main cohort (exclude_positive_only)...')
g <- read.csv(file.path(res, '17_gopalkrishnan_main', 'participants.csv'), stringsAsFactors=FALSE)
x <- g[g$eligible_exclude_positive_only == 1, ]
eras <- c('1999-2004','2005-2012','2013-2020')
if (!setequal(unique(x$period), eras)) stop('Unexpected eras')
if (anyNA(x[, c('fib4','fib4_threshold','high_fib4','stratum','psu','weight')])) stop('Missing fields')
gm <- list(raw = rep(1, nrow(x)),
           primary = ifelse(x$year >= 2009, M, 1))
GY <- sapply(gm, function(m) as.numeric(x$fib4/m > x$fib4_threshold))
if (any(GY[, 'raw'] != x$high_fib4)) stop('Raw outcome does not match Step 17 high_fib4')
grp <- c('increased','not_increased')
agedom <- list(all_adults=function(a) rep(TRUE, length(a)), age_gt45=function(a) a > 45,
               age35_65=function(a) a >= 35 & a <= 65)
dom <- as.vector(outer(grp, names(agedom), paste, sep='|'))
gkeys <- as.vector(outer(dom, colnames(GY), paste, sep='|'))
fitG <- list()
for (p in eras) {
  message('Gopalkrishnan JKn: ', p)
  z <- x[x$period == p, ]; yy <- GY[x$period == p, , drop=FALSE]
  z$design_stratum <- interaction(z$year, z$stratum, drop=TRUE)
  des <- svydesign(ids=~psu, strata=~design_stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  S <- sapply(dom, function(k) { pr <- strsplit(k, '|', fixed=TRUE)[[1]]
    as.numeric(z$alcohol_group == pr[1] & agedom[[pr[2]]](z$RIDAGEYR)) })
  theta <- function(w, data) {
    w <- as.numeric(w); den <- colSums(S*w)
    if (any(!is.finite(den) | den <= 0)) stop('Empty replicate domain ', p)
    num <- crossprod(S*w, yy)              # domains x scenarios
    as.vector(100*num/den)                 # column-major: matches gkeys ordering
  }
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  mu <- setNames(as.numeric(coef(est)), gkeys); V <- as.matrix(vcov(est)); dimnames(V) <- list(gkeys, gkeys)
  cases <- setNames(as.vector(crossprod(S, yy)), gkeys)
  fitG[[p]] <- list(mean=mu, cov=V, df=degf(rep), n=setNames(colSums(S), dom), cases=cases)
}
e1 <- fitG[['1999-2004']]; e3 <- fitG[['2013-2020']]
gk <- function(gr, ag, sc) paste(gr, ag, sc, sep='|')
gop_row <- function(gr, ag, sc) {
  rk <- gk(gr, ag, 'raw'); ck <- gk(gr, ag, sc)
  raw <- endpoint_contrast(e1, e3, setNames(1, rk)); cor <- endpoint_contrast(e1, e3, setNames(1, ck))
  rem <- endpoint_contrast(e1, e3, setNames(c(1, -1), c(rk, ck))); sh <- share_removed(e1, e3, rk, ck)
  data.frame(alcohol_group=gr, age_domain=ag, scenario=sc,
    multiplier_2009_2016=M, multiplier_2017_march2020=M,
    n_first=e1$n[paste(gr, ag, sep='|')], n_last=e3$n[paste(gr, ag, sep='|')],
    raw_change_pp=raw['estimate'], raw_ci_lower_pp=raw['ci_lower'], raw_ci_upper_pp=raw['ci_upper'],
    corrected_change_pp=cor['estimate'], corrected_ci_lower_pp=cor['ci_lower'], corrected_ci_upper_pp=cor['ci_upper'],
    removed_pp=rem['estimate'], removed_ci_lower_pp=rem['ci_lower'], removed_ci_upper_pp=rem['ci_upper'],
    share_removed_pct=sh['share'], share_ci_lower_pct=sh['share_lo'], share_ci_upper_pct=sh['share_hi'],
    share_guard_passed=as.logical(sh['guard']), design_df=raw['df'], row.names=NULL)
}
# ---------- reproduction check against Step 17 (16c)
ref17 <- read.csv(file.path(res, '17_gopalkrishnan_main', 'platelet_endpoint_impact.csv'), stringsAsFactors=FALSE)
for (gr in grp) for (ag in c('all_adults','age_gt45')) {
  mine <- gop_row(gr, ag, 'primary')
  ref <- ref17[ref17$variant == 'exclude_positive_only' & ref17$alcohol_group == gr & ref17$age_domain == ag, ]
  dif <- max(abs(c(mine$raw_change_pp - ref$raw_change_pp, mine$corrected_change_pp - ref$corrected_change_pp,
                   mine$corrected_ci_lower_pp - ref$corrected_ci_lower_pp, mine$removed_ci_upper_pp - ref$removed_ci_upper_pp,
                   mine$design_df - ref$design_df)))
  message(sprintf('Step 17 check %s %s: raw %.4f corrected %.4f (%.4f to %.4f); max abs diff = %.2e',
                  gr, ag, mine$raw_change_pp, mine$corrected_change_pp, mine$corrected_ci_lower_pp, mine$corrected_ci_upper_pp, dif))
  if (dif > 1e-8) stop('Failed to reproduce Step 17 headline')
}
# Between-group differences (increased minus not increased), same replicates => covariance kept
group_diff <- function(ag, sc) {
  ki <- function(s) gk('increased', ag, s); kn <- function(s) gk('not_increased', ag, s)
  w_raw <- setNames(c(1, -1), c(ki('raw'), kn('raw')))
  w_cor <- setNames(c(1, -1), c(ki(sc), kn(sc)))
  w_rem <- setNames(c(1, -1, -1, 1), c(ki('raw'), ki(sc), kn('raw'), kn(sc)))
  out <- lapply(list(raw_change=w_raw, corrected_change=w_cor, points_removed=w_rem),
                function(w) endpoint_contrast(e1, e3, w))
  do.call(rbind, lapply(names(out), function(nm) data.frame(age_domain=ag, scenario=sc,
    quantity=paste0('difference_in_', nm, '_increased_minus_not_increased'),
    estimate_pp=out[[nm]]['estimate'], se_pp=out[[nm]]['se'], ci_lower_pp=out[[nm]]['ci_lower'],
    ci_upper_pp=out[[nm]]['ci_upper'], design_df=out[[nm]]['df'], row.names=NULL)))
}
# Same contrast ignoring the between-group covariance (diagnostic only)
indep_se <- function(ag, sc) {
  V <- e1$cov + e3$cov
  ri <- c(gk('increased', ag, 'raw'), gk('increased', ag, sc)); rn <- c(gk('not_increased', ag, 'raw'), gk('not_increased', ag, sc))
  vi <- V[ri[1], ri[1]] + V[ri[2], ri[2]] - 2*V[ri[1], ri[2]]; vn <- V[rn[1], rn[1]] + V[rn[2], rn[2]] - 2*V[rn[1], rn[2]]
  sqrt(vi + vn)
}
# ---------- A
D <- do.call(rbind, lapply(c('all_adults','age_gt45'), function(ag) {
  gd <- group_diff(ag, 'primary')
  gd$se_if_groups_treated_independent_pp <- ifelse(grepl('points_removed', gd$quantity), indep_se(ag, 'primary'), NA)
  gd }))
Dg <- do.call(rbind, lapply(c('all_adults','age_gt45'), function(ag) do.call(rbind, lapply(grp, function(gr) gop_row(gr, ag, 'primary')))))
D$multiplier <- M
D$ci_method <- 'Gopalkrishnan main (exclude_positive_only), crude, eras 1999-2004 vs 2013-March 2020; both groups in one JKn replicate vector per era (domains); era covariances added; t on summed era degf'
write.csv(D, file.path(out, 'group_difference.csv'), row.names=FALSE)
write.csv(Dg, file.path(out, 'group_rows_primary.csv'), row.names=FALSE)

# ---------- B: ages 35-65
Fp <- list()
for (p in eras) for (gr in grp) for (sc in c('raw','primary')) {
  f <- fitG[[p]]; k <- gk(gr, 'age35_65', sc); se <- sqrt(max(0, f$cov[k, k])); q <- tq(f$df)
  Fp[[length(Fp) + 1]] <- data.frame(row_type='era_prevalence', period=p, alcohol_group=gr, scenario=sc,
    n=f$n[paste(gr, 'age35_65', sep='|')], cases=f$cases[k], estimate_pct=f$mean[k],
    ci_lower=f$mean[k] - q*se, ci_upper=f$mean[k] + q*se, design_df=f$df, row.names=NULL)
}
Fp <- do.call(rbind, Fp)
Fc <- do.call(rbind, lapply(grp, function(gr) gop_row(gr, 'age35_65', 'primary')))
Fd <- group_diff('age35_65', 'primary')
Fchg <- rbind(
  data.frame(row_type='endpoint_change', period='1999-2004 to 2013-2020', alcohol_group=Fc$alcohol_group, scenario='raw',
             n=paste(Fc$n_first, Fc$n_last, sep=' / '), cases=NA, estimate_pct=Fc$raw_change_pp,
             ci_lower=Fc$raw_ci_lower_pp, ci_upper=Fc$raw_ci_upper_pp, design_df=Fc$design_df),
  data.frame(row_type='endpoint_change', period='1999-2004 to 2013-2020', alcohol_group=Fc$alcohol_group, scenario='primary',
             n=paste(Fc$n_first, Fc$n_last, sep=' / '), cases=NA, estimate_pct=Fc$corrected_change_pp,
             ci_lower=Fc$corrected_ci_lower_pp, ci_upper=Fc$corrected_ci_upper_pp, design_df=Fc$design_df),
  data.frame(row_type='points_removed', period='1999-2004 to 2013-2020', alcohol_group=Fc$alcohol_group, scenario='primary',
             n=paste(Fc$n_first, Fc$n_last, sep=' / '), cases=NA, estimate_pct=Fc$removed_pp,
             ci_lower=Fc$removed_ci_lower_pp, ci_upper=Fc$removed_ci_upper_pp, design_df=Fc$design_df),
  data.frame(row_type='share_removed_pct', period='1999-2004 to 2013-2020', alcohol_group=Fc$alcohol_group, scenario='primary',
             n=paste(Fc$n_first, Fc$n_last, sep=' / '), cases=NA, estimate_pct=Fc$share_removed_pct,
             ci_lower=Fc$share_ci_lower_pct, ci_upper=Fc$share_ci_upper_pct, design_df=Fc$design_df),
  data.frame(row_type=Fd$quantity, period='1999-2004 to 2013-2020', alcohol_group='increased_minus_not_increased',
             scenario='primary', n=NA, cases=NA, estimate_pct=Fd$estimate_pp, ci_lower=Fd$ci_lower_pp,
             ci_upper=Fd$ci_upper_pp, design_df=Fd$design_df))
Fout <- rbind(Fp, Fchg)
Fout$published_value <- NA
Fout$published_source <- 'Not available: literature/reanalysis_extraction.csv records only that a 35-65 sensitivity analysis exists; no 35-65 estimates are extracted in the repo'
Fout$domain <- 'age 35-65 inclusive (domain of Gopalkrishnan main exclude_positive_only cohort); FIB-4 > 2.67 throughout'
write.csv(Fout, file.path(out, 'age35_65.csv'), row.names=FALSE)

# =========================================================== C: ALQ121 frequency mapping
g <- read.csv(file.path(res, '17_gopalkrishnan_main', 'participants.csv'), stringsAsFactors=FALSE)
h <- read.csv(file.path(res, '17_gopalkrishnan_main', 'main_harmonised.csv'), stringsAsFactors=FALSE)
h <- h[h$year == 2017, c('SEQN','alc_category','alc_qty','alc_ever2017','RIAGENDR')]
x <- g[g$eligible_exclude_positive_only == 1 & g$period %in% c('1999-2004','2013-2020'), ]
if (any(x$alcohol_group == 'unknown')) stop('Unknown alcohol group among eligible')
MAPS <- list(
  midpoint = c(0, 365, 286, 182, 104, 52, 30, 12, 9, 4.5, 1.5),
  lower    = c(0, 365, 260, 156, 104, 52, 24, 12, 7, 3, 1),
  upper    = c(0, 365, 312, 208, 104, 52, 36, 12, 11, 6, 2))
classify <- function(map) {
  k <- match(x$SEQN[x$year == 2017], h$SEQN); hh <- h[k, ]
  if (anyNA(k)) stop('2017 participants missing from harmonised file')
  freq <- map[hh$alc_category + 1]
  drinks <- ifelse(hh$alc_qty >= 1 & hh$alc_qty <= 95 & !(hh$alc_qty %in% c(77, 99)), hh$alc_qty, NA)
  gr <- freq*drinks*14/365
  gr[!is.na(freq) & freq == 0] <- 0; gr[!is.na(hh$alc_ever2017) & hh$alc_ever2017 == 2] <- 0
  grp <- x$alcohol_group
  inc <- (hh$RIAGENDR == 1 & gr >= 30) | (hh$RIAGENDR == 2 & gr >= 20)
  grp[x$year == 2017] <- ifelse(!is.na(inc) & inc, 'increased', 'not_increased')
  grp }
high_r <- as.numeric(x$fib4/ifelse(x$year >= 2009, M, 1) > x$fib4_threshold)
era_est <- function(era, grp) {
  ii <- which(x$period == era); z <- x[ii, ]; gz <- grp[ii]; y0 <- z$high_fib4; y1 <- high_r[ii]
  des <- svydesign(ids=~psu, strata=~cycle_stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  theta <- function(w, data) { w <- as.numeric(w); r <- c()
    for (G in c('increased','not_increased')) { j <- gz == G
      r <- c(r, sum(w[j]*y0[j])/sum(w[j]), sum(w[j]*y1[j])/sum(w[j])) }
    100*r }
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  list(mean=as.numeric(coef(est)), cov=as.matrix(vcov(est)), df=design_df(z$cycle_stratum, z$psu),
       n=c(sum(gz == 'increased'), sum(gz == 'not_increased')),
       cases=c(sum(z$high_fib4[gz == 'increased']), sum(z$high_fib4[gz == 'not_increased']))) }
rowsA <- list()
for (mp in names(MAPS)) {
  grp <- classify(MAPS[[mp]])
  a <- era_est('1999-2004', grp); b <- era_est('2013-2020', grp)
  chg <- b$mean - a$mean; V <- a$cov + b$cov; tt <- qt(.975, a$df + b$df)
  L <- list(inc_raw=c(1,0,0,0), inc_res=c(0,1,0,0), inc_att=c(1,-1,0,0), oth_raw=c(0,0,1,0), oth_res=c(0,0,0,1),
            oth_att=c(0,0,1,-1), diff_att=c(1,-1,-1,1))
  for (nm in names(L)) { l <- L[[nm]]; e <- sum(l*chg); s <- sqrt(as.numeric(t(l) %*% V %*% l))
    rowsA[[length(rowsA)+1]] <- data.frame(mapping=mp, quantity=nm, estimate_pp=e, ci_lower=e - tt*s, ci_upper=e + tt*s,
      n_increased_last_era=b$n[1], cases_increased_last_era=b$cases[1], n_other_last_era=b$n[2], df=a$df + b$df, row.names=NULL) }
}
A <- do.call(rbind, rowsA)
# Ratio of last- to first-era prevalence (the published "more than doubled"), main mapping (upper ends), without and
# with rescaling. Eras are independent samples: var(log ratio) = var_a/a^2 + var_b/b^2; CI exp(log r +/- t*se).
grpU <- classify(MAPS$upper); aU <- era_est('1999-2004', grpU); bU <- era_est('2013-2020', grpU)
rowsR <- list()
for (j in 1:4) { r <- bU$mean[j]/aU$mean[j]; se <- sqrt(aU$cov[j, j]/aU$mean[j]^2 + bU$cov[j, j]/bU$mean[j]^2); tt <- qt(.975, aU$df + bU$df)
  rowsR[[j]] <- data.frame(group=c('increased','increased','not_increased','not_increased')[j], scenario=c('none','boundary_86')[(j - 1) %% 2 + 1],
    first_era_pct=aU$mean[j], last_era_pct=bU$mean[j], ratio=r, ci_lower=exp(log(r) - tt*se), ci_upper=exp(log(r) + tt*se), df=aU$df + bU$df, row.names=NULL) }
write.csv(do.call(rbind, rowsR), file.path(out, 'prevalence_ratio.csv'), row.names=FALSE)
if (!identical(classify(MAPS$upper), x$alcohol_group)) stop('Main mapping does not reproduce the Step 16a/17a alcohol groups')
message('PASS: main ALQ121 mapping reproduces Table 4')
write.csv(A, file.path(out, 'alq121_mapping.csv'), row.names=FALSE)

# =========================================================== D: cohort characteristics
hh <- read.csv(file.path(res, '17_gopalkrishnan_main', 'main_harmonised.csv'), stringsAsFactors=FALSE)[, c('SEQN','RIDRETH1')]
y <- g[g$eligible_exclude_positive_only == 1, ]
y$RIDRETH1 <- hh$RIDRETH1[match(y$SEQN, hh$SEQN)]
wq <- function(v, w, p) { o <- order(v); v <- v[o]; cw <- cumsum(w[o])/sum(w); v[which(cw >= p)[1]] }
med <- function(v, w) sprintf('%s (%s to %s)', format(round(wq(v, w, .5), 2)), format(round(wq(v, w, .25), 2)), format(round(wq(v, w, .75), 2)))
RACE <- c('1'='Mexican American','2'='Other Hispanic','3'='Non-Hispanic White','4'='Non-Hispanic Black','5'='Other race incl. multiracial')
rowsC <- list()
for (era in c('1999-2004','2005-2012','2013-2020','all')) {
  z <- if (era == 'all') y else y[y$period == era, ]; w <- z$weight
  pc <- function(cond) sprintf('%.1f', 100*sum(w[cond])/sum(w))
  v <- c(n=format(nrow(z), big.mark=','), weighted_population_millions=sprintf('%.1f', sum(w)/1e6),
    age_mean_sd=sprintf('%.1f (%.1f)', sum(w*z$RIDAGEYR)/sum(w), sqrt(sum(w*(z$RIDAGEYR - sum(w*z$RIDAGEYR)/sum(w))^2)/sum(w))),
    female_pct=pc(z$RIAGENDR == 2), increased_alcohol_pct=pc(z$alcohol_group == 'increased'),
    hepatitis_unknown_pct=pc(z$hepatitis_status == 'unknown'),
    platelets_median=med(z$platelets, w), ast_median=med(z$ast, w), alt_median=med(z$alt, w), fib4_median=med(z$fib4, w),
    above_cutoff_pct=pc(z$high_fib4 == 1))
  for (r in names(RACE)) v[paste0('race_', RACE[r])] <- pc(!is.na(z$RIDRETH1) & z$RIDRETH1 == as.numeric(r))
  rowsC[[era]] <- data.frame(era=era, characteristic=names(v), value=unname(v), row.names=NULL)
}
write.csv(do.call(rbind, rowsC), file.path(out, 'cohort_characteristics.csv'), row.names=FALSE)

# =========================================================== E: converted 2017-March 2020 chemistry
# Same cohort, eras and JKn design as A; AST/ALT of the 2017-March 2020 files converted with the
# BIOPRO_J crossover equations (AST' = 1.018 AST + 3.762; ALT' = 1.013 ALT + 2.688), FIB-4 recomputed.
xp <- x$year >= 2009
ast2 <- ifelse(x$year >= 2017, 1.018*x$ast + 3.762, x$ast); alt2 <- ifelse(x$year >= 2017, 1.013*x$alt + 2.688, x$alt)
fib2 <- x$RIDAGEYR*ast2/(x$platelets*sqrt(alt2))
YC <- cbind(raw=as.numeric(fib2 > x$fib4_threshold), resc=as.numeric(fib2/ifelse(xp, M, 1) > x$fib4_threshold))
grp <- c('increased','not_increased'); fitC <- list(); dfs <- 0
for (p in c('1999-2004','2013-2020')) {
  ii <- x$period == p; z <- x[ii, ]; yy <- YC[ii, , drop=FALSE]
  z$design_stratum <- interaction(z$year, z$stratum, drop=TRUE)
  des <- svydesign(ids=~psu, strata=~design_stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  S <- sapply(grp, function(gr) as.numeric(z$alcohol_group == gr))
  theta <- function(w, data) { w <- as.numeric(w); as.vector(100*crossprod(S*w, yy)/colSums(S*w)) }
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  fitC[[p]] <- list(mean=as.numeric(coef(est)), cov=as.matrix(vcov(est)))
  dfs <- dfs + length(unique(paste(z$design_stratum, z$psu))) - length(unique(z$design_stratum)) }
keyC <- as.vector(outer(grp, colnames(YC), paste, sep='|'))
delta <- fitC[['2013-2020']]$mean - fitC[['1999-2004']]$mean; V <- fitC[['2013-2020']]$cov + fitC[['1999-2004']]$cov
names(delta) <- keyC; dimnames(V) <- list(keyC, keyC); qC <- qt(.975, dfs)
lin <- function(w) { w <- w[keyC]; w[is.na(w)] <- 0; names(w) <- keyC; e <- sum(w*delta); s <- sqrt(as.numeric(t(w) %*% V %*% w)); c(e, e - qC*s, e + qC*s) }
conv <- list()
for (gr in grp) {
  a <- lin(setNames(1, paste0(gr, '|raw'))); bb <- lin(setNames(1, paste0(gr, '|resc'))); cc <- lin(setNames(c(1, -1), paste0(gr, c('|raw','|resc'))))
  conv[[gr]] <- data.frame(group=gr, raw_change=a[1], raw_lo=a[2], raw_hi=a[3], rescaled_change=bb[1], rescaled_lo=bb[2], rescaled_hi=bb[3],
    attenuation=cc[1], attenuation_lo=cc[2], attenuation_hi=cc[3], df=dfs, row.names=NULL) }
dC <- lin(setNames(c(1, -1, -1, 1), c('increased|raw','increased|resc','not_increased|raw','not_increased|resc')))
conv$diff <- data.frame(group='increased_minus_not_increased', raw_change=NA, raw_lo=NA, raw_hi=NA, rescaled_change=NA, rescaled_lo=NA, rescaled_hi=NA,
  attenuation=dC[1], attenuation_lo=dC[2], attenuation_hi=dC[3], df=dfs, row.names=NULL)
write.csv(do.call(rbind, conv), file.path(out, 'converted_chemistry.csv'), row.names=FALSE)

writeLines(c('Step 17c: Gopalkrishnan et al. main analysis, sensitivity analyses. Code: scripts/17c_gopalkrishnan_sensitivity.R (make step17).',
  'Cohort: results/17_gopalkrishnan_main/participants.csv, eligible_exclude_positive_only == 1; eras 1999-2004 vs 2013-March 2020; crude;',
  '  outcome FIB-4 > 2.67 (> 3.25 above age 65). JKn within era, strata nested in cycle, domains inside each replicate; t on summed era df (99).',
  '  Reproduces Step 17 (16c) exclude_positive_only rows to 1e-8 (script stops otherwise).',
  'group_difference.csv: both drinking groups are domains of one replicate vector, so the difference in points removed uses the full joint',
  '  covariance; se_if_groups_treated_independent_pp is a diagnostic only. group_rows_primary.csv: per-group rows (read by Step 20d).',
  'age35_65.csv: ages 35-65 inclusive as a domain of the main cohort; published 35-65 values are not in the repository.',
  'prevalence_ratio.csv: 2013-March 2020 / 1999-2004 prevalence ratio by group, without and with boundary-based rescaling (main mapping); log-scale CI, eras independent.',
  'alq121_mapping.csv: ALQ121 occasions/year: midpoint 365,286,182,104,52,30,12,9,4.5,1.5; lower 365,260,156,104,52,24,12,7,3,1; upper (main, assumed) 365,312,208,104,52,36,12,11,6,2.',
  '  Crude prevalence above the authors\' cut-off; JKn within era (cycle-nested strata), eras independent, t on summed df. Midpoints reproduce Table 4.',
  'cohort_characteristics.csv: weighted characteristics (era-scaled weights as in Step 17), eligible main cohort; medians are weighted (Q1 to Q3).',
  'converted_chemistry.csv: 2017-March 2020 AST/ALT converted with the CDC BIOPRO_J backward equations; same design.',
  'Small domains leave some strata with one PSU; survey.lonely.psu = adjust and survey.adjust.domain.lonely = TRUE (warnings expected).'),
  file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 17c outputs to ', out)
