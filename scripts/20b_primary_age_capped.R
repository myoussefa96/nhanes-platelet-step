# Step 20b: primary all-adult analysis, with age capped at 80 in every cycle (consistent age coding).
# Run: Rscript scripts/20b_primary_age_capped.R   (part of make step20)
# Reads (does not modify): Step 09 full MEC population, Step 08 scenarios and factors, Step 02 adult
# means, Step 13 age standard and endpoint impacts (check), Step 15 boundary estimate, Step 20
# age-capped sensitivity (check). Writes only to results/20b_primary_age_capped/.
#
# NHANES top-coded age at 85 until 2005-2006 and at 80 from 2007-2008. FIB-4 here uses
# min(age, 80) in every cycle; age bands for standardization are unchanged (80+ is one band).
# The script first runs everything with age as recorded and stops unless it reproduces Step 13;
# it then runs with the cap and stops unless it reproduces the Step 20 (Table S8a) capped rows.
#
# A. Age-standardized prevalence by four-year period, all scenarios, both chemistries.
# B. Endpoint contrasts 1999-2002 -> 2015-2018 and -> 2011-2014: change without rescaling,
#    rescaled change, attenuation (paired JKn), share attenuated (delta method).
# C. Prevalence by two-year cycle (WTMEC2YR), no rescaling and reference rescaling.
# D. Assumed decline needed for 25/50/75% attenuation: point value from a fine grid; 95% CI by
#    test inversion (Woodruff-type): the declines on a 0.1% grid at which the target share lies
#    inside the paired CI for the share attenuated.
# E. Reference rescaling with the multiplier's sampling uncertainty propagated (as Step 20d).
# F. Change and attenuation within age bands (crude within band).
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '20b_primary_age_capped')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
design_df <- function(stratum, psu) length(unique(paste(stratum, psu, sep='#'))) - length(unique(stratum))
tq <- function(df) qt(0.975, df)

d <- read.csv(file.path(res, '09_reproduce_fib4', 'participants_analysis_population_mec.csv'), stringsAsFactors=FALSE)
if ('RIDSTATR' %in% names(d)) d <- d[d$RIDSTATR == 2, ]
d <- d[is.finite(d$RIDAGEYR) & d$RIDAGEYR >= 20 & is.finite(d$ast) & d$ast >= 0 &
       is.finite(d$alt) & d$alt > 0 & is.finite(d$platelets) & d$platelets > 0 &
       is.finite(d$weight) & d$weight > 0 & !is.na(d$stratum) & !is.na(d$psu), ]
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
cc <- read.csv(file.path(res, '13_whole_population', 'cohort_counts.csv'), stringsAsFactors=FALSE)
if (!identical(as.integer(table(d$period)[periods]), as.integer(cc$n[match(periods, cc$period)])))
  stop('Cohort does not match Step 13 counts')
age_levels <- c('20-39','40-59','60-79','80+')
d$age_band <- cut(d$RIDAGEYR, c(20,40,60,80,Inf), right=FALSE, labels=age_levels)
std <- read.csv(file.path(res, '13_whole_population', 'age_standard_used.csv'), stringsAsFactors=FALSE)
std <- std[match(age_levels, std$age_band), ]

# ------------------------------------------------------------------ multipliers
r08 <- file.path(res, '08_correction_factors')
sc <- read.csv(file.path(r08, 'sensitivity_scenarios.csv'), stringsAsFactors=FALSE)
M <- sc$platelet_multiplier[sc$scenario == 'boundary_86']
if (abs(M - 1.10627) > 1e-8) stop('Unexpected boundary_86 multiplier')
decl100 <- 1 - 1/sc$platelet_multiplier[sc$scenario == 'adult_fraction_100']
post <- d$year >= 2009
F <- list()
for (s in c('none','adult_fraction_25','adult_fraction_50','adult_fraction_75','boundary_86','adult_fraction_100','child_full'))
  F[[s]] <- ifelse(post, sc$platelet_multiplier[sc$scenario == s], 1)
ages <- read.csv(file.path(r08, 'age_specific_factors.csv'), stringsAsFactors=FALSE)
mult <- rep(NA_real_, nrow(d))
for (i in seq_len(nrow(ages))) { hit <- d$RIDAGEYR >= ages$age_min[i] & d$RIDAGEYR <= ages$age_max[i]; mult[hit] <- ages$platelet_multiplier[i] }
if (anyNA(mult)) stop('Missing age factors')
F[['adult_age_specific']] <- ifelse(post, mult, 1)
pct <- read.csv(file.path(r08, 'percentile_factors.csv'), stringsAsFactors=FALSE)
q <- pct[pct$age_group == 'age20plus', ]; q <- q[order(q$observed_platelet_anchor), ]
xp <- q$observed_platelet_anchor; fp <- q$target_platelet_anchor
mapped <- approx(xp, fp, xout=d$platelets, rule=2)$y
lo <- d$platelets < xp[1]; hi <- d$platelets > tail(xp, 1)
mapped[lo] <- d$platelets[lo]*fp[1]/xp[1]; mapped[hi] <- d$platelets[hi]*tail(fp, 1)/tail(xp, 1)
F[['percentile_age20plus']] <- ifelse(post, mapped/d$platelets, 1)
cyc <- read.csv(file.path(r08, 'cycle_specific_factors.csv'), stringsAsFactors=FALSE)
F[['child_cycle_specific']] <- ifelse(post, cyc$platelet_multiplier[match(d$year, cyc$year)], 1)
pm <- read.csv(file.path(res, '02_platelet_means', 'platelet_summary_age20plus.csv'), stringsAsFactors=FALSE)
m2017 <- M * pm$weighted_mean[pm$year == 2015] / pm$weighted_mean[pm$year == 2017]
F[['partial_recovery']] <- ifelse(d$year >= 2017, m2017, ifelse(post, M, 1))
F[['reverse_scale']] <- ifelse(d$year < 2009, 1/M, 1)
grid <- round(seq(0, 0.13, by=0.001), 3)                       # assumed declines for Table S14 inversion
for (g in grid) F[[sprintf('decline_%.3f', g)]] <- ifelse(post, 1/(1 - g), 1)
if (any(!vapply(F, function(z) all(is.finite(z) & z > 0), logical(1)))) stop('Invalid multipliers')

conv <- function() { ast <- d$ast; alt <- d$alt; b <- d$year == 2017
  ast[b] <- 1.018*ast[b] + 3.762; alt[b] <- 1.013*alt[b] + 2.688; list(ast=ast, alt=alt) }
CH <- list(measured=list(ast=d$ast, alt=d$alt), bridged=conv())

run <- function(age_cap) {
  age <- if (age_cap) pmin(d$RIDAGEYR, 80) else d$RIDAGEYR
  keys <- as.vector(outer(names(F), names(CH), paste, sep='|'))
  Y <- matrix(NA_real_, nrow(d), length(keys), dimnames=list(NULL, keys))
  for (s in names(F)) for (ch in names(CH))
    Y[, paste(s, ch, sep='|')] <- as.numeric(age*CH[[ch]]$ast/(d$platelets*F[[s]]*sqrt(CH[[ch]]$alt)) > 2.67)
  bandkeys <- as.vector(outer(c('none','boundary_86'), names(CH), paste, sep='|'))
  PR <- list(); rowsA <- list()
  for (p in periods) {
    ii <- which(d$period == p); z <- d[ii, ]; yy <- Y[ii, , drop=FALSE]
    des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
    rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
    theta <- function(w, data) { w <- as.numeric(w); r <- numeric(ncol(yy)); band <- c()
      for (a in seq_along(age_levels)) { idx <- which(z$age_band == age_levels[a])
        pa <- colSums(yy[idx, , drop=FALSE]*w[idx])/sum(w[idx])
        r <- r + std$share[a]*pa; band <- c(band, pa[bandkeys]) }
      100*c(r, band) }
    est <- withReplicates(rep, theta, return.replicates=FALSE)
    PR[[p]] <- list(mean=as.numeric(coef(est)), cov=as.matrix(vcov(est)), df=design_df(z$stratum, z$psu))
    k <- length(keys); se <- sqrt(pmax(0, diag(PR[[p]]$cov)))[1:k]; tt <- tq(PR[[p]]$df)
    rowsA[[p]] <- data.frame(period=p, key=keys, prevalence_pct=PR[[p]]$mean[1:k],
      ci_lower=PR[[p]]$mean[1:k] - tt*se, ci_upper=PR[[p]]$mean[1:k] + tt*se, n=nrow(z), df=PR[[p]]$df)
  }
  k <- length(keys)
  bnames <- as.vector(t(outer(age_levels, bandkeys, paste, sep='|')))
  endpoint <- function(p0, p1) {
    a <- PR[[p0]]; b <- PR[[p1]]; chg <- b$mean - a$mean; V <- a$cov + b$cov; tt <- tq(a$df + b$df)
    rows <- list()
    for (j in seq_len(k)) { s <- sub('\\|.*', '', keys[j]); ch <- sub('.*\\|', '', keys[j])
      r <- match(paste('none', ch, sep='|'), keys)
      A <- chg[r]; Bc <- chg[j]; rem <- A - Bc
      seA <- sqrt(V[r, r]); seB <- sqrt(V[j, j]); seR <- sqrt(max(0, V[r, r] + V[j, j] - 2*V[r, j]))
      sh <- shl <- shu <- NA_real_
      if (s != 'none' && (A - tt*seA > 0 || A + tt*seA < 0)) {
        sh <- 100*rem/A; g <- c(100*Bc/A^2, -100/A)
        ses <- sqrt(max(0, g[1]^2*V[r, r] + g[2]^2*V[j, j] + 2*g[1]*g[2]*V[r, j])); shl <- sh - tt*ses; shu <- sh + tt*ses }
      rows[[j]] <- data.frame(contrast=paste(p0, p1, sep=' to '), scenario=s, chemistry=ch,
        raw_change_pp=A, raw_ci_lower=A - tt*seA, raw_ci_upper=A + tt*seA,
        rescaled_change_pp=Bc, rescaled_ci_lower=Bc - tt*seB, rescaled_ci_upper=Bc + tt*seB,
        attenuation_pp=rem, attenuation_ci_lower=rem - tt*seR, attenuation_ci_upper=rem + tt*seR,
        share_pct=sh, share_ci_lower=shl, share_ci_upper=shu, df=a$df + b$df, row.names=NULL) }
    E <- do.call(rbind, rows)
    # within age bands (crude within band)
    rowsF <- list()
    for (bn in age_levels) for (ch in names(CH)) {
      i0 <- k + match(paste(bn, 'none', ch, sep='|'), bnames); i1 <- k + match(paste(bn, 'boundary_86', ch, sep='|'), bnames)
      A <- chg[i0]; Bc <- chg[i1]; rem <- A - Bc
      rowsF[[length(rowsF)+1]] <- data.frame(contrast=paste(p0, p1, sep=' to '), age_band=bn, chemistry=ch,
        prev_first_pct=a$mean[i0], prev_last_pct=b$mean[i0],
        raw_change_pp=A, raw_ci_lower=A - tt*sqrt(V[i0, i0]), raw_ci_upper=A + tt*sqrt(V[i0, i0]),
        rescaled_change_pp=Bc, rescaled_ci_lower=Bc - tt*sqrt(V[i1, i1]), rescaled_ci_upper=Bc + tt*sqrt(V[i1, i1]),
        attenuation_pp=rem, attenuation_ci_lower=rem - tt*sqrt(max(0, V[i0, i0] + V[i1, i1] - 2*V[i0, i1])),
        attenuation_ci_upper=rem + tt*sqrt(max(0, V[i0, i0] + V[i1, i1] - 2*V[i0, i1])), row.names=NULL) }
    list(E=E, F=do.call(rbind, rowsF)) }
  list(A=do.call(rbind, rowsA), main=endpoint('1999-2002', '2015-2018'), e2014=endpoint('1999-2002', '2011-2014'), age=age)
}

# ------------------------------------------------------------- check: uncapped reproduces Step 13
message('Uncapped run (check against Step 13)...')
U <- run(FALSE)
s13 <- read.csv(file.path(res, '13_whole_population', 'age_standardized_endpoint_impact.csv'), stringsAsFactors=FALSE)
nchk <- 0
for (i in seq_len(nrow(s13))) { e <- U$main$E[U$main$E$scenario == s13$platelet_scenario[i] & U$main$E$chemistry == s13$chemistry[i], ]
  if (!nrow(e)) next
  if (abs(e$rescaled_change_pp - s13$corrected_change_pp[i]) > 1e-8 || abs(e$rescaled_ci_upper - s13$corrected_ci_upper_pp[i]) > 1e-6 ||
      abs(e$attenuation_ci_lower - s13$removed_ci_lower_pp[i]) > 1e-6) stop('Uncapped run does not reproduce Step 13: ', s13$platelet_scenario[i])
  nchk <- nchk + 1 }
message(sprintf('PASS: uncapped run reproduces %d Step 13 rows', nchk))
rm(U); invisible(gc())

# ------------------------------------------------------------- primary: age capped at 80
message('Age-capped run...')
C <- run(TRUE)
chk <- function(s, ch, val, what) { e <- C$main$E[C$main$E$scenario == s & C$main$E$chemistry == ch, ]
  v <- if (what == 'raw') e$raw_change_pp else e$rescaled_change_pp
  if (abs(v - val) > 0.006) stop(sprintf('Capped %s %s %s = %.3f, Table S8a %.2f', s, ch, what, v, val)) }
chk('boundary_86', 'bridged', 1.69, 'raw'); chk('boundary_86', 'bridged', 0.54, 'res')
chk('adult_fraction_100', 'bridged', 0.44, 'res'); chk('boundary_86', 'measured', 1.27, 'raw'); chk('boundary_86', 'measured', 0.35, 'res')
message('PASS: capped run reproduces the Table S8a age-capped rows')
A <- C$A; A$scenario <- sub('\\|.*', '', A$key); A$chemistry <- sub('.*\\|', '', A$key); A$key <- NULL
write.csv(A[!grepl('^decline_', A$scenario), ], file.path(out, 'period_prevalence.csv'), row.names=FALSE)
B <- rbind(C$main$E, C$e2014$E)
write.csv(B[!grepl('^decline_', B$scenario), ], file.path(out, 'endpoint_impact.csv'), row.names=FALSE)
write.csv(rbind(C$main$F, C$e2014$F), file.path(out, 'age_band_changes.csv'), row.names=FALSE)
# Share of the age-standardized rise and attenuation contributed by ages >= 60 (standard share x band change)
AB <- rbind(C$main$F, C$e2014$F); AB$std_share <- std$share[match(AB$age_band, std$age_band)]
rowsG <- list()
for (cn in unique(AB$contrast)) for (ch in unique(AB$chemistry)) { z <- AB[AB$contrast == cn & AB$chemistry == ch, ]; old <- z$age_band %in% c('60-79','80+')
  rowsG[[length(rowsG)+1]] <- data.frame(contrast=cn, chemistry=ch, rise_pp=sum(z$std_share*z$raw_change_pp),
    pct_of_rise_age60plus=100*sum((z$std_share*z$raw_change_pp)[old])/sum(z$std_share*z$raw_change_pp),
    attenuation_pp=sum(z$std_share*z$attenuation_pp), pct_of_attenuation_age60plus=100*sum((z$std_share*z$attenuation_pp)[old])/sum(z$std_share*z$attenuation_pp), row.names=NULL) }
write.csv(do.call(rbind, rowsG), file.path(out, 'age60_contribution.csv'), row.names=FALSE)

# ------------------------------------------------------------- C. by two-year cycle
age <- C$age
rowsC <- list()
for (yr in sort(unique(d$year))) {
  ii <- which(d$year == yr); z <- d[ii, ]; z$weight <- z$WTMEC2YR
  if (any(!is.finite(z$weight) | z$weight <= 0)) stop('Missing WTMEC2YR ', yr)
  keys <- c(); Y <- NULL
  for (ch in names(CH)) for (s in c('none','boundary_86')) {
    Y <- cbind(Y, as.numeric(age[ii]*CH[[ch]]$ast[ii]/(d$platelets[ii]*F[[s]][ii]*sqrt(CH[[ch]]$alt[ii])) > 2.67)); keys <- c(keys, paste(s, ch, sep='|')) }
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  theta <- function(w, data) { w <- as.numeric(w); r <- numeric(ncol(Y))
    for (a in seq_along(age_levels)) { idx <- which(z$age_band == age_levels[a]); r <- r + std$share[a]*colSums(Y[idx, , drop=FALSE]*w[idx])/sum(w[idx]) }
    100*r }
  est <- withReplicates(rep, theta, return.replicates=FALSE); se <- sqrt(diag(as.matrix(vcov(est)))); df <- design_df(z$stratum, z$psu)
  for (j in seq_along(keys)) rowsC[[length(rowsC)+1]] <- data.frame(cycle=sprintf('%d-%d', yr, yr+1), scenario=sub('\\|.*', '', keys[j]),
    chemistry=sub('.*\\|', '', keys[j]), prevalence_pct=coef(est)[j], ci_lower=coef(est)[j] - tq(df)*se[j], ci_upper=coef(est)[j] + tq(df)*se[j],
    df=df, n=nrow(z), row.names=NULL)
}
write.csv(do.call(rbind, rowsC), file.path(out, 'by_cycle.csv'), row.names=FALSE)

# Within-era linear trend of age-standardized prevalence (1999-2008 and 2009-2018 separately), without and with
# rescaling: least-squares slope on cycle start year, in percentage points per 10 years. Cycles are independent
# samples, so var(slope) = sum(a_i^2 var_i) with a_i the slope weights; var_i from each cycle's CI (t on its df);
# Satterthwaite df.
BC <- do.call(rbind, rowsC); BC$year <- as.numeric(substr(BC$cycle, 1, 4))
rowsT <- list()
for (sc in c('none','boundary_86')) for (ch in c('measured','bridged')) for (era in c('1999-2008','2009-2018')) {
  z <- BC[BC$scenario == sc & BC$chemistry == ch & (if (era == '1999-2008') BC$year < 2009 else BC$year >= 2009), ]
  z <- z[order(z$year), ]; x <- z$year - mean(z$year); a <- x/sum(x^2)
  v <- ((z$ci_upper - z$ci_lower)/(2*qt(.975, z$df)))^2
  b <- 10*sum(a*z$prevalence_pct); se <- 10*sqrt(sum(a^2*v)); dfs <- sum(a^2*v)^2/sum((a^2*v)^2/z$df)
  rowsT[[length(rowsT)+1]] <- data.frame(scenario=sc, chemistry=ch, era=era, cycles=nrow(z), slope_pp_per_10y=b,
    ci_lower=b - qt(.975, dfs)*se, ci_upper=b + qt(.975, dfs)*se, df_satterthwaite=dfs, row.names=NULL) }
write.csv(do.call(rbind, rowsT), file.path(out, 'within_era_trend.csv'), row.names=FALSE)

# ------------------------------------------------------------- D. decline needed (fine grid + inversion)
early <- d$period == '1999-2002'; late <- d$period == '2015-2018'
stdp <- function(y, ix) { s <- 0
  for (a in seq_along(age_levels)) { j <- ix & d$age_band == age_levels[a]; s <- s + std$share[a]*sum(y[j]*d$weight[j])/sum(d$weight[j]) }
  100*s }
fib <- lapply(CH, function(x) age*x$ast/(d$platelets*sqrt(x$alt)))
chg_at <- function(m, ch) { y <- as.numeric(fib[[ch]]/ifelse(post, m, 1) > 2.67); stdp(y, late) - stdp(y, early) }
rowsD <- list(); E <- C$main$E
for (ch in names(CH)) {
  raw <- chg_at(1, ch)
  fine <- seq(0, 0.13, by=0.00005)
  shf <- vapply(fine, function(g) 100*(raw - chg_at(1/(1 - g), ch))/raw, numeric(1))
  gE <- E[grepl('^decline_', E$scenario) & E$chemistry == ch, ]
  gE$decline <- as.numeric(sub('decline_', '', gE$scenario))
  for (target in c(25, 50, 75)) {
    pt <- fine[which(shf >= target)[1]]
    inside <- gE$decline[!is.na(gE$share_ci_lower) & gE$share_ci_lower <= target & gE$share_ci_upper >= target]
    rowsD[[length(rowsD)+1]] <- data.frame(chemistry=ch, target_share_pct=target, decline_pct=100*pt,
      decline_ci_lower_pct=100*min(inside), decline_ci_upper_pct=100*max(inside),
      share_of_prepost_difference=pt/decl100, multiplier=1/(1 - pt), raw_change_pp=raw,
      rescaled_change_pp=chg_at(1/(1 - pt), ch), row.names=NULL) }
  g <- gE[order(gE$decline), c('decline','rescaled_change_pp','rescaled_ci_lower','rescaled_ci_upper','attenuation_pp','share_pct','share_ci_lower','share_ci_upper')]
  g$chemistry <- ch
  write.csv(g, file.path(out, sprintf('grid_%s.csv', ch)), row.names=FALSE)
}
# Same grid for the 1999-2002 to 2011-2014 contrast (before the 2017-2018 chemistry change; both chemistries identical)
g4 <- C$e2014$E
g4 <- g4[grepl('^decline_', g4$scenario) & g4$chemistry == 'measured', ]
g4$decline <- as.numeric(sub('decline_', '', g4$scenario))
g4 <- g4[order(g4$decline), c('decline','raw_change_pp','rescaled_change_pp','rescaled_ci_lower','rescaled_ci_upper','attenuation_pp','share_pct','share_ci_lower','share_ci_upper')]
write.csv(g4, file.path(out, 'grid_to_2011_2014.csv'), row.names=FALSE)
write.csv(do.call(rbind, rowsD), file.path(out, 'decline_needed.csv'), row.names=FALSE)

# ------------------------------------------------------------- E. multiplier uncertainty (as Step 20d)
set.seed(20261206); NB <- 4000
bs <- read.csv(file.path(res, '15_cycle_boundaries', 'boundary_steps.csv'), stringsAsFactors=FALSE)
r <- bs[bs$age_group == 'age20plus' & bs$earlier_year == 2007 & bs$model == 'age_sex', ]
Mdraw <- exp(-(r$log_coef + r$log_se*rt(NB, r$df)))
rowsE <- list()
for (ch in names(CH)) {
  raw <- chg_at(1, ch); sim <- vapply(Mdraw, function(m) chg_at(m, ch), numeric(1))
  e <- E[E$scenario == 'boundary_86' & E$chemistry == ch, ]; tt <- tq(e$df)
  if (abs(chg_at(M, ch) - e$rescaled_change_pp) > 1e-8) stop('Point mismatch in E')
  S <- cbind(rescaled=sim, attenuation=raw - sim, share=100*(raw - sim)/raw)
  cond <- list(rescaled=c(e$rescaled_change_pp, e$rescaled_ci_lower, e$rescaled_ci_upper),
               attenuation=c(e$attenuation_pp, e$attenuation_ci_lower, e$attenuation_ci_upper),
               share=c(e$share_pct, e$share_ci_lower, e$share_ci_upper))
  for (qn in names(cond)) { x <- cond[[qn]]; sc_ <- (x[3] - x[2])/(2*tt); sm <- sd(S[, qn]); st <- sqrt(sc_^2 + sm^2)
    rowsE[[length(rowsE)+1]] <- data.frame(chemistry=ch, quantity=qn, estimate=x[1], cond_ci_lower=x[2], cond_ci_upper=x[3],
      se_conditional=sc_, se_multiplier=sm, total_ci_lower=x[1] - tt*st, total_ci_upper=x[1] + tt*st, df=e$df, row.names=NULL) }
}
write.csv(do.call(rbind, rowsE), file.path(out, 'multiplier_uncertainty.csv'), row.names=FALSE)
writeLines(c('Step 20b: primary all-adult analysis with age capped at 80 in every cycle. Code: scripts/20b_primary_age_capped.R (make step20).',
  'FIB-4 uses min(age, 80); standardization bands 20-39/40-59/60-79/80+ and the Step 13 pooled standard are unchanged.',
  'Checks: an uncapped run reproduces Step 13 to 1e-6; the capped run reproduces the Step 20 (Table S8a) capped rows.',
  'A/B: Step 13 machinery (period JKn, joint scenario covariance, periods independent, t on summed df).',
  'C: two-year cycles, WTMEC2YR, JKn within cycle. D: decline point from a 0.005% grid; CI by inverting the paired share CI over a 0.1% grid.',
  'E: Step 20d method, 4,000 t(32) draws of log M, seed 20261206. F: crude prevalence within age bands, same design.',
  'Files: period_prevalence (A), endpoint_impact (B), by_cycle (C), decline_needed, grid_<chemistry> and grid_to_2011_2014 (D), age60_contribution (F: share of rise and attenuation from ages >= 60), within_era_trend (C: linear slope within 1999-2008 and 2009-2018, pp per 10 years, independent cycles, Satterthwaite df), multiplier_uncertainty (E), age_band_changes (F).'),
  file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 20b outputs to ', out)
