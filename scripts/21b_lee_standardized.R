# Step 21b: Lee et al. reproduction cohort, standardized comparison (not the reproduction estimand).
# Run: Rscript scripts/21b_lee_standardized.R   (part of make step21)
# Reads (does not modify): Step 09 Lee cohort, Step 08 scenarios. Writes only to results/21b_lee_standardized/.
#
# One survey logistic model per four-year period, high FIB-4 ~ six alcohol/MetS groups + natural spline
# of age (4 df, knots fixed from the pooled cohort) + sex + smoking; predictive margins averaged over ONE
# common population (the pooled 1999-2018 eligible cohort, survey weighted), without and with the
# boundary-based rescaling, measured and 2017-2018 chemistry-adjusted. JKn replicates within period
# refit every model, so raw and rescaled margins are paired. Change 1999-2002 -> 2015-2018 and
# attenuation: t on summed df. CIs are conditional on the standard population and the multiplier.
suppressPackageStartupMessages({ library(survey); library(splines) })
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '21b_lee_standardized')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
design_df <- function(stratum, psu) length(unique(paste(stratum, psu, sep='#'))) - length(unique(stratum))
sc <- read.csv(file.path(res, '08_correction_factors', 'sensitivity_scenarios.csv'), stringsAsFactors=FALSE)
M <- sc$platelet_multiplier[sc$scenario == 'boundary_86']
if (abs(M - 1.10627) > 1e-8) stop('Unexpected multiplier')
convA <- function(ast, yr) ifelse(yr == 2017, 1.018*ast + 3.762, ast)
convL <- function(alt, yr) ifelse(yr == 2017, 1.013*alt + 2.688, alt)
ci_row <- function(e, se, df) { q <- qt(.975, df); c(estimate=e, ci_lower=e - q*se, ci_upper=e + q*se, df=df) }

# =======================================================================
L <- read.csv(file.path(res, '09_reproduce_fib4', 'participants_analysis_population.csv'), stringsAsFactors=FALSE)
L <- L[L$eligible == 1, ]
if (nrow(L) != 42005) stop('Lee cohort is not 42,005')
groups <- c('none|no','nonheavy|no','heavy|no','none|yes','nonheavy|yes','heavy|yes')
L$group <- factor(paste(L$alcohol, L$mets, sep='|'), levels=groups)
if (anyNA(L$group) || anyNA(L$smoking)) stop('Missing group or smoking')
fibL <- list(measured=L$RIDAGEYR*L$ast/(L$platelets*sqrt(L$alt)))
fibL$bridged <- L$RIDAGEYR*convA(L$ast, L$year)/(L$platelets*sqrt(convL(L$alt, L$year)))
if (max(abs(fibL$measured - L$fib4)) > 1e-6) stop('Lee FIB-4 not reproduced')
postL <- L$year >= 2009
YL <- cbind(measured_raw=fibL$measured > 2.67, measured_resc=fibL$measured/ifelse(postL, M, 1) > 2.67,
            bridged_raw=fibL$bridged > 2.67, bridged_resc=fibL$bridged/ifelse(postL, M, 1) > 2.67)*1
basis <- ns(L$RIDAGEYR, df=4)
Xcov <- cbind(predict(basis, L$RIDAGEYR), female=as.numeric(L$sex == 2), smoker=as.numeric(L$smoking == 1))
G <- model.matrix(~group, L)[, -1]
# standard population: pooled eligible cohort, survey weights normalised to sum 1
wstd <- L$weight/sum(L$weight)
XstdCov <- cbind(1, matrix(0, nrow(L), ncol(G)), Xcov)
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
keysA <- as.vector(outer(groups, colnames(YL), paste, sep='@'))
fitA <- list()
for (p in periods) {
  ii <- which(L$period == p); z <- L[ii, ]
  X <- cbind(1, G[ii, ], Xcov[ii, ])
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  theta <- function(w, data) { w <- as.numeric(w); w <- w*length(w)/sum(w); o <- c()   # rescale: IRLS is unstable with raw weights
    for (k in colnames(YL)) {
      b <- suppressWarnings(glm.fit(X, YL[ii, k], weights=w, family=quasibinomial())$coefficients)
      b[is.na(b)] <- 0
      for (g in seq_along(groups)) { Xs <- XstdCov; if (g > 1) Xs[, 1 + g - 1] <- 1
        o[paste(groups[g], k, sep='@')] <- sum(wstd*plogis(drop(Xs %*% b))) } }
    100*o[keysA] }
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  fitA[[p]] <- list(mean=setNames(as.numeric(coef(est)), keysA), cov=as.matrix(vcov(est)), df=design_df(z$stratum, z$psu),
                    n=table(z$group), cases=tapply(z$high, z$group, sum))
  message('A: ', p)
}
rowsA <- list()
for (p in periods) for (j in seq_along(keysA)) { g <- sub('@.*', '', keysA[j]); k <- sub('.*@', '', keysA[j])
  r <- ci_row(fitA[[p]]$mean[j], sqrt(fitA[[p]]$cov[j, j]), fitA[[p]]$df)
  rowsA[[length(rowsA)+1]] <- data.frame(section='period_margin', group=g, series=k, period=p, estimate_pct=r[1], ci_lower=r[2], ci_upper=r[3],
    df=r[4], n=as.integer(fitA[[p]]$n[g]), cases=as.integer(fitA[[p]]$cases[g]), row.names=NULL) }
a <- fitA[['1999-2002']]; b <- fitA[['2015-2018']]; chg <- b$mean - a$mean; V <- a$cov + b$cov
for (g in groups) for (ch in c('measured','bridged')) {
  i0 <- match(paste(g, paste0(ch, '_raw'), sep='@'), keysA); i1 <- match(paste(g, paste0(ch, '_resc'), sep='@'), keysA)
  for (q in list(c('raw_change', 1, 0), c('rescaled_change', 0, 1), c('attenuation', 1, -1))) {
    l0 <- as.numeric(q[2]); l1 <- as.numeric(q[3]); e <- l0*chg[i0] + l1*chg[i1]
    if (q[1] == 'attenuation') { Vb <- b$cov; s <- sqrt(max(0, Vb[i0, i0] + Vb[i1, i1] - 2*Vb[i0, i1])); df <- a$df + b$df }
    else { s <- sqrt(max(0, l0^2*V[i0, i0] + l1^2*V[i1, i1] + 2*l0*l1*V[i0, i1])); df <- a$df + b$df }
    r <- ci_row(e, s, df)
    rowsA[[length(rowsA)+1]] <- data.frame(section=q[1], group=g, series=ch, period='1999-2002 to 2015-2018', estimate_pct=r[1],
      ci_lower=r[2], ci_upper=r[3], df=df, n=NA, cases=NA, row.names=NULL) } }
A <- do.call(rbind, rowsA)
write.csv(A, file.path(out, 'lee_standardized.csv'), row.names=FALSE)
writeLines(c('Step 21b: Lee et al. cohort, standardized comparison. Code: scripts/21b_lee_standardized.R (make step21).',
  'Per-period survey logistic model with ns(age, 4 df; pooled knots), sex, smoking, six groups; margins over the pooled 1999-2018 eligible cohort (weighted); JKn refits; t on summed df.'),
  file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 21b outputs to ', out)
