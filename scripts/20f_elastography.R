# Step 20f: 2017-2018 liver stiffness by FIB-4 group (exploratory).
# Run: Rscript scripts/20f_elastography.R   (part of make step20)
# Reads (does not modify): Step 08 scenarios, Step 09 full MEC population, raw 2017-2018 files LUX_J
# (elastography; downloaded by scripts/01_download_nhanes.py), BMX_J and DIQ_J.
# Writes only to results/20f_elastography/.
#
# Groups: A <= 2.67; B 2.67 < FIB-4 <= 2.67 x 1.10627 (the adults moved below the threshold by the
# boundary-based rescaling); C above that. FIB-4 with age capped at 80 and AST/ALT chemistry-adjusted
# (main) or as measured. Complete elastography exams (LUAXSTAT = 1: fasting >= 3 h, >= 10 valid
# measures, IQR/median < 30%). 2-year MEC weights, single-cycle design. Weighted median stiffness,
# % >= 8.0, >= 9.7 and >= 13.6 kPa, characteristics; and margins of stiffness >= 9.7 kPa (and >= 8.0)
# by group adjusted for age (natural spline, 3 df) and sex, with paired JKn contrasts B - A and C - B.
suppressPackageStartupMessages({ library(survey); library(splines); library(haven) })
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results'); raw <- file.path(root, 'nhanes_data', 'raw')
out <- file.path(res, '20f_elastography')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
design_df <- function(stratum, psu) length(unique(paste(stratum, psu, sep='#'))) - length(unique(stratum))
sc <- read.csv(file.path(res, '08_correction_factors', 'sensitivity_scenarios.csv'), stringsAsFactors=FALSE)
M <- sc$platelet_multiplier[sc$scenario == 'boundary_86']
if (abs(M - 1.10627) > 1e-8) stop('Unexpected multiplier')
EQ <- list(ast=c(a=1.018, b=3.762), alt=c(a=1.013, b=2.688))
conv <- function(x, yr, e) ifelse(yr == 2017, e[['a']]*x + e[['b']], x)
qt975 <- function(df) qt(.975, df)
# Bounded 95% CI for a proportion p (0-1) with standard error se: logit scale, t on df (delta method).
logit_ci <- function(p, se, df) { if (!is.finite(p) || p <= 0 || p >= 1) return(c(NA, NA))
  s <- se/(p*(1 - p)); plogis(qlogis(p) + c(-1, 1)*qt975(df)*s) }

D0 <- read.csv(file.path(res, '09_reproduce_fib4', 'participants_analysis_population_mec.csv'), stringsAsFactors=FALSE)
D0 <- D0[D0$RIDSTATR == 2 & is.finite(D0$WTMEC2YR) & D0$WTMEC2YR > 0 & !is.na(D0$SDMVSTRA) & !is.na(D0$SDMVPSU), ]
D0$plt_ok <- is.finite(D0$platelets) & D0$platelets > 0
D0$analytic <- with(D0, is.finite(RIDAGEYR) & RIDAGEYR >= 20 & is.finite(ast) & ast >= 0 & is.finite(alt) & alt > 0 & plt_ok)
D0$cycle <- sprintf('%d-%d', D0$year, D0$year + 1)
A0 <- D0[D0$analytic, ]
A0$ageC <- pmin(A0$RIDAGEYR, 80)
A0$astB <- conv(A0$ast, A0$year, EQ$ast); A0$altB <- conv(A0$alt, A0$year, EQ$alt)
A0$fibB <- A0$ageC*A0$astB/(A0$platelets*sqrt(A0$altB)); A0$fibM <- A0$ageC*A0$ast/(A0$platelets*sqrt(A0$alt))
A0$compB <- A0$ageC*A0$astB/sqrt(A0$altB); A0$compM <- A0$ageC*A0$ast/sqrt(A0$alt)

# ======================================================================= elastography
lux <- as.data.frame(read_xpt(file.path(raw, '2017', 'LUX_J.xpt')))
bmx <- as.data.frame(read_xpt(file.path(raw, '2017', 'BMX_J.xpt')))[, c('SEQN','BMXBMI')]
diq <- as.data.frame(read_xpt(file.path(raw, '2017', 'DIQ_J.xpt')))[, c('SEQN','DIQ010')]
e <- A0[A0$year == 2017, ]
e <- merge(e, lux[, c('SEQN','LUAXSTAT','LUXSMED','LUXCAPM')], by='SEQN', all.x=TRUE)
e <- merge(e, bmx, by='SEQN', all.x=TRUE); e <- merge(e, diq, by='SEQN', all.x=TRUE)
up <- 2.67*M
grp <- function(f) factor(ifelse(f <= 2.67, 'A', ifelse(f <= up, 'B', 'C')), levels=c('A','B','C'))
e$gB <- grp(e$fibB); e$gM <- grp(e$fibM)
e$complete <- !is.na(e$LUAXSTAT) & e$LUAXSTAT == 1 & is.finite(e$LUXSMED)
e$lsm8 <- as.numeric(e$LUXSMED >= 8); e$lsm97 <- as.numeric(e$LUXSMED >= 9.7); e$lsm136 <- as.numeric(e$LUXSMED >= 13.6)
e$female <- as.numeric(e$RIAGENDR == 2)
e$diabetes <- ifelse(e$DIQ010 %in% c(1, 2, 3), as.numeric(e$DIQ010 == 1), NA_real_)
e$heavy <- ifelse(e$alcohol %in% c('none', 'nonheavy', 'heavy'), as.numeric(e$alcohol == 'heavy'), NA_real_)
desE <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~WTMEC2YR, data=e, nest=TRUE)
dfE <- design_df(e$SDMVSTRA, e$SDMVPSU); qE <- qt975(dfE)
rowsA <- list()
addA <- function(chem, g, measure, est, lo, hi, n) rowsA[[length(rowsA)+1]] <<- data.frame(chemistry=chem, group=g, measure=measure,
  estimate=as.numeric(est), ci_lower=as.numeric(lo), ci_upper=as.numeric(hi), n=n, df=dfE, row.names=NULL)
for (chem in c('bridged','measured')) {
  gv <- if (chem == 'bridged') 'gB' else 'gM'
  for (g in c('A','B','C')) {
    ing <- e[[gv]] == g
    m <- svymean(~as.numeric(complete), subset(desE, ing)); b <- 100*logit_ci(coef(m), SE(m), dfE)
    addA(chem, g, 'pct_with_complete_exam', 100*coef(m), b[1], b[2], sum(ing))
    addA(chem, g, 'count_complete_exam', sum(ing & e$complete), NA, NA, sum(ing))  # unweighted
    sd <- subset(desE, ing & complete)
    nn <- sum(ing & e$complete)
    q <- svyquantile(~LUXSMED, sd, 0.5, ci=TRUE, df=dfE); ci <- confint(q)
    addA(chem, g, 'median_lsm_kpa', coef(q), ci[1], ci[2], nn)
    q <- svyquantile(~LUXCAPM, sd, 0.5, ci=TRUE, df=dfE, na.rm=TRUE); ci <- confint(q)
    addA(chem, g, 'median_cap_dbm', coef(q), ci[1], ci[2], nn)
    for (v in c('lsm8','lsm97','lsm136','female','diabetes','heavy')) { m <- svymean(as.formula(paste0('~', v)), sd, na.rm=TRUE)
      b <- 100*logit_ci(coef(m), SE(m), dfE); addA(chem, g, paste0('pct_', v), 100*coef(m), b[1], b[2], sum(!is.na(e[[v]][ing & e$complete]))) }
    for (v in c('lsm8','lsm97','lsm136')) addA(chem, g, paste0('count_', v), sum(e[[v]][ing & e$complete]), NA, NA, nn)  # unweighted
    astv <- if (chem == 'bridged') 'astB' else 'ast'  # AST on the panel's own chemistry scale
    for (v in c('RIDAGEYR','BMXBMI','platelets',astv)) { m <- svymean(as.formula(paste0('~', v)), sd, na.rm=TRUE)
      addA(chem, g, paste0('mean_', if (v == astv) 'ast' else v), coef(m), coef(m) - qE*SE(m), coef(m) + qE*SE(m), nn) }
  }
}
# adjusted margins of LSM >= 9.7 (and >= 8.0) by group, age spline + sex, paired JKn contrasts
ec <- e[e$complete, ]
bas <- ns(ec$RIDAGEYR, df=3)
Xc <- cbind(predict(bas, ec$RIDAGEYR), female=ec$female)
desC <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~WTMEC2YR, data=ec, nest=TRUE)
repC <- as.svrepdesign(desC, type='JKn', mse=TRUE)
dfC <- design_df(ec$SDMVSTRA, ec$SDMVPSU)
keysM <- c()
thetaM <- function(w, data) { w <- as.numeric(w); w <- w*length(w)/sum(w); o <- c(); ws <- w/sum(w)
  for (chem in c('gB','gM')) for (y in c('lsm97','lsm8')) {
    G <- model.matrix(~ec[[chem]])[, -1]; X <- cbind(1, G, Xc)
    b <- suppressWarnings(glm.fit(X, ec[[y]], weights=w, family=quasibinomial())$coefficients); b[is.na(b)] <- 0
    for (g in 1:3) { Xs <- cbind(1, matrix(0, nrow(ec), 2), Xc); if (g > 1) Xs[, g] <- 1
      o[paste(chem, y, c('A','B','C')[g], sep='|')] <- 100*sum(ws*plogis(drop(Xs %*% b))) } }
  o }
estM <- withReplicates(repC, thetaM, return.replicates=FALSE)
mu <- setNames(as.numeric(coef(estM)), names(thetaM(weights(desC), NULL))); V <- as.matrix(vcov(estM)); dimnames(V) <- list(names(mu), names(mu))
rowsM <- list()
for (chem in c('gB','gM')) for (y in c('lsm97','lsm8')) {
  k <- function(g) paste(chem, y, g, sep='|')
  for (g in c('A','B','C')) { s <- sqrt(V[k(g), k(g)]); b <- 100*logit_ci(mu[k(g)]/100, s/100, dfC)  # bounded margin CI
    rowsM[[length(rowsM)+1]] <- data.frame(chemistry=ifelse(chem == 'gB', 'bridged', 'measured'), outcome=y, quantity=paste0('margin_', g),
      estimate=mu[k(g)], ci_lower=b[1], ci_upper=b[2], df=dfC, row.names=NULL) }
  for (cc in list(c('B','A'), c('C','B'))) { d <- mu[k(cc[1])] - mu[k(cc[2])]
    s <- sqrt(V[k(cc[1]), k(cc[1])] + V[k(cc[2]), k(cc[2])] - 2*V[k(cc[1]), k(cc[2])])
    rowsM[[length(rowsM)+1]] <- data.frame(chemistry=ifelse(chem == 'gB', 'bridged', 'measured'), outcome=y, quantity=paste0('difference_', cc[1], '_minus_', cc[2]),
      estimate=d, ci_lower=d - qt975(dfC)*s, ci_upper=d + qt975(dfC)*s, df=dfC, row.names=NULL) } }
write.csv(do.call(rbind, rowsA), file.path(out, 'by_group.csv'), row.names=FALSE)
write.csv(do.call(rbind, rowsM), file.path(out, 'adjusted.csv'), row.names=FALSE)
message('Complete exams ', sum(e$complete), ' of ', nrow(e), '; group B n = ', sum(e$gB == 'B' & e$complete))

writeLines(c('Step 20f: 2017-2018 liver stiffness by FIB-4 group (exploratory). Code: scripts/20f_elastography.R (make step20).',
  'LUX_J complete exams (LUAXSTAT = 1); groups by FIB-4 (age capped 80): A <= 2.67, B (2.67, 2.954], C > 2.954; WTMEC2YR.',
  'by_group.csv: weighted medians (svyquantile CIs), percentages and means by group, chemistry-adjusted (bridged) and measured.',
  'adjusted.csv: margins adjusted for ns(age, 3) + sex, averaged over all adults with a complete exam; JKn refits; paired contrasts; t on 15 df. Percentages and margins have logit-scale (bounded) CIs; differences have symmetric CIs. count_* rows are unweighted counts.',
  'Groups are ordered by FIB-4, so the comparison cannot validate either platelet scale.'),
  file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 20f outputs to ', out)
