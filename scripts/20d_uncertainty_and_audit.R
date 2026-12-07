# Step 20d: uncertainty of the rescaling inputs and audit of the survey-design choices.
# Run: Rscript scripts/20d_uncertainty_and_audit.R   (part of make step20)
# Reads (does not modify): Step 08 scenarios, Step 09 full MEC population, Step 13 age standard and
# results, Step 14a all-adult inputs, Step 15 boundary estimate, Step 17 participants, Step 17c
# group rows, Step 20b endpoint impact. Writes only to results/20d_uncertainty_and_audit/.
#
# A. Sampling uncertainty of the boundary-based multiplier (x1.10627). The multiplier is exp(-b), where b
#    is the adult age/sex-adjusted log change from 2007-2008 to 2009-2010 (Step 15: b = -0.100993, SE
#    0.008397, 32 df). Those two cycles are independent samples from the 1999-2002 and 2015-2018 periods
#    (all adults) and the 1999-2004 and 2013-March 2020 eras (Gopalkrishnan), so by the law of total variance
#      Var(total) = Var(contrast | multiplier) + Var_M( contrast at the point estimate as a function of M ).
#    The first term is the paired-jackknife variance (Steps 13 and 17c); the second is estimated from B draws
#    of log M ~ point + SE x t(32), re-classifying FIB-4 each time. Total 95% CIs use t on the conditional df.
#    Age as recorded (Step 13); the age-capped primary analysis is in Step 20b (E).
# B. Audit (age-capped primary analysis and Gopalkrishnan). B1: design built on all examined participants with
#    the analytic sample as a domain, versus design built on the analytic sample. B2: attenuation CIs with the
#    later period's df versus summed df. B3: conditional variance re-evaluated across the multiplier
#    distribution (same draws as A).
# C. Uncertainty of the CDC crossover equations propagated to the primary all-adult contrast: slopes and
#    intercepts drawn independently from normals matching the published 95% CIs.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '20d_uncertainty_and_audit')
dir.create(out, recursive=TRUE, showWarnings=FALSE)

# ======================================================================= A. multiplier uncertainty
set.seed(20261206)
B <- 4000

bs <- read.csv(file.path(res, '15_cycle_boundaries', 'boundary_steps.csv'), stringsAsFactors=FALSE)
r <- bs[bs$age_group == 'age20plus' & bs$earlier_year == 2007 & bs$model == 'age_sex', ]
if (nrow(r) != 1) stop('Boundary estimate not found')
b <- r$log_coef; se_b <- r$log_se; df_b <- r$df
M <- exp(-b); if (abs(M - 1.10627) > 1e-4) stop('Multiplier does not match 1.10627')
Mdraw <- exp(-(b + se_b*rt(B, df_b)))
message(sprintf('M = %.5f; log SE %.5f; draws 2.5-97.5%%: %.4f-%.4f', M, se_b, quantile(Mdraw, .025), quantile(Mdraw, .975)))

# ------------------------------------------------------------- all adults (age as recorded, Step 13)
d <- read.csv(file.path(res, '14_four_scores', 'adult_score_inputs.csv'), stringsAsFactors=FALSE)
d <- d[d$RIDSTATR == 2, ]
d <- d[is.finite(d$RIDAGEYR) & d$RIDAGEYR >= 20 & is.finite(d$ast) & d$ast >= 0 &
       is.finite(d$alt) & d$alt > 0 & is.finite(d$platelets) & d$platelets > 0 &
       is.finite(d$weight) & d$weight > 0 & !is.na(d$stratum) & !is.na(d$psu), ]
d <- d[d$period %in% c('1999-2002','2015-2018'), ]
age_levels <- c('20-39','40-59','60-79','80+')
d$age_band <- cut(d$RIDAGEYR, c(20,40,60,80,Inf), right=FALSE, labels=age_levels)
std <- read.csv(file.path(res, '13_whole_population', 'age_standard_used.csv'), stringsAsFactors=FALSE)
std <- std[match(age_levels, std$age_band), ]
fibA <- list(measured = d$RIDAGEYR*d$ast/(d$platelets*sqrt(d$alt)))
ab <- d$ast; al <- d$alt; k <- d$year == 2017; ab[k] <- 1.018*ab[k] + 3.762; al[k] <- 1.013*al[k] + 2.688
fibA$bridged <- d$RIDAGEYR*ab/(d$platelets*sqrt(al))
early <- d$period == '1999-2002'; post <- d$year >= 2009
stdp <- function(y, ix) { s <- 0
  for (a in seq_along(age_levels)) { j <- ix & d$age_band == age_levels[a]; s <- s + std$share[a]*sum(y[j]*d$weight[j])/sum(d$weight[j]) }
  100*s }
fA <- function(m, ch) { y <- as.numeric(fibA[[ch]]/ifelse(post, m, 1) > 2.67)
  raw <- stdp(as.numeric(fibA[[ch]] > 2.67), !early) - stdp(as.numeric(fibA[[ch]] > 2.67), early)
  resc <- stdp(y, !early) - stdp(y, early)
  c(rescaled=resc, attenuation=raw - resc, share=100*(raw - resc)/raw) }
imp <- read.csv(file.path(res, '13_whole_population', 'age_standardized_endpoint_impact.csv'), stringsAsFactors=FALSE)
rows <- list()
for (ch in c('bridged','measured')) {
  pt <- fA(M, ch); sim <- t(sapply(Mdraw, fA, ch=ch))
  ref <- imp[imp$platelet_scenario == 'boundary_86' & imp$chemistry == ch, ]
  if (abs(pt['rescaled'] - ref$corrected_change_pp) > 0.005) stop('All-adult point estimate not reproduced: ', ch)
  q <- qt(.975, ref$df)
  cond <- list(rescaled=c(ref$corrected_change_pp, ref$corrected_ci_lower_pp, ref$corrected_ci_upper_pp),
               attenuation=c(ref$removed_pp, ref$removed_ci_lower_pp, ref$removed_ci_upper_pp),
               share=c(ref$share_removed_pct, ref$share_ci_lower_pct, ref$share_ci_upper_pct))
  for (qn in names(cond)) { cc <- cond[[qn]]; se_c <- (cc[3] - cc[2])/(2*q); se_m <- sd(sim[, qn])
    se_t <- sqrt(se_c^2 + se_m^2)
    rows[[length(rows)+1]] <- data.frame(analysis='all_adults_1999-2002_to_2015-2018', group=ch, quantity=qn,
      estimate=cc[1], cond_ci_lower=cc[2], cond_ci_upper=cc[3], se_conditional=se_c, se_multiplier=se_m,
      se_total=se_t, total_ci_lower=cc[1] - q*se_t, total_ci_upper=cc[1] + q*se_t,
      mc_2.5=quantile(sim[, qn], .025), mc_97.5=quantile(sim[, qn], .975), df=ref$df, row.names=NULL) }
}

# ------------------------------------------------------------- Gopalkrishnan main (Step 17c)
g <- read.csv(file.path(res, '17_gopalkrishnan_main', 'participants.csv'), stringsAsFactors=FALSE)
x <- g[g$eligible_exclude_positive_only == 1 & g$period %in% c('1999-2004','2013-2020'), ]
xe <- x$period == '1999-2004'; xp <- x$year >= 2009
cprev <- function(y, ix) 100*sum(y[ix]*x$weight[ix])/sum(x$weight[ix])
fG <- function(m) { y <- as.numeric(x$fib4/ifelse(xp, m, 1) > x$fib4_threshold); y0 <- as.numeric(x$fib4 > x$fib4_threshold)
  o <- c()
  for (gr in c('increased','not_increased')) { gi <- x$alcohol_group == gr
    raw <- cprev(y0, gi & !xe) - cprev(y0, gi & xe); resc <- cprev(y, gi & !xe) - cprev(y, gi & xe)
    o[paste0(gr, '_rescaled')] <- resc; o[paste0(gr, '_attenuation')] <- raw - resc }
  o['difference_attenuation'] <- o['increased_attenuation'] - o['not_increased_attenuation']
  o }
ptG <- fG(M); simG <- t(sapply(Mdraw, fG))
Dg <- read.csv(file.path(res, '17c_gopalkrishnan_sensitivity', 'group_rows_primary.csv'), stringsAsFactors=FALSE)
Dd <- read.csv(file.path(res, '17c_gopalkrishnan_sensitivity', 'group_difference.csv'), stringsAsFactors=FALSE)
pick <- function(gr, col) { z <- Dg[Dg$alcohol_group == gr & Dg$age_domain == 'all_adults', ]; if (nrow(z) != 1) stop('17c row ', gr); z[[col]] }
for (gr in c('increased','not_increased')) {
  for (qn in c('rescaled','attenuation')) {
    cols <- if (qn == 'rescaled') c('corrected_change_pp','corrected_ci_lower_pp','corrected_ci_upper_pp') else c('removed_pp','removed_ci_lower_pp','removed_ci_upper_pp')
    cc <- sapply(cols, function(cl) pick(gr, cl)); key <- paste0(gr, '_', qn)
    if (abs(ptG[key] - cc[1]) > 0.005) stop('Gopalkrishnan point estimate not reproduced: ', key)
    q <- qt(.975, 99); se_c <- (cc[3] - cc[2])/(2*q); se_m <- sd(simG[, key]); se_t <- sqrt(se_c^2 + se_m^2)
    rows[[length(rows)+1]] <- data.frame(analysis='gopalkrishnan_1999-2004_to_2013-2020', group=gr, quantity=qn,
      estimate=cc[1], cond_ci_lower=cc[2], cond_ci_upper=cc[3], se_conditional=se_c, se_multiplier=se_m,
      se_total=se_t, total_ci_lower=cc[1] - q*se_t, total_ci_upper=cc[1] + q*se_t,
      mc_2.5=quantile(simG[, key], .025), mc_97.5=quantile(simG[, key], .975), df=99, row.names=NULL) } }
dd <- Dd[grepl('removed', Dd$quantity) & Dd$age_domain == 'all_adults' & Dd$scenario == 'primary', ]
if (nrow(dd) != 1) stop('17c difference row not found')
dd$estimate <- dd$estimate_pp; dd$ci_lower <- dd$ci_lower_pp; dd$ci_upper <- dd$ci_upper_pp
if (abs(ptG['difference_attenuation'] - dd$estimate) > 0.005) stop('Group difference not reproduced')
q <- qt(.975, 99); se_c <- (dd$ci_upper - dd$ci_lower)/(2*q); se_m <- sd(simG[, 'difference_attenuation']); se_t <- sqrt(se_c^2 + se_m^2)
rows[[length(rows)+1]] <- data.frame(analysis='gopalkrishnan_1999-2004_to_2013-2020', group='increased_minus_not_increased',
  quantity='attenuation', estimate=dd$estimate, cond_ci_lower=dd$ci_lower, cond_ci_upper=dd$ci_upper,
  se_conditional=se_c, se_multiplier=se_m, se_total=se_t, total_ci_lower=dd$estimate - q*se_t,
  total_ci_upper=dd$estimate + q*se_t, mc_2.5=quantile(simG[, 'difference_attenuation'], .025),
  mc_97.5=quantile(simG[, 'difference_attenuation'], .975), df=99, row.names=NULL)
O <- do.call(rbind, rows)
write.csv(O, file.path(out, 'multiplier_uncertainty_age_as_recorded.csv'), row.names=FALSE)

# ======================================================================= B. design and df audit
suppressPackageStartupMessages(library(splines))
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
design_df <- function(stratum, psu) length(unique(paste(stratum, psu, sep='#'))) - length(unique(stratum))
sc <- read.csv(file.path(res, '08_correction_factors', 'sensitivity_scenarios.csv'), stringsAsFactors=FALSE)
M <- sc$platelet_multiplier[sc$scenario == 'boundary_86']
if (abs(M - 1.10627) > 1e-8) stop('Unexpected multiplier')
convA <- function(ast, yr) ifelse(yr == 2017, 1.018*ast + 3.762, ast)
convL <- function(alt, yr) ifelse(yr == 2017, 1.013*alt + 2.688, alt)
ci_row <- function(e, se, df) { q <- qt(.975, df); c(estimate=e, ci_lower=e - q*se, ci_upper=e + q*se, df=df) }

D0 <- read.csv(file.path(res, '09_reproduce_fib4', 'participants_analysis_population_mec.csv'), stringsAsFactors=FALSE)
D0 <- D0[D0$RIDSTATR == 2 & is.finite(D0$weight) & D0$weight > 0 & !is.na(D0$stratum) & !is.na(D0$psu), ]
D0$analytic <- with(D0, is.finite(RIDAGEYR) & RIDAGEYR >= 20 & is.finite(ast) & ast >= 0 & is.finite(alt) & alt > 0 &
                    is.finite(platelets) & platelets > 0)
astB <- convA(D0$ast, D0$year); altB <- convL(D0$alt, D0$year)
fibB <- list(measured=pmin(D0$RIDAGEYR, 80)*D0$ast/(D0$platelets*sqrt(D0$alt)),
             bridged=pmin(D0$RIDAGEYR, 80)*astB/(D0$platelets*sqrt(altB)))
post <- D0$year >= 2009
age_levels <- c('20-39','40-59','60-79','80+')
D0$age_band <- as.character(cut(D0$RIDAGEYR, c(20,40,60,80,Inf), right=FALSE, labels=age_levels))
std <- read.csv(file.path(res, '13_whole_population', 'age_standard_used.csv'), stringsAsFactors=FALSE)
std <- std[match(age_levels, std$age_band), ]
# multiplier draws exactly as A
bs <- read.csv(file.path(res, '15_cycle_boundaries', 'boundary_steps.csv'), stringsAsFactors=FALSE)
rb <- bs[bs$age_group == 'age20plus' & bs$earlier_year == 2007 & bs$model == 'age_sex', ]
set.seed(20261206); Mdraw <- exp(-(rb$log_coef + rb$log_se*rt(4000, rb$df)))
mgrid <- sort(unique(c(M, as.numeric(quantile(Mdraw, seq(0.005, 0.995, length.out=21))))))
mk <- function(fb, m) as.numeric(fb/ifelse(post, m, 1) > 2.67)
cols <- list(); for (ch in names(fibB)) { cols[[paste0(ch, '|none')]] <- as.numeric(fibB[[ch]] > 2.67)
  for (i in seq_along(mgrid)) cols[[sprintf('%s|m%02d', ch, i)]] <- mk(fibB[[ch]], mgrid[i]) }
Y <- do.call(cbind, cols); Y[is.na(Y)] <- 0
iM <- which(abs(mgrid - M) < 1e-12)
runP <- function(p, dom, bands, shares, full) {
  ii <- which(D0$period == p & (full | dom)); z <- D0[ii, ]
  des <- svydesign(ids=~psu, strata=~stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  ix <- dom[ii]; Ysub <- Y[ii, , drop=FALSE]; bb <- D0$band2[ii]
  theta <- function(w, data) { w <- as.numeric(w); r <- 0
    for (a in seq_along(bands)) { j <- which(ix & bb == bands[a]); r <- r + shares[a]*colSums(Ysub[j, , drop=FALSE]*w[j])/sum(w[j]) }
    100*r }
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  zd <- z[ix, ]
  list(mean=setNames(as.numeric(coef(est)), colnames(Y)), cov=as.matrix(vcov(est)),
       df=design_df(z$stratum, z$psu), df_domain=design_df(zd$stratum, zd$psu), n=sum(ix)) }
contrast <- function(a, b, ch, mi, dfmode='summed') {
  r <- match(paste0(ch, '|none'), colnames(Y)); j <- match(sprintf('%s|m%02d', ch, mi), colnames(Y))
  chg <- b$mean - a$mean; V <- a$cov + b$cov
  A <- unname(chg[r]); Bc <- unname(chg[j]); rem <- A - Bc
  seA <- sqrt(V[r, r]); seB <- sqrt(V[j, j]); seR <- sqrt(max(0, V[r, r] + V[j, j] - 2*V[r, j]))
  g <- c(100*Bc/A^2, -100/A); seS <- sqrt(max(0, g[1]^2*V[r, r] + g[2]^2*V[j, j] + 2*g[1]*g[2]*V[r, j]))
  list(raw=c(A, seA), rescaled=c(Bc, seB), attenuation=c(rem, seR), share=c(100*rem/A, seS), dfs=a$df + b$df, dfl=b$df) }
emit <- function(lst, analysis, extra=list()) {
  o <- list(); for (qn in c('raw','rescaled','attenuation','share')) {
    df <- lst$dfs   # paper-wide convention; later-period df compared in C2
    r <- ci_row(lst[[qn]][1], lst[[qn]][2], df)
    o[[qn]] <- data.frame(analysis=analysis, quantity=qn, estimate=r[1], se=lst[[qn]][2], ci_lower=r[2], ci_upper=r[3], df=df, extra, row.names=NULL) }
  do.call(rbind, o) }

# --- primary bands, analytic-sample design (as Step 20b) and full design with domain
D0$band2 <- D0$age_band
domP <- D0$analytic
P_sub <- list(); P_full <- list()
for (p in c('1999-2002','2011-2014','2015-2018')) {
  P_sub[[p]] <- runP(p, domP, age_levels, std$share, full=FALSE)
  P_full[[p]] <- runP(p, domP, age_levels, std$share, full=TRUE); message('C1: ', p) }
r30 <- read.csv(file.path(res, '20b_primary_age_capped', 'endpoint_impact.csv'), stringsAsFactors=FALSE)
chk <- r30[r30$contrast == '1999-2002 to 2015-2018' & r30$scenario == 'boundary_86' & r30$chemistry == 'bridged', ]
cS <- contrast(P_sub[['1999-2002']], P_sub[['2015-2018']], 'bridged', iM)
if (abs(cS$rescaled[1] - chk$rescaled_change_pp) > 1e-6 || abs(cS$raw[1] - chk$raw_change_pp) > 1e-6 ||
    abs((chk$rescaled_ci_upper - chk$rescaled_change_pp) - qt(.975, cS$dfs)*cS$rescaled[2]) > 1e-6) stop('Step 20b not reproduced')
message('PASS: Step 20b primary contrast reproduced')
rowsC <- list()
for (ch in c('bridged','measured')) for (ep in c('2015-2018','2011-2014')) {
  s <- contrast(P_sub[['1999-2002']], P_sub[[ep]], ch, iM); f <- contrast(P_full[['1999-2002']], P_full[[ep]], ch, iM)
  for (qn in c('raw','rescaled','attenuation','share')) {
    rowsC[[length(rowsC)+1]] <- data.frame(audit='C1_C2', analysis='all_adults_age_capped', chemistry=ch, contrast=paste('1999-2002 to', ep), quantity=qn,
      estimate=s[[qn]][1], se_analytic_design=s[[qn]][2], se_full_design_domain=f[[qn]][2],
      df_summed=s$dfs, df_later_period=s$dfl, df_full_design_summed=P_full[['1999-2002']]$df + P_full[[ep]]$df,
      halfwidth_summed_df=qt(.975, s$dfs)*s[[qn]][2], halfwidth_later_df=qt(.975, s$dfl)*s[[qn]][2], row.names=NULL) } }

# --- B3: conditional variance across the multiplier distribution (all adults, 2015-2018)
rowsC3 <- list()
for (ch in c('bridged','measured')) {
  cv <- t(sapply(seq_along(mgrid), function(i) { s <- contrast(P_sub[['1999-2002']], P_sub[['2015-2018']], ch, i)
    c(m=mgrid[i], rescaled=s$rescaled[2]^2, attenuation=s$attenuation[2]^2, share=s$share[2]^2,
      e_rescaled=s$rescaled[1], e_attenuation=s$attenuation[1], e_share=s$share[1]) }))
  s0 <- contrast(P_sub[['1999-2002']], P_sub[['2015-2018']], ch, iM)
  for (qn in c('rescaled','attenuation','share')) {
    Ev <- mean(approx(cv[, 'm'], cv[, qn], xout=Mdraw, rule=2)$y)       # E_M[ Var(contrast | M) ]
    Ve <- var(approx(cv[, 'm'], cv[, paste0('e_', qn)], xout=Mdraw, rule=2)$y)  # Var_M[ E(contrast | M) ] (grid approximation)
    rowsC3[[length(rowsC3)+1]] <- data.frame(analysis='all_adults_age_capped', chemistry=ch, quantity=qn, estimate=s0[[qn]][1],
      se_cond_at_reference=s0[[qn]][2], se_cond_mean_over_draws=sqrt(Ev), cond_se_min=sqrt(min(cv[, qn])), cond_se_max=sqrt(max(cv[, qn])),
      se_multiplier_grid=sqrt(Ve), se_total_section_A_method=sqrt(s0[[qn]][2]^2 + Ve), se_total_full=sqrt(Ev + Ve), df=s0$dfs, row.names=NULL) } }

# --- B1/B2: Gopalkrishnan
g <- read.csv(file.path(res, '17_gopalkrishnan_main', 'participants.csv'), stringsAsFactors=FALSE)
g <- g[is.finite(g$weight) & g$weight > 0 & !is.na(g$psu) & !is.na(g$cycle_stratum), ]
domG <- g$eligible_exclude_positive_only == 1
yg0 <- as.numeric(g$fib4 > g$fib4_threshold); yg1 <- as.numeric(g$fib4/ifelse(g$year >= 2009, M, 1) > g$fib4_threshold)
yg0[is.na(yg0)] <- 0; yg1[is.na(yg1)] <- 0
eraG <- function(era, full) {
  ii <- which(g$period == era & (full | domG)); z <- g[ii, ]; ix <- domG[ii]; gz <- z$alcohol_group
  des <- svydesign(ids=~psu, strata=~cycle_stratum, weights=~weight, data=z, nest=TRUE)
  rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  theta <- function(w, data) { w <- as.numeric(w); r <- c()
    for (G in c('increased','not_increased')) { j <- ix & gz == G
      r <- c(r, sum(w[j]*yg0[ii][j])/sum(w[j]), sum(w[j]*yg1[ii][j])/sum(w[j])) }
    100*r }
  est <- withReplicates(rep, theta, return.replicates=FALSE)
  list(mean=as.numeric(coef(est)), cov=as.matrix(vcov(est)), df=design_df(z$cycle_stratum, z$psu)) }
LG <- list(inc_raw=c(1,0,0,0), inc_res=c(0,1,0,0), inc_att=c(1,-1,0,0), oth_raw=c(0,0,1,0), oth_res=c(0,0,0,1),
           oth_att=c(0,0,1,-1), diff_att=c(1,-1,-1,1))
Gs <- list(a=eraG('1999-2004', FALSE), b=eraG('2013-2020', FALSE)); Gf <- list(a=eraG('1999-2004', TRUE), b=eraG('2013-2020', TRUE))
for (nm in names(LG)) { l <- LG[[nm]]
  e <- sum(l*(Gs$b$mean - Gs$a$mean)); sS <- sqrt(drop(t(l) %*% (Gs$a$cov + Gs$b$cov) %*% l)); sF <- sqrt(drop(t(l) %*% (Gf$a$cov + Gf$b$cov) %*% l))
  rowsC[[length(rowsC)+1]] <- data.frame(audit='C1_C2', analysis='gopalkrishnan_main', chemistry='measured', contrast='1999-2004 to 2013-March 2020',
    quantity=nm, estimate=e, se_analytic_design=sS, se_full_design_domain=sF, df_summed=Gs$a$df + Gs$b$df, df_later_period=Gs$b$df,
    df_full_design_summed=Gf$a$df + Gf$b$df, halfwidth_summed_df=qt(.975, Gs$a$df + Gs$b$df)*sS, halfwidth_later_df=qt(.975, Gs$b$df)*sS, row.names=NULL) }
chk <- rowsC[[length(rowsC)]]
ref <- read.csv(file.path(res, '17c_gopalkrishnan_sensitivity', 'alq121_mapping.csv'))
ref <- ref[ref$mapping == 'upper' & ref$quantity == 'diff_att', ]  # Table 4 main analysis (Step 17c)
if (nrow(ref) != 1 || abs(chk$estimate - ref$estimate_pp) > 1e-6 || abs(chk$halfwidth_summed_df - (ref$ci_upper - ref$ci_lower)/2) > 1e-6)
  stop('Gopalkrishnan difference not reproduced')
message('PASS: Gopalkrishnan difference reproduced')
write.csv(do.call(rbind, rowsC), file.path(out, 'design_and_df_audit.csv'), row.names=FALSE)
write.csv(do.call(rbind, rowsC3), file.path(out, 'conditional_variance_over_multiplier.csv'), row.names=FALSE)

# ======================================================================= C. crossover-equation uncertainty
EQ <- list(ast=c(a=1.018, b=3.762), alt=c(a=1.013, b=2.688))
conv <- function(x, yr, e) ifelse(yr == 2017, e[['a']]*x + e[['b']], x)
qt975 <- function(df) qt(.975, df)
D3 <- read.csv(file.path(res, '09_reproduce_fib4', 'participants_analysis_population_mec.csv'), stringsAsFactors=FALSE)
D3 <- D3[D3$RIDSTATR == 2 & is.finite(D3$WTMEC2YR) & D3$WTMEC2YR > 0 & !is.na(D3$SDMVSTRA) & !is.na(D3$SDMVPSU), ]
D3$plt_ok <- is.finite(D3$platelets) & D3$platelets > 0
D3$analytic <- with(D3, is.finite(RIDAGEYR) & RIDAGEYR >= 20 & is.finite(ast) & ast >= 0 & is.finite(alt) & alt > 0 & plt_ok)
D3$cycle <- sprintf('%d-%d', D3$year, D3$year + 1)
A0 <- D3[D3$analytic, ]
A0$ageC <- pmin(A0$RIDAGEYR, 80)
A0$astB <- conv(A0$ast, A0$year, EQ$ast); A0$altB <- conv(A0$alt, A0$year, EQ$alt)
A0$fibB <- A0$ageC*A0$astB/(A0$platelets*sqrt(A0$altB)); A0$fibM <- A0$ageC*A0$ast/(A0$platelets*sqrt(A0$alt))
A0$compB <- A0$ageC*A0$astB/sqrt(A0$altB); A0$compM <- A0$ageC*A0$ast/sqrt(A0$alt)
r30 <- read.csv(file.path(res, '20b_primary_age_capped', 'endpoint_impact.csv'), stringsAsFactors=FALSE)
age_levels <- c('20-39','40-59','60-79','80+')
std <- read.csv(file.path(res, '13_whole_population', 'age_standard_used.csv'), stringsAsFactors=FALSE); std <- std[match(age_levels, std$age_band), ]
A0$band <- as.character(cut(A0$RIDAGEYR, c(20,40,60,80,Inf), right=FALSE, labels=age_levels))
early <- A0$period == '1999-2002'; late <- A0$period == '2015-2018'; postA <- A0$year >= 2009
stdp <- function(y, ix) { s <- 0; for (a in 1:4) { j <- ix & A0$band == age_levels[a]; s <- s + std$share[a]*sum(y[j]*A0$weight[j])/sum(A0$weight[j]) }; 100*s }
contr <- function(ea, el) { ast <- conv(A0$ast, A0$year, ea); alt <- conv(A0$alt, A0$year, el); f <- A0$ageC*ast/(A0$platelets*sqrt(alt))
  y0 <- as.numeric(f > 2.67); y1 <- as.numeric(f/ifelse(postA, M, 1) > 2.67)
  c(raw=stdp(y0, late) - stdp(y0, early), rescaled=stdp(y1, late) - stdp(y1, early)) }
pt0 <- contr(EQ$ast, EQ$alt)
ref <- r30[r30$contrast == '1999-2002 to 2015-2018' & r30$scenario == 'boundary_86' & r30$chemistry == 'bridged', ]
if (abs(pt0[['raw']] - ref$raw_change_pp) > 1e-6 || abs(pt0[['rescaled']] - ref$rescaled_change_pp) > 1e-6) stop('Step 20b primary contrast not reproduced')
message('PASS: Step 20b primary contrast reproduced (C)')
set.seed(20261207); nd <- 2000
se_ci <- function(lo, hi) (hi - lo)/(2*qnorm(.975))
dr <- t(sapply(seq_len(nd), function(i) contr(c(a=rnorm(1, 1.018, se_ci(1.003, 1.034)), b=rnorm(1, 3.762, se_ci(3.409, 4.115))),
                                         c(a=rnorm(1, 1.013, se_ci(1.002, 1.024)), b=rnorm(1, 2.688, se_ci(2.443, 2.934))))))
rowsF <- list()
for (qn in c('raw','rescaled')) { cc <- if (qn == 'raw') c(ref$raw_change_pp, ref$raw_ci_lower, ref$raw_ci_upper) else c(ref$rescaled_change_pp, ref$rescaled_ci_lower, ref$rescaled_ci_upper)
  q <- qt975(ref$df); sc_ <- (cc[3] - cc[2])/(2*q); se_eq <- sd(dr[, qn]); st <- sqrt(sc_^2 + se_eq^2)
  rowsF[[qn]] <- data.frame(quantity=qn, estimate=cc[1], cond_ci_lower=cc[2], cond_ci_upper=cc[3], se_conditional=sc_, se_equations=se_eq,
    total_ci_lower=cc[1] - q*st, total_ci_upper=cc[1] + q*st, draws_2.5=quantile(dr[, qn], .025), draws_97.5=quantile(dr[, qn], .975), df=ref$df, row.names=NULL) }
write.csv(do.call(rbind, rowsF), file.path(out, 'crossover_equation_uncertainty.csv'), row.names=FALSE)

writeLines(c('Step 20d: uncertainty of the rescaling inputs and design audit. Code: scripts/20d_uncertainty_and_audit.R (make step20).',
  sprintf('A: multiplier exp(-b), b = %.6f (SE %.6f, %d df; Step 15, adults, age/sex-adjusted, 2007-2008 to 2009-2010); B = %d t-draws; seed 20261206.', b, se_b, df_b, B),
  '   Total variance = conditional paired-jackknife variance (Steps 13 and 17c) + Monte Carlo variance of the point contrast over multiplier draws.',
  '   Valid because the multiplier comes from the 2007-2008 and 2009-2010 cycles, independent samples from the contrast periods/eras.',
  '   mc_2.5/mc_97.5: spread of the point contrast over multiplier draws alone. Total CIs use t on the conditional df. Age as recorded.',
  'B1: design on all examined participants (domain estimation) vs analytic-sample design. B2: later-period df for attenuation.',
  '   B3: conditional variance over 4,000 multiplier draws (seed 20261206, as A), interpolated from 22 multipliers. Age-capped primary analysis (Step 20b).',
  'C: CDC BIOPRO_J backward-equation coefficients drawn independently from normals matching published 95% CIs (2,000 draws, seed 20261207).',
  'Files: multiplier_uncertainty_age_as_recorded.csv (A); design_and_df_audit.csv, conditional_variance_over_multiplier.csv (B);',
  '   crossover_equation_uncertainty.csv (C).'),
  file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 20d outputs to ', out)
