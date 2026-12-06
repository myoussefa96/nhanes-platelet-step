# Step 20e: adults aged 35-65, the range in which FIB-4 is best validated.
# Run: Rscript scripts/20e_ages_35_65.R   (part of make step20)
# Reads (does not modify): Step 08 scenarios, Step 09 full MEC population, Step 13 age standard,
# Step 15 boundary estimate. Writes only to results/20e_ages_35_65/.
#
# A. Change 1999-2002 -> 2015-2018 and -> 2011-2014 without and with the boundary-based rescaling,
#    attenuation and share, primary conventions (age capped at 80, irrelevant here; 2017-2018 chemistry-
#    adjusted and measured), age-standardized to the pooled weighted distribution in bands 35-44,
#    45-54 and 55-65; JKn within period, periods independent, t on summed df.
# B. FIB-4 > 2.67 by two-year cycle, standardized with the shares of A; JKn within cycle.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '20e_ages_35_65')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
design_df <- function(stratum, psu) length(unique(paste(stratum, psu, sep='#'))) - length(unique(stratum))
sc <- read.csv(file.path(res, '08_correction_factors', 'sensitivity_scenarios.csv'), stringsAsFactors=FALSE)
M <- sc$platelet_multiplier[sc$scenario == 'boundary_86']
if (abs(M - 1.10627) > 1e-8) stop('Unexpected multiplier')
convA <- function(ast, yr) ifelse(yr == 2017, 1.018*ast + 3.762, ast)
convL <- function(alt, yr) ifelse(yr == 2017, 1.013*alt + 2.688, alt)
ci_row <- function(e, se, df) { q <- qt(.975, df); c(estimate=e, ci_lower=e - q*se, ci_upper=e + q*se, df=df) }

# ======================================================================= A. endpoint changes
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
# multiplier draws exactly as Step 20d (only the point multiplier is used here)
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
    df <- lst$dfs   # paper-wide convention; later-period df compared in Step 20d
    r <- ci_row(lst[[qn]][1], lst[[qn]][2], df)
    o[[qn]] <- data.frame(analysis=analysis, quantity=qn, estimate=r[1], se=lst[[qn]][2], ci_lower=r[2], ci_upper=r[3], df=df, extra, row.names=NULL) }
  do.call(rbind, o) }


# --- B: ages 35-65, primary conventions
b35 <- c('35-44','45-54','55-65')
D0$band2 <- ifelse(D0$RIDAGEYR >= 35 & D0$RIDAGEYR <= 44, '35-44', ifelse(D0$RIDAGEYR >= 45 & D0$RIDAGEYR <= 54, '45-54',
              ifelse(D0$RIDAGEYR >= 55 & D0$RIDAGEYR <= 65, '55-65', NA)))
dom35 <- D0$analytic & !is.na(D0$band2)
sh35 <- sapply(b35, function(bn) sum(D0$weight[dom35 & D0$band2 == bn]))
sh35 <- sh35/sum(sh35)
P35 <- list(); for (p in c('1999-2002','2011-2014','2015-2018')) P35[[p]] <- runP(p, dom35, b35, sh35, full=FALSE)
rowsB <- list()
for (ch in c('bridged','measured')) for (ep in c('2015-2018','2011-2014')) {
  s <- contrast(P35[['1999-2002']], P35[[ep]], ch, iM)
  e <- emit(s, 'ages_35_65', list(chemistry=ch, contrast=paste('1999-2002 to', ep)))
  e$prev_first <- P35[['1999-2002']]$mean[paste0(ch, '|none')]; e$prev_last <- P35[[ep]]$mean[paste0(ch, '|none')]
  e$n_first <- P35[['1999-2002']]$n; e$n_last <- P35[[ep]]$n
  rowsB[[length(rowsB)+1]] <- e }
B <- do.call(rbind, rowsB); B$std_shares <- paste(sprintf('%s %.3f', b35, sh35), collapse='; ')
write.csv(B, file.path(out, 'endpoint_changes.csv'), row.names=FALSE)

# ======================================================================= B. by two-year cycle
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
s32 <- read.csv(file.path(out, 'endpoint_changes.csv'), stringsAsFactors=FALSE)$std_shares[1]   # shares of A, as written
sh <- as.numeric(sub('.* ', '', strsplit(s32, '; ')[[1]])); b35 <- c('35-44','45-54','55-65')
A0$b35 <- ifelse(A0$RIDAGEYR >= 35 & A0$RIDAGEYR <= 44, '35-44', ifelse(A0$RIDAGEYR >= 45 & A0$RIDAGEYR <= 54, '45-54', ifelse(A0$RIDAGEYR >= 55 & A0$RIDAGEYR <= 65, '55-65', NA)))
rowsE <- list()
for (cy in sort(unique(A0$cycle))) { z <- A0[A0$cycle == cy & !is.na(A0$b35), ]
  post <- z$year >= 2009
  Y <- cbind(bridged_none=z$fibB > 2.67, bridged_ref=z$fibB/ifelse(post, M, 1) > 2.67, measured_none=z$fibM > 2.67, measured_ref=z$fibM/ifelse(post, M, 1) > 2.67)*1
  des <- svydesign(ids=~SDMVPSU, strata=~SDMVSTRA, weights=~WTMEC2YR, data=z, nest=TRUE); rep <- as.svrepdesign(des, type='JKn', mse=TRUE)
  th <- function(w, data) { w <- as.numeric(w); r <- 0; for (a in 1:3) { j <- z$b35 == b35[a]; r <- r + sh[a]*colSums(Y[j, ]*w[j])/sum(w[j]) }; 100*r }
  est <- withReplicates(rep, th, return.replicates=FALSE); df <- design_df(z$SDMVSTRA, z$SDMVPSU); se <- sqrt(diag(as.matrix(vcov(est))))
  for (j in seq_len(ncol(Y))) rowsE[[length(rowsE)+1]] <- data.frame(cycle=cy, series=colnames(Y)[j], prevalence_pct=coef(est)[j],
    ci_lower=coef(est)[j] - qt975(df)*se[j], ci_upper=coef(est)[j] + qt975(df)*se[j], n=nrow(z), df=df, row.names=NULL) }
write.csv(do.call(rbind, rowsE), file.path(out, 'by_cycle.csv'), row.names=FALSE)

writeLines(c('Step 20e: adults aged 35-65. Code: scripts/20e_ages_35_65.R (make step20).',
  'endpoint_changes.csv (A): all adults 35-65, standardized to pooled weighted bands 35-44/45-54/55-65; chemistry-adjusted and measured;',
  '   JKn within period on the analytic sample, t on summed df; boundary-based multiplier 1.10627.',
  'by_cycle.csv (B): ages 35-65 by cycle, standardized with the shares of A; WTMEC2YR; JKn within cycle.'), file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 20e outputs to ', out)
