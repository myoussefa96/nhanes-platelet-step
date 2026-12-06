# Step 25b: Gopalkrishnan et al. main analysis under the partial-recovery scenario.
# Run: Rscript scripts/25b_gopalkrishnan_partial_recovery.R   (part of make step25)
# Reads (does not modify): Step 08 scenarios; Step 25 adult platelet means (2015-2016 and
# 2017-March 2020); Step 17 participants and platelet_endpoint_impact.csv (check).
# Writes only to results/25b_gopalkrishnan_partial_recovery/.
#
# Counts partly recovered in the 2017-March 2020 files, so the multiplier for those files is
# m_P = 1.10627 / (2017-March 2020 adult mean / 2015-2016 adult mean); 1.10627 for 2009-2016.
# Same cohort and design as Step 17c (JKn within era, strata nested in cycle, domains inside each
# replicate, t on summed era df); the boundary-based rows are given for comparison.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '25b_gopalkrishnan_partial_recovery')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
tq <- function(df) qt(0.975, df)

sc <- read.csv(file.path(res, '08_correction_factors', 'sensitivity_scenarios.csv'), stringsAsFactors=FALSE)
M <- sc$platelet_multiplier[sc$scenario == 'boundary_86']
if (length(M) != 1 || abs(M - 1.10627) > 1e-8) stop('Unexpected boundary_86 multiplier')
pp <- read.csv(file.path(res, '25_prepandemic_platelets', 'adult_platelet_means.csv'), stringsAsFactors=FALSE)
p_2015 <- pp$mean[pp$file == '2015-2016']; p_2017P <- pp$mean[pp$file == '2017-March 2020']
if (length(p_2015) != 1 || length(p_2017P) != 1) stop('Missing Step 25 adult means')
mP <- M / (p_2017P / p_2015)
message(sprintf('m_P (2017-March 2020) = %.6f', mP))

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

message('Gopalkrishnan main cohort (exclude_positive_only)...')
g <- read.csv(file.path(res, '17_gopalkrishnan_main', 'participants.csv'), stringsAsFactors=FALSE)
x <- g[g$eligible_exclude_positive_only == 1, ]
eras <- c('1999-2004','2005-2012','2013-2020')
if (!setequal(unique(x$period), eras)) stop('Unexpected eras')
if (anyNA(x[, c('fib4','fib4_threshold','high_fib4','stratum','psu','weight')])) stop('Missing fields')
gm <- list(raw = rep(1, nrow(x)),
           primary = ifelse(x$year >= 2009, M, 1),
           partial_recovery = ifelse(x$year >= 2017, mP, ifelse(x$year >= 2009, M, 1)))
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
    multiplier_2009_2016=M, multiplier_2017_march2020=ifelse(sc == 'partial_recovery', mP, M),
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
E <- do.call(rbind, lapply(c('all_adults','age_gt45'), function(ag) do.call(rbind, lapply(grp, function(gr)
  rbind(gop_row(gr, ag, 'partial_recovery'), gop_row(gr, ag, 'primary'))))))
E$row_role <- ifelse(E$scenario == 'partial_recovery', 'partial_recovery', 'primary_for_comparison')
E$adult_mean_2015_2016 <- p_2015; E$adult_mean_2017_march2020 <- p_2017P
E$m_P_derivation <- sprintf('1.10627 / (%.6f / %.6f) = %.6f (Step 25 adult >=20 means)', p_2017P, p_2015, mP)
E$diff_removed_inc_minus_not_pp <- NA; E$diff_removed_ci_lower_pp <- NA; E$diff_removed_ci_upper_pp <- NA
for (ag in c('all_adults','age_gt45')) for (sc in c('partial_recovery','primary')) {
  r <- group_diff(ag, sc); r <- r[grepl('points_removed', r$quantity), ]
  hit <- E$age_domain == ag & E$scenario == sc
  E$diff_removed_inc_minus_not_pp[hit] <- r$estimate_pp; E$diff_removed_ci_lower_pp[hit] <- r$ci_lower_pp
  E$diff_removed_ci_upper_pp[hit] <- r$ci_upper_pp
}
write.csv(E, file.path(out, 'partial_recovery.csv'), row.names=FALSE)
writeLines(c('Step 25b: Gopalkrishnan et al. main analysis, partial-recovery scenario. Code: scripts/25b_gopalkrishnan_partial_recovery.R (make step25).',
  sprintf('m_P = 1.10627 / (%.6f / %.6f) = %.6f (Step 25 adult means, 2017-March 2020 / 2015-2016); 1.10627 for 2009-2016; m_P treated as fixed.', p_2017P, p_2015, mP),
  'Cohort and design as Step 17c (eligible_exclude_positive_only; eras 1999-2004 vs 2013-March 2020; JKn within era; t on summed era df).',
  'If no participant of a group in the 2017-March 2020 files has m_P < FIB-4/threshold <= 1.10627, that group\'s result equals the boundary-based one.'),
  file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 25b outputs to ', out)
