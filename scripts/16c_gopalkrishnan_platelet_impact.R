# Step 16c: paired survey-jackknife impact of hypothetical Step 8 platelet correction.
# Run after 16a: Rscript scripts/16c_gopalkrishnan_platelet_impact.R
# Requires survey and results/08_correction_factors/sensitivity_scenarios.csv.
# Raw and corrected outcomes use identical participants, weights, PSUs and replicates.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=',args,value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,'results','16_gopalkrishnan')
d <- read.csv(file.path(out,'participants.csv'),stringsAsFactors=FALSE)
sc <- read.csv(file.path(root,'results','08_correction_factors','sensitivity_scenarios.csv'))
fac <- sc[sc$scenario=='adult_fraction_100',]
if(nrow(fac)!=1 || !is.finite(fac$platelet_multiplier) || fac$platelet_multiplier<=1 ||
   fac$first_post_year!=2009) stop('Step 8 adult_fraction_100 correction missing or invalid')
if(anyDuplicated(d$SEQN)) stop('Duplicate participant identifiers')
if(!all(c('eligible_exclude_unknown','eligible_exclude_positive_only','fib4',
          'fib4_threshold','year','period','alcohol_group','RIDAGEYR','weight',
          'stratum','psu','high_fib4') %in% names(d))) stop('Missing Step 16a fields')
# Correction only applies from 2009 onward; FIB-4 scales inversely with platelets.
d$platelet_multiplier <- ifelse(d$year>=2009,fac$platelet_multiplier,1)
d$high_corrected <- as.numeric(d$fib4/d$platelet_multiplier > d$fib4_threshold)
d$high_raw <- d$high_fib4
if(any(d$year<2009 & d$high_raw!=d$high_corrected,na.rm=TRUE))
  stop('Pre-2009 outcomes unexpectedly changed')
if(any(d$high_corrected>d$high_raw,na.rm=TRUE))
  stop('Upward platelet correction cannot increase high FIB-4')
options(survey.lonely.psu='fail',survey.adjust.domain.lonely=FALSE)
periods <- c('1999-2004','2005-2012','2013-2018')
groups <- c('increased','not_increased')
variants <- c('exclude_unknown','exclude_positive_only')
ages <- c('all_adults','age_gt45')
# A joint two-outcome estimator retains raw/corrected covariance within each era.
# JKn replicates are constructed separately by disjoint era, as in Step 12b.
fit_era <- function(x,period,variant) {
  z <- x[x$period==period,]
  if(!nrow(z)) stop('Empty period: ',period)
  z$design_stratum <- interaction(z$year,z$stratum,drop=TRUE)
  des <- svydesign(ids=~psu,strata=~design_stratum,weights=~weight,data=z,nest=TRUE)
  rep <- as.svrepdesign(des,type='JKn',mse=TRUE)
  keys <- as.vector(outer(groups,ages,paste,sep='|||'))
  # The estimator uses all records for replicate construction, then computes
  # subgroup ratios within each replicate (subpopulation/domain analysis).
  theta <- function(w,data) {
    w <- as.numeric(w)
    if(length(w)!=nrow(z) || any(!is.finite(w))) stop('Invalid replicate weights')
    ans <- numeric(2*length(keys)); names(ans) <- as.vector(rbind(paste0(keys,'|||raw'),paste0(keys,'|||corrected')))
    for(k in seq_along(keys)) {
      parts <- strsplit(keys[k],'|||',fixed=TRUE)[[1]]
      sel <- z$alcohol_group==parts[1] & (parts[2]=='all_adults' | z$RIDAGEYR>45)
      den <- sum(w[sel]); if(!is.finite(den) || den<=0) stop('Empty replicate domain: ',variant,' ',period,' ',keys[k])
      ans[2*k-1] <- 100*sum(w[sel]*z$high_raw[sel])/den
      ans[2*k] <- 100*sum(w[sel]*z$high_corrected[sel])/den
    }
    ans
  }
  est <- withReplicates(rep,theta,return.replicates=FALSE)
  if(any(!is.finite(coef(est))) || any(!is.finite(vcov(est)))) stop('Nonfinite jackknife estimates')
  list(mean=as.numeric(coef(est)),cov=as.matrix(vcov(est)),keys=keys,z=z)
}
prev <- list(); changes <- list(); pi <- 0L; ci <- 0L
for(v in variants) {
  x <- d[d[[paste0('eligible_',v)]]==1,]
  if(any(!is.finite(x$weight) | x$weight<=0) || anyNA(x[,c('high_raw','high_corrected','stratum','psu')]))
    stop('Invalid eligible cohort: ',v)
  fit <- setNames(lapply(periods,function(p) fit_era(x,p,v)),periods)
  for(p in periods) {
    z <- fit[[p]]$z; est <- fit[[p]]
    for(k in seq_along(est$keys)) {
      parts <- strsplit(est$keys[k],'|||',fixed=TRUE)[[1]]
      sel <- z$alcohol_group==parts[1] & (parts[2]=='all_adults' | z$RIDAGEYR>45)
      for(j in 1:2) {
        idx <- 2*k-2+j; se <- sqrt(max(0,est$cov[idx,idx]))
        pi <- pi+1L; prev[[pi]] <- data.frame(variant=v,period=p,alcohol_group=parts[1],
          age_domain=parts[2],scenario=c('raw','adult_fraction_100')[j],
          n=sum(sel),cases=sum(if(j==1) z$high_raw[sel] else z$high_corrected[sel]),
          prevalence_pct=est$mean[idx],ci_lower_pct=est$mean[idx]-1.96*se,
          ci_upper_pct=est$mean[idx]+1.96*se)
      }
    }
  }
  # Independent disjoint survey eras: covariance of last-first is Vlast+Vfirst.
  a <- fit[[periods[1]]]; b <- fit[[periods[3]]]
  delta <- b$mean-a$mean; V <- b$cov+a$cov
  for(k in seq_along(a$keys)) {
    parts <- strsplit(a$keys[k],'|||',fixed=TRUE)[[1]]
    ir <- 2*k-1; ic <- 2*k
    raw <- delta[ir]; corrected <- delta[ic]; removed <- raw-corrected
    raw_se <- sqrt(max(0,V[ir,ir])); corrected_se <- sqrt(max(0,V[ic,ic]))
    rem_se <- sqrt(max(0,V[ir,ir]+V[ic,ic]-2*V[ir,ic]))
    # Step 12b guard: no ratio when raw 95% CI includes zero.
    stable <- is.finite(raw) && abs(raw)>1e-10 &&
      (raw-1.96*raw_se>0 || raw+1.96*raw_se<0)
    share <- share_lo <- share_hi <- NA_real_
    if(stable) {
      share <- 100*removed/raw
      grad <- c(100*corrected/raw^2,-100/raw)
      share_var <- grad[1]^2*V[ir,ir]+grad[2]^2*V[ic,ic]+2*grad[1]*grad[2]*V[ir,ic]
      share_se <- sqrt(max(0,share_var))
      share_lo <- share-1.96*share_se; share_hi <- share+1.96*share_se
    }
    ci <- ci+1L; changes[[ci]] <- data.frame(variant=v,alcohol_group=parts[1],age_domain=parts[2],
      first_period=periods[1],last_period=periods[3],
      n_first=sum(a$z$alcohol_group==parts[1] & (parts[2]=='all_adults' | a$z$RIDAGEYR>45)),
      n_last=sum(b$z$alcohol_group==parts[1] & (parts[2]=='all_adults' | b$z$RIDAGEYR>45)),
      raw_change_pp=raw,raw_ci_lower_pp=raw-1.96*raw_se,raw_ci_upper_pp=raw+1.96*raw_se,
      corrected_change_pp=corrected,corrected_ci_lower_pp=corrected-1.96*corrected_se,
      corrected_ci_upper_pp=corrected+1.96*corrected_se,
      removed_pp=removed,removed_ci_lower_pp=removed-1.96*rem_se,
      removed_ci_upper_pp=removed+1.96*rem_se,
      share_removed_pct=share,share_ci_lower_pct=share_lo,share_ci_upper_pct=share_hi,
      share_guard_passed=stable,ci_method='paired JKn covariance; normal/delta 95%')
  }
}
write.csv(do.call(rbind,prev),file.path(out,'platelet_era_prevalence.csv'),row.names=FALSE)
write.csv(do.call(rbind,changes),file.path(out,'platelet_endpoint_impact.csv'),row.names=FALSE)
writeLines(c(
 'Step 16c: 1999-2018 Gopalkrishnan sensitivity cohort.',
 'Step 8 hypothetical adult_fraction_100 platelet multiplier, applied only from 2009.',
 paste('Platelet multiplier:',format(fac$platelet_multiplier,digits=12)),
 'Raw and corrected outcomes use the same cohort and survey replicate weights.',
 'Age >45 is strictly greater than 45; this is a diagnostic subgroup, not the published 35-65 sensitivity cohort.',
 'Three eras are shown; endpoint contrast 1999-2004 to 2013-2018 is primary.',
 'Middle era 2005-2012 includes pre- and post-2009 observations.',
 'JKn covariance calculated jointly within each era; disjoint era covariances added.',
 '95% normal CIs for differences; delta method for share removed.',
 'Share removed suppressed if uncorrected 95% CI includes zero.',
 'survey.lonely.psu=fail; errors stop execution, never silently change estimator.',
 'This correction is hypothetical and is not a validated CDC calibration.',
 capture.output(sessionInfo())),file.path(out,'platelet_methods_and_session.txt'))
print(do.call(rbind,changes),row.names=FALSE)
