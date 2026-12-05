# Step 16c: paired survey-jackknife impact of hypothetical Step 8 platelet correction.
# Run after 16a: Rscript scripts/16c_gopalkrishnan_platelet_impact.R
# Requires survey and results/08_correction_factors/sensitivity_scenarios.csv.
# Raw and corrected outcomes use identical participants, weights, PSUs and replicates.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=',args,value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
# Optional arguments: output folder under results/ and last era (Step 17 reuses this script):
#   Rscript scripts/16c_gopalkrishnan_platelet_impact.R 17_gopalkrishnan_main 2013-2020
cli <- commandArgs(trailingOnly=TRUE)
out_name <- if(length(cli)>=1) cli[1] else '16_gopalkrishnan'
last_period <- if(length(cli)>=2) cli[2] else '2013-2018'
out <- file.path(root,'results',out_name)
d <- read.csv(file.path(out,'participants.csv'),stringsAsFactors=FALSE)
sc <- read.csv(file.path(root,'results','08_correction_factors','sensitivity_scenarios.csv'))
scenario_name <- 'boundary_86'
fac <- sc[sc$scenario==scenario_name,]
if(nrow(fac)!=1 || !is.finite(fac$platelet_multiplier) || fac$platelet_multiplier<=1 ||
   fac$first_post_year!=2009) stop('Step 8 boundary_86 correction missing or invalid; rerun Step 8')
if(abs(fac$platelet_multiplier-1.10627)>1e-8) stop('Unexpected boundary_86 multiplier')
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
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
periods <- c('1999-2004','2005-2012',last_period)
groups <- c('increased','not_increased')
variants <- c('exclude_unknown','exclude_positive_only')
ages <- c('all_adults','age_gt45','std_all_adults')
# Use the exact fixed reference saved by Step 13 (P10 analysis).
# Never infer a different age standard from the drinking-specific cohort.
std_path <- file.path(root,'results','13_whole_population','age_standard_used.csv')
if (!file.exists(std_path)) stop('Missing Step 13 age_standard_used.csv; run Step 13 first for P10 standardization')
std <- read.csv(std_path,stringsAsFactors=FALSE)
age_levels <- c('20-39','40-59','60-79','80+')
if (!all(c('age_band','share') %in% names(std)) || anyDuplicated(std$age_band) ||
    !setequal(std$age_band,age_levels)) stop('Invalid Step 13 age standard')
std <- std[match(age_levels,std$age_band),]
if (any(!is.finite(std$share)) || any(std$share<=0) || abs(sum(std$share)-1)>1e-8)
  stop('Invalid Step 13 age standard shares')
d$age_band <- cut(d$RIDAGEYR,c(20,40,60,80,Inf),right=FALSE,labels=age_levels)
if (anyNA(d$age_band[d$RIDAGEYR>=20 & is.finite(d$RIDAGEYR)])) stop('Invalid age band')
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
      sel <- z$alcohol_group==parts[1] & (parts[2]!='age_gt45' | z$RIDAGEYR>45)
      if (parts[2]=='std_all_adults') {
        raw <- corrected <- 0
        for (h in seq_along(age_levels)) {
          band_sel <- sel & !is.na(z$age_band) & z$age_band==age_levels[h]
          den <- sum(w[band_sel])
          if (!is.finite(den) || den<=0) stop('Empty age-standard replicate cell: ',variant,' ',period,' ',keys[k],' ',age_levels[h])
          raw <- raw + std$share[h]*sum(w[band_sel]*z$high_raw[band_sel])/den
          corrected <- corrected + std$share[h]*sum(w[band_sel]*z$high_corrected[band_sel])/den
        }
        ans[2*k-1] <- 100*raw
        ans[2*k] <- 100*corrected
      } else {
        den <- sum(w[sel]); if(!is.finite(den) || den<=0) stop('Empty replicate domain: ',variant,' ',period,' ',keys[k])
        ans[2*k-1] <- 100*sum(w[sel]*z$high_raw[sel])/den
        ans[2*k] <- 100*sum(w[sel]*z$high_corrected[sel])/den
      }
    }
    ans
  }
  est <- withReplicates(rep,theta,return.replicates=FALSE)
  if(any(!is.finite(coef(est))) || any(!is.finite(vcov(est)))) stop('Nonfinite jackknife estimates')
  list(mean=as.numeric(coef(est)),cov=as.matrix(vcov(est)),keys=keys,z=z,df=degf(rep))
}
prev <- list(); changes <- list(); pi <- 0L; ci <- 0L
for(v in variants) {
  x <- d[d[[paste0('eligible_',v)]]==1,]
  if(any(!is.finite(x$weight) | x$weight<=0) || anyNA(x[,c('high_raw','high_corrected','stratum','psu')]))
    stop('Invalid eligible cohort: ',v)
  fit <- setNames(lapply(periods,function(p) fit_era(x,p,v)),periods)
  for(p in periods) {
    z <- fit[[p]]$z; est <- fit[[p]]
    crit <- qt(0.975,df=est$df)
    if(!is.finite(crit)) stop('Invalid survey design degrees of freedom: ',p)
    for(k in seq_along(est$keys)) {
      parts <- strsplit(est$keys[k],'|||',fixed=TRUE)[[1]]
      sel <- z$alcohol_group==parts[1] & (parts[2]!='age_gt45' | z$RIDAGEYR>45)
      for(j in 1:2) {
        idx <- 2*k-2+j; se <- sqrt(max(0,est$cov[idx,idx]))
        pi <- pi+1L; prev[[pi]] <- data.frame(variant=v,period=p,alcohol_group=parts[1],
          age_domain=parts[2],scenario=c('raw',scenario_name)[j],
          n=sum(sel),cases=sum(if(j==1) z$high_raw[sel] else z$high_corrected[sel]),
          prevalence_pct=est$mean[idx],ci_lower_pct=est$mean[idx]-crit*se,
          ci_upper_pct=est$mean[idx]+crit*se,design_df=est$df)
      }
    }
  }
  # Independent disjoint survey eras: covariance of last-first is Vlast+Vfirst.
  a <- fit[[periods[1]]]; b <- fit[[periods[3]]]
  delta <- b$mean-a$mean; V <- b$cov+a$cov
  endpoint_df <- a$df+b$df
  endpoint_crit <- qt(0.975,df=endpoint_df)
  if(!is.finite(endpoint_crit)) stop('Invalid endpoint survey design degrees of freedom')
  for(k in seq_along(a$keys)) {
    parts <- strsplit(a$keys[k],'|||',fixed=TRUE)[[1]]
    ir <- 2*k-1; ic <- 2*k
    raw <- delta[ir]; corrected <- delta[ic]; removed <- raw-corrected
    raw_se <- sqrt(max(0,V[ir,ir])); corrected_se <- sqrt(max(0,V[ic,ic]))
    rem_se <- sqrt(max(0,V[ir,ir]+V[ic,ic]-2*V[ir,ic]))
    # Step 12b guard: no ratio when raw 95% CI includes zero.
    stable <- is.finite(raw) && abs(raw)>1e-10 &&
      (raw-endpoint_crit*raw_se>0 || raw+endpoint_crit*raw_se<0)
    share <- share_lo <- share_hi <- NA_real_
    if(stable) {
      share <- 100*removed/raw
      grad <- c(100*corrected/raw^2,-100/raw)
      share_var <- grad[1]^2*V[ir,ir]+grad[2]^2*V[ic,ic]+2*grad[1]*grad[2]*V[ir,ic]
      share_se <- sqrt(max(0,share_var))
      share_lo <- share-endpoint_crit*share_se; share_hi <- share+endpoint_crit*share_se
    }
    ci <- ci+1L; changes[[ci]] <- data.frame(variant=v,alcohol_group=parts[1],age_domain=parts[2],
      first_period=periods[1],last_period=periods[3],
      n_first=sum(a$z$alcohol_group==parts[1] & (parts[2]!='age_gt45' | a$z$RIDAGEYR>45)),
      n_last=sum(b$z$alcohol_group==parts[1] & (parts[2]!='age_gt45' | b$z$RIDAGEYR>45)),
      raw_change_pp=raw,raw_ci_lower_pp=raw-endpoint_crit*raw_se,raw_ci_upper_pp=raw+endpoint_crit*raw_se,
      corrected_change_pp=corrected,corrected_ci_lower_pp=corrected-endpoint_crit*corrected_se,
      corrected_ci_upper_pp=corrected+endpoint_crit*corrected_se,
      removed_pp=removed,removed_ci_lower_pp=removed-endpoint_crit*rem_se,
      removed_ci_upper_pp=removed+endpoint_crit*rem_se,
      share_removed_pct=share,share_ci_lower_pct=share_lo,share_ci_upper_pct=share_hi,
      share_guard_passed=stable,design_df=endpoint_df,ci_method='paired JKn covariance; design-df t/delta 95%')
  }
}
write.csv(do.call(rbind,prev),file.path(out,'platelet_era_prevalence.csv'),row.names=FALSE)
write.csv(do.call(rbind,changes),file.path(out,'platelet_endpoint_impact.csv'),row.names=FALSE)
writeLines(c(
 paste0('Step 16c: Gopalkrishnan cohort in results/',out_name,', eras 1999-2004, 2005-2012, ',last_period,'.'),
 paste('Step 8 hypothetical',scenario_name,'platelet multiplier, applied only from 2009.'),
 paste('Platelet multiplier:',format(fac$platelet_multiplier,digits=12)),
 'Raw and corrected outcomes use the same cohort and survey replicate weights.',
 'Age >45 is strictly greater than 45; this is a diagnostic subgroup, not the published 35-65 sensitivity cohort.',
 'std_all_adults: direct standardization within each drinking group and era, using fixed Step 13 age-standard weights (20-39, 40-59, 60-79, 80+).',
 paste('Step 13 reference weights:',paste(paste(std$age_band,format(std$share,digits=9),sep='='),collapse='; ')),
 paste0('Three eras are shown; endpoint contrast 1999-2004 to ',last_period,' is primary.'),
 'Middle era 2005-2012 includes pre- and post-2009 observations.',
 'JKn covariance calculated jointly within each era; disjoint era covariances added.',
 '95% two-sided t CIs using survey design degrees of freedom (per era: degf(JKn); endpoint: sum of independent first/last era design df); delta method for share removed.',
 'Share removed suppressed if uncorrected 95% CI includes zero.',
 'survey.lonely.psu=adjust; survey.adjust.domain.lonely=TRUE. JKn replicate design uses adjustment for lonely design strata; domain adjustment is not generally applied to replicate designs.',
 'This correction is hypothetical and is not a validated CDC calibration.',
 capture.output(sessionInfo())),file.path(out,'platelet_methods_and_session.txt'))
print(do.call(rbind,changes),row.names=FALSE)