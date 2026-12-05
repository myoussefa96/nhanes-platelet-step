# Step 20: sensitivity analyses of the Step 13 whole-adult high-FIB-4 endpoint.
# Run: Rscript scripts/20_fib4_sensitivity_analysis.R
# Requires Step 09 participant CSV, Step 08 factor CSVs, Step 13 outputs.
suppressPackageStartupMessages({library(survey); library(splines)})
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=',args,value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
r09 <- file.path(root,'results','09_reproduce_fib4')
r08 <- file.path(root,'results','08_correction_factors')
r13 <- file.path(root,'results','13_whole_population')
out <- file.path(root,'results','20_fib4_sensitivity')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
read_required <- function(path) {if(!file.exists(path)) stop('Missing: ',path); read.csv(path,stringsAsFactors=FALSE)}
source_path <- file.path(r09,'participants_analysis_population_mec.csv')
if (!file.exists(source_path)) source_path <- file.path(r09,'participants_analysis_population.csv')
d <- read_required(source_path)
needed <- c('SEQN','RIDAGEYR','year','period','ast','alt','platelets','weight','stratum','psu')
if(length(setdiff(needed,names(d)))) stop('Missing participant fields: ',paste(setdiff(needed,names(d)),collapse=', '))
if('RIDSTATR' %in% names(d)) d <- d[d$RIDSTATR==2,]
d <- d[is.finite(d$RIDAGEYR)&d$RIDAGEYR>=20 & is.finite(d$ast)&d$ast>=0 &
 is.finite(d$alt)&d$alt>0 & is.finite(d$platelets)&d$platelets>0 &
 is.finite(d$weight)&d$weight>0 & !is.na(d$stratum)&!is.na(d$psu),]
if(!nrow(d)||anyDuplicated(d$SEQN)) stop('Invalid adult laboratory-complete cohort')
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
if(!setequal(unique(d$period),periods)) stop('Not all five periods present')
if(!('RIAGENDR' %in% names(d))) stop('P15 smooth standardization requires RIAGENDR (NHANES sex code) in Step 09 population CSV')
if(anyNA(d$RIAGENDR) || !all(d$RIAGENDR %in% c(1,2))) stop('Missing/invalid RIAGENDR: cannot use a different P15 cohort')
d$female <- as.numeric(d$RIAGENDR==2)
d$age80 <- pmin(d$RIDAGEYR,80)
sc <- read_required(file.path(r08,'sensitivity_scenarios.csv'))
ages <- read_required(file.path(r08,'age_specific_factors.csv'))
pct <- read_required(file.path(r08,'percentile_factors.csv'))
cyc <- read_required(file.path(r08,'cycle_specific_factors.csv'))
if(anyDuplicated(sc$scenario)||!('none' %in% sc$scenario)) stop('Invalid Step 08 scenarios')
# Preserve Step 13's scalar, age-specific, percentile, and cycle-specific correction definitions.
post <- d$year>=2009
factors <- list()
for(i in seq_len(nrow(sc))) factors[[sc$scenario[i]]] <- ifelse(post,as.numeric(sc$platelet_multiplier[i]),1)
mult <- rep(NA_real_,nrow(d))
for(i in seq_len(nrow(ages))) {
 hit <- d$RIDAGEYR>=ages$age_min[i] & d$RIDAGEYR<=ages$age_max[i]
 if(any(!is.na(mult[hit]))) stop('Overlapping age correction bands')
 mult[hit] <- ages$platelet_multiplier[i]
}
if(anyNA(mult)) stop('Missing age-specific factors')
factors[['adult_age_specific']] <- ifelse(post,mult,1)
q <- pct[pct$age_group=='age20plus',]
q <- q[order(q$observed_platelet_anchor),]
if(nrow(q)<2 || any(diff(q$observed_platelet_anchor)<=0) || any(diff(q$target_platelet_anchor)<=0)) stop('Invalid percentile anchors')
xp <- q$observed_platelet_anchor; fp <- q$target_platelet_anchor
mapped <- approx(xp,fp,xout=d$platelets,rule=2)$y
lo <- d$platelets<xp[1]; hi <- d$platelets>tail(xp,1)
mapped[lo] <- d$platelets[lo]*fp[1]/xp[1]
mapped[hi] <- d$platelets[hi]*tail(fp,1)/tail(xp,1)
factors[['percentile_age20plus']] <- ifelse(post,mapped/d$platelets,1)
cy <- cyc$platelet_multiplier[match(d$year,cyc$year)]
if(anyNA(cy)) stop('Missing cycle factors')
factors[['child_cycle_specific']] <- ifelse(post,cy,1)
if(any(!vapply(factors,function(x) all(is.finite(x)&x>0),logical(1)))) stop('Invalid correction factors')
# Analyze all requested correction assumptions in a single paired JKn run.
scenario_names <- c('none','boundary_86','adult_fraction_75','adult_fraction_100')
if(!all(scenario_names %in% names(factors))) stop('Missing Step 8 correction scenarios: ',paste(setdiff(scenario_names,names(factors)),collapse=', '))
levels4 <- c('20-39','40-59','60-79','80+')
# Use the actual reference that Step 13 wrote, rather than silently rebuilding it.
std4 <- read_required(file.path(r13,'age_standard_used.csv'))
if(!all(c('age_band','share') %in% names(std4)) || anyDuplicated(std4$age_band) || !setequal(std4$age_band,levels4)) stop('Invalid Step 13 age_standard_used.csv')
std4 <- std4[match(levels4,std4$age_band),]
if(any(!is.finite(std4$share)) || any(std4$share<=0) || abs(sum(std4$share)-1)>1e-8) stop('Invalid age-standard shares')
levels5 <- c(paste(seq(20,75,5),seq(24,79,5),sep='-'),'80+')
band5 <- function(age) cut(pmin(age,80),c(seq(20,80,5),Inf),right=FALSE,labels=levels5)
b5 <- band5(d$RIDAGEYR)
sw5 <- tapply(d$weight,b5,sum)
std5 <- as.numeric(sw5[levels5]/sum(sw5))
if(any(!is.finite(std5)) || any(std5<=0)) stop('Invalid five-year reference')
# Paper's smooth specification: cap age at 80, fixed knots, no sex term.
# Reference is the same pooled lab-complete MEC population, now on capped age.
ref <- aggregate(d$weight,by=list(age80=d$age80),FUN=sum)
names(ref)[2] <- 'w'
ref$w <- ref$w/sum(ref$w)
form <- ~ splines::ns(age80,knots=c(35,50,65),Boundary.knots=c(20,80))
Xref <- model.matrix(form,ref)
Xall <- model.matrix(form,d)
logistic_standard <- function(w,y,ii) {
  # Replicate weights can be enormous. Normalize without changing weighted MLE.
  ww <- w/mean(w)
  fit <- suppressWarnings(glm.fit(x=Xall[ii,,drop=FALSE],y=y,weights=ww,
                                  family=binomial(),control=glm.control(maxit=100)))
  if(!isTRUE(fit$converged) || any(!is.finite(fit$coefficients)))
    stop('P15 spline fit failed in survey replicate; check sparse outcomes')
  100*sum(ref$w*plogis(drop(Xref%*%fit$coefficients)))
}
# Four outcome families, each evaluated for every correction scenario.
# Original FIB-4 age is uncapped except in P5; chemistry bridge is 2017 only.
calc_Y <- function(age_cap=FALSE,chemistry='measured') {
  age <- if(age_cap) d$age80 else d$RIDAGEYR
  ast <- d$ast; alt <- d$alt
  if(chemistry=='bridged') {
    hit <- d$year==2017
    ast[hit] <- 1.018*ast[hit]+3.762
    alt[hit] <- 1.013*alt[hit]+2.688
  }
  vapply(scenario_names,function(s)
    as.numeric(age*ast/(d$platelets*factors[[s]]*sqrt(alt))>2.67),numeric(nrow(d)))
}
Ybase <- calc_Y(FALSE,'measured')
Ycap <- calc_Y(TRUE,'measured')
Ycapbridge <- calc_Y(TRUE,'bridged')
Ybridge <- calc_Y(FALSE,'bridged')
if('high' %in% names(d)) {
  valid <- is.finite(d$high)
  if(any(Ybase[valid,'none']!=d$high[valid])) stop('Raw identity fails Step 09 high')
}
# All estimators share JKn replicates, preserving raw/corrected covariance.
period_results <- list(); prevalence <- list(); index <- 0L
for(p in periods) {
  message('Step 20 JKn: ',p)
  ii <- which(d$period==p); z <- d[ii,]
  des <- svydesign(ids=~psu,strata=~stratum,weights=~weight,data=z,nest=TRUE)
  df <- survey::degf(des)
  if(df<=0) stop('Nonpositive design df: ',p)
  rd <- as.svrepdesign(des,type='JKn',mse=TRUE)
  bb4 <- as.character(cut(z$RIDAGEYR,c(20,40,60,80,Inf),right=FALSE,labels=levels4))
  bb5 <- as.character(band5(z$RIDAGEYR))
  if(!setequal(unique(bb4),levels4)||!setequal(unique(bb5),levels5)) stop('Empty age band in ',p)
  outcomes <- list(P5_measured=Ycap[ii,,drop=FALSE],
                   P5_bridged=Ycapbridge[ii,,drop=FALSE],
                   P15_five_year=Ybase[ii,,drop=FALSE],
                   P15_five_year_bridged=Ybridge[ii,,drop=FALSE],
                   P15_spline=Ybase[ii,,drop=FALSE],
                   P15_spline_bridged=Ybridge[ii,,drop=FALSE],
                   Step13_four_band=Ybase[ii,,drop=FALSE],
                   Step13_four_band_bridged=Ybridge[ii,,drop=FALSE])
  names_out <- unlist(lapply(names(outcomes),function(nm) paste(nm,scenario_names,sep='__')))
  fn <- function(w,data) {
    w <- as.numeric(w)
    if(length(w)!=length(ii)||any(!is.finite(w))||sum(w)<=0) stop('Invalid replicate weights')
    direct <- function(y,bands,levels,shares) {
      val <- numeric(ncol(y))
      for(k in seq_along(levels)) {
        hit <- bands==levels[k]; den <- sum(w[hit])
        if(!is.finite(den)||den<=0) stop('Empty age-band replicate: ',p,' ',levels[k])
        val <- val+shares[k]*colSums(y[hit,,drop=FALSE]*w[hit])/den
      }
      100*val
    }
    v <- c(direct(outcomes$P5_measured,bb4,levels4,std4$share),
           direct(outcomes$P5_bridged,bb4,levels4,std4$share),
           direct(outcomes$P15_five_year,bb5,levels5,std5),
           direct(outcomes$P15_five_year_bridged,bb5,levels5,std5),
           vapply(seq_along(scenario_names),function(j)
             logistic_standard(w,outcomes$P15_spline[,j],ii),numeric(1)),
           vapply(seq_along(scenario_names),function(j)
             logistic_standard(w,outcomes$P15_spline_bridged[,j],ii),numeric(1)),
           direct(outcomes$Step13_four_band,bb4,levels4,std4$share),
           direct(outcomes$Step13_four_band_bridged,bb4,levels4,std4$share))
    names(v) <- names_out
    v
  }
  est <- withReplicates(rd,fn,return.replicates=FALSE)
  mn <- as.numeric(coef(est)); names(mn) <- names_out
  vv <- as.matrix(vcov(est)); dimnames(vv) <- list(names_out,names_out)
  period_results[[p]] <- list(mean=mn,cov=vv,df=df)
  for(nm in names_out) {
    index <- index+1L
    se <- sqrt(max(0,vv[nm,nm])); tcrit <- qt(.975,df)
    prevalence[[index]] <- data.frame(period=p,analysis=sub('__.*','',nm),
      platelet_scenario=sub('.*__','',nm),prevalence_pp=unname(mn[nm]),
      ci_lower_pp=max(0,unname(mn[nm]-tcrit*se)),
      ci_upper_pp=min(100,unname(mn[nm]+tcrit*se)),df=df,n=nrow(z))
  }
}
write.csv(do.call(rbind,prevalence),file.path(out,'sensitivity_period_prevalence.csv'),row.names=FALSE)
compare <- function(analysis,first,last,label,chemistry='measured') {
  a <- period_results[[first]]; b <- period_results[[last]]
  delta <- b$mean-a$mean; vv <- b$cov+a$cov
  df <- a$df+b$df; tcrit <- qt(.975,df)
  raw_key <- paste(analysis,'none',sep='__')
  lapply(scenario_names[-1],function(s) {
    key <- paste(analysis,s,sep='__')
    r <- unname(delta[raw_key]); c <- unname(delta[key]); removed <- r-c
    sr <- sqrt(max(0,vv[raw_key,raw_key])); ss <- sqrt(max(0,vv[key,key]))
    sm <- sqrt(max(0,vv[raw_key,raw_key]+vv[key,key]-2*vv[raw_key,key]))
    data.frame(analysis=analysis,endpoint=label,platelet_scenario=s,chemistry=chemistry,
      raw_change_pp=r,raw_ci_lower_pp=r-tcrit*sr,raw_ci_upper_pp=r+tcrit*sr,
      corrected_change_pp=c,corrected_ci_lower_pp=c-tcrit*ss,
      corrected_ci_upper_pp=c+tcrit*ss,removed_pp=removed,
      removed_ci_lower_pp=removed-tcrit*sm,removed_ci_upper_pp=removed+tcrit*sm,
      share_removed_pct=if(abs(r)>1e-10) 100*removed/r else NA_real_,df=df)
  })
}
endpoint <- '1999-2002_to_2015-2018'
rows <- c(compare('P5_measured',periods[1],periods[5],endpoint),
          compare('P5_bridged',periods[1],periods[5],endpoint,'bridged'),
          compare('P15_five_year',periods[1],periods[5],endpoint),
          compare('P15_five_year_bridged',periods[1],periods[5],endpoint,'bridged'),
          compare('P15_spline',periods[1],periods[5],endpoint),
          compare('P15_spline_bridged',periods[1],periods[5],endpoint,'bridged'),
          compare('Step13_four_band',periods[1],periods[5],endpoint),
          compare('Step13_four_band',periods[1],periods[4],
                  '1999-2002_to_2011-2014'),
          compare('Step13_four_band',periods[4],periods[5],
                  '2011-2014_to_2015-2018'),
          compare('Step13_four_band_bridged',periods[4],periods[5],
                  '2011-2014_to_2015-2018','bridged'))
res <- do.call(rbind,rows)
res$analysis[res$analysis %in% c('Step13_four_band','Step13_four_band_bridged') & res$endpoint!='1999-2002_to_2015-2018'] <- 'P16'
res$analysis[res$analysis=='Step13_four_band'] <- 'Step13_reference'
# Step13_bridged: reuse the Step 13 joint-chemistry estimate and covariance.
step13 <- read_required(file.path(r13,'age_standardized_endpoint_impact.csv'))
for(s in scenario_names[-1]) {
  for(chem in c('measured','bridged')) {
    row <- step13[step13$platelet_scenario==s & step13$chemistry==chem,]
    if(nrow(row)!=1) stop('Step 13 missing unique ',s,' / ',chem,' row')
    res <- rbind(res,data.frame(analysis=if(chem=='bridged') 'Step13_bridged' else 'Step13_original',
      endpoint=endpoint,platelet_scenario=s,chemistry=chem,
      raw_change_pp=row$raw_change_pp,raw_ci_lower_pp=row$raw_ci_lower_pp,
      raw_ci_upper_pp=row$raw_ci_upper_pp,corrected_change_pp=row$corrected_change_pp,
      corrected_ci_lower_pp=row$corrected_ci_lower_pp,corrected_ci_upper_pp=row$corrected_ci_upper_pp,
      removed_pp=row$removed_pp,removed_ci_lower_pp=row$removed_ci_lower_pp,
      removed_ci_upper_pp=row$removed_ci_upper_pp,share_removed_pct=row$share_removed_pct,df=row$df))
  }
}
# P2c: independent single-cycle 2007-08 -> 2009-10 comparison.
# Retain the same lab-complete adult cohort, correction scenarios, and std4 reference.
cycle_results <- list(); cycle_prevalence <- list()
for(yr in c(2007L,2009L)) {
  message('Step 20 P2c JKn cycle: ',yr)
  ii <- which(d$year==yr); z <- d[ii,]
  if(!length(ii)) stop('Missing P2c NHANES cycle: ',yr)
  des <- svydesign(ids=~psu,strata=~stratum,weights=~weight,data=z,nest=TRUE)
  df <- survey::degf(des)
  if(!is.finite(df) || df<=0) stop('Nonpositive P2c cycle design df: ',yr)
  rd <- as.svrepdesign(des,type='JKn',mse=TRUE)
  bb4 <- as.character(cut(z$RIDAGEYR,c(20,40,60,80,Inf),right=FALSE,labels=levels4))
  if(!setequal(unique(bb4),levels4)) stop('Empty P2c age band: ',yr)
  yy <- Ybase[ii,,drop=FALSE]
  keys <- c(paste('P2c_crude',scenario_names,sep='__'),
            paste('P2c_standardized',scenario_names,sep='__'))
  fn <- function(w,data) {
    w <- as.numeric(w)
    if(length(w)!=length(ii) || any(!is.finite(w)) || sum(w)<=0)
      stop('Invalid P2c replicate weights: ',yr)
    crude <- 100*colSums(yy*w)/sum(w)
    standardized <- numeric(ncol(yy))
    for(k in seq_along(levels4)) {
      hit <- bb4==levels4[k]; den <- sum(w[hit])
      if(!is.finite(den) || den<=0) stop('Empty P2c replicate age band: ',yr)
      standardized <- standardized + 100*std4$share[k]*colSums(yy[hit,,drop=FALSE]*w[hit])/den
    }
    ans <- c(crude,standardized); names(ans) <- keys; ans
  }
  est <- withReplicates(rd,fn,return.replicates=FALSE)
  mn <- as.numeric(coef(est)); names(mn) <- keys
  vv <- as.matrix(vcov(est)); dimnames(vv) <- list(keys,keys)
  cycle_results[[as.character(yr)]] <- list(mean=mn,cov=vv,df=df)
  for(key in keys) {
    se <- sqrt(max(0,vv[key,key])); tcrit <- qt(.975,df)
    cycle_prevalence[[length(cycle_prevalence)+1L]] <- data.frame(
      year=yr,analysis=sub('__.*','',key),platelet_scenario=sub('.*__','',key),
      chemistry='measured',prevalence_pp=unname(mn[key]),
      ci_lower_pp=max(0,unname(mn[key]-tcrit*se)),
      ci_upper_pp=min(100,unname(mn[key]+tcrit*se)),df=df,n=nrow(z))
  }
}
write.csv(do.call(rbind,cycle_prevalence),
          file.path(out,'P2c_cycle_prevalence.csv'),row.names=FALSE)
compare_cycle <- function(analysis) {
  a <- cycle_results[['2007']]; b <- cycle_results[['2009']]
  delta <- b$mean-a$mean; vv <- b$cov+a$cov
  df <- a$df+b$df; tcrit <- qt(.975,df)
  raw_key <- paste(analysis,'none',sep='__')
  lapply(scenario_names[-1],function(s) {
    key <- paste(analysis,s,sep='__')
    r <- unname(delta[raw_key]); corrected <- unname(delta[key]); removed <- r-corrected
    sr <- sqrt(max(0,vv[raw_key,raw_key])); ss <- sqrt(max(0,vv[key,key]))
    sm <- sqrt(max(0,vv[raw_key,raw_key]+vv[key,key]-2*vv[raw_key,key]))
    data.frame(analysis=analysis,endpoint='2007-2008_to_2009-2010',
      platelet_scenario=s,chemistry='measured',
      raw_change_pp=r,raw_ci_lower_pp=r-tcrit*sr,raw_ci_upper_pp=r+tcrit*sr,
      corrected_change_pp=corrected,
      corrected_ci_lower_pp=corrected-tcrit*ss,
      corrected_ci_upper_pp=corrected+tcrit*ss,
      removed_pp=removed,removed_ci_lower_pp=removed-tcrit*sm,
      removed_ci_upper_pp=removed+tcrit*sm,
      share_removed_pct=if(abs(r)>1e-10) 100*removed/r else NA_real_,df=df)
  })
}
res <- rbind(res,do.call(rbind,c(compare_cycle('P2c_crude'),
                              compare_cycle('P2c_standardized'))))
write.csv(res,file.path(out,'P2c_P5_P15_P16_endpoint_sensitivities.csv'),row.names=FALSE)
writeLines(c(
 'Step 20. Same laboratory-complete MEC adults and correction definitions as Step 13.',
 'Scenarios: none, boundary_86 (headline), adult_fraction_75, adult_fraction_100.',
 'P2c: 2007-08 to 2009-10 single-cycle crude and four-band-standardized comparisons, measured chemistry.',
 'Step13_bridged: Step 13 jointly estimated chemistry bridge, 2017 AST=1.018*AST+3.762; ALT=1.013*ALT+2.688.',
 'P5: FIB-4 age capped at 80; four-band standard; measured and bridged chemistry.',
 'P15 five-year: direct standardization to pooled fixed weighted age distribution; measured and bridged chemistry.',
 'P15 spline: FIB-4 original age; model spline of age capped at 80, knots 35,50,65, boundaries 20,80; no sex term; measured and bridged chemistry.',
 'P15 spline: weighted logistic regression with weights divided by their mean; fixed pooled capped-age reference.',
 'P16: original four-band standard; both 1999-2002 to 2011-2014 and 2011-2014 to 2015-2018; latter measured and bridged chemistry.',
 'Paired JKn within period; independent-period covariance addition; t CIs with summed survey design df.',
 'Platelet corrections are hypothetical measurement-bias sensitivities, not validated laboratory calibrations.',
 'Benchmark numbers are never imposed; numerical agreement requires running against local data.'),
 file.path(out,'methods_and_limitations.txt'))
print(res[,c('analysis','endpoint','platelet_scenario','chemistry','raw_change_pp','corrected_change_pp','corrected_ci_lower_pp','corrected_ci_upper_pp','share_removed_pct')],row.names=FALSE)
message('Saved Step 20 outputs: ',out)