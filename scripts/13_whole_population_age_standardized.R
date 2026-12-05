# Step 13: age-standardized FIB-4 >2.67 among all MEC adults age >=20.
# Run: Rscript scripts/13_whole_population_age_standardized.R
# Optional fixed age reference: results/13_whole_population/age_standard_weights.csv
#   columns: age_band,share ; age bands 20-39,40-59,60-79,80+
# Default reference: pooled 1999-2018 survey-weighted age distribution among
#   laboratory-complete MEC adults (fixed across periods and scenarios).
# The pooled standard is NOT assumed to match the original course project.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=',args,value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
r09 <- file.path(root,'results','09_reproduce_fib4')
r08 <- file.path(root,'results','08_correction_factors')
out <- file.path(root,'results','13_whole_population')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
# 95% CIs use t on design degrees of freedom (NCHS analytic guidelines): df = PSUs - strata;
# for a change between two independent periods, the two periods' df are added.
design_df <- function(stratum,psu) length(unique(paste(stratum,psu,sep='#')))-length(unique(stratum))
tq <- function(df) qt(0.975,df)
source <- file.path(r09,'participants_analysis_population_mec.csv')
if (!file.exists(source)) source <- file.path(r09,'participants_analysis_population.csv')
if (!file.exists(source)) stop('Missing Step 09 full design-population CSV')
message('Reading FULL MEC design population (not the Lee eligible subset)...')
d <- read.csv(source,stringsAsFactors=FALSE)
required <- c('SEQN','RIDAGEYR','year','period','ast','alt','platelets','weight','stratum','psu')
if (length(setdiff(required,names(d)))) stop('Missing columns: ',paste(setdiff(required,names(d)),collapse=', '))
if ('RIDSTATR' %in% names(d)) d <- d[d$RIDSTATR==2,]
d <- d[is.finite(d$RIDAGEYR)&d$RIDAGEYR>=20 & is.finite(d$ast)&d$ast>=0 &
       is.finite(d$alt)&d$alt>0 & is.finite(d$platelets)&d$platelets>0 &
       is.finite(d$weight)&d$weight>0 & !is.na(d$stratum)&!is.na(d$psu),]
if (!nrow(d) || anyDuplicated(d$SEQN)) stop('Invalid adult laboratory-complete cohort')
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
if (!setequal(unique(d$period),periods)) stop('Not all five periods present')
d$age_band <- cut(d$RIDAGEYR,c(20,40,60,80,Inf),right=FALSE,
                  labels=c('20-39','40-59','60-79','80+'))
levels_age <- levels(d$age_band)
standard_path <- file.path(out,'age_standard_weights.csv')
if (file.exists(standard_path)) {
  std <- read.csv(standard_path,stringsAsFactors=FALSE)
  if (!all(c('age_band','share') %in% names(std)) || anyDuplicated(std$age_band) ||
      !setequal(std$age_band,levels_age)) stop('Invalid age_standard_weights.csv')
  std <- std[match(levels_age,std$age_band),]
  if (any(!is.finite(std$share)) || any(std$share<=0) || abs(sum(std$share)-1)>1e-8)
    stop('Age standard shares must be positive and sum to 1')
  reference <- 'user_supplied_fixed_age_standard'
} else {
  sw <- tapply(d$weight,d$age_band,sum)
  std <- data.frame(age_band=levels_age,share=as.numeric(sw[levels_age]/sum(sw)))
  reference <- 'pooled_1999_2018_lab_complete_MEC_adults'
}
write.csv(std,file.path(out,'age_standard_used.csv'),row.names=FALSE)
# Construct the same platelet scenario definitions as Step 11a, but on ALL adults.
sc <- read.csv(file.path(r08,'sensitivity_scenarios.csv'),stringsAsFactors=FALSE)
ages <- read.csv(file.path(r08,'age_specific_factors.csv'),stringsAsFactors=FALSE)
pct <- read.csv(file.path(r08,'percentile_factors.csv'),stringsAsFactors=FALSE)
cyc <- read.csv(file.path(r08,'cycle_specific_factors.csv'),stringsAsFactors=FALSE)
if (anyDuplicated(sc$scenario) || !('none' %in% sc$scenario)) stop('Invalid Step 8 scalar scenarios')
post <- d$year>=2009
factors <- list()
for(i in seq_len(nrow(sc))) {
  v <- ifelse(post,as.numeric(sc$platelet_multiplier[i]),1)
  factors[[sc$scenario[i]]] <- v
}
mult <- rep(NA_real_,nrow(d))
for(i in seq_len(nrow(ages))) {
  hit <- d$RIDAGEYR>=ages$age_min[i] & d$RIDAGEYR<=ages$age_max[i]
  if (any(!is.na(mult[hit]))) stop('Overlapping age correction bands')
  mult[hit] <- ages$platelet_multiplier[i]
}
if (anyNA(mult)) stop('Missing age-specific correction factors')
factors[['adult_age_specific']] <- ifelse(post,mult,1)
q <- pct[pct$age_group=='age20plus',]
q <- q[order(q$observed_platelet_anchor),]
if (nrow(q)<2 || any(diff(q$observed_platelet_anchor)<=0) ||
    any(diff(q$target_platelet_anchor)<=0)) stop('Invalid adult percentile anchors')
xp <- q$observed_platelet_anchor; fp <- q$target_platelet_anchor
mapped <- approx(xp,fp,xout=d$platelets,rule=2)$y
lo <- d$platelets<xp[1]; hi <- d$platelets>tail(xp,1)
mapped[lo] <- d$platelets[lo]*fp[1]/xp[1]
mapped[hi] <- d$platelets[hi]*tail(fp,1)/tail(xp,1)
factors[['percentile_age20plus']] <- ifelse(post,mapped/d$platelets,1)
cy <- cyc$platelet_multiplier[match(d$year,cyc$year)]
if (anyNA(cy)) stop('Missing cycle correction factors')
factors[['child_cycle_specific']] <- ifelse(post,cy,1)
if (any(abs(factors[['none']]-1)>1e-12)) stop('None scenario is not identity')
if (any(!vapply(factors,function(z) all(is.finite(z)&z>0),logical(1)))) stop('Invalid multipliers')
scenario <- expand.grid(platelet_scenario=names(factors),chemistry=c('measured','bridged'),
                        stringsAsFactors=FALSE)
scenario <- scenario[order(scenario$chemistry,scenario$platelet_scenario),]
scenario$key <- paste(scenario$platelet_scenario,scenario$chemistry,sep='|||')
Y <- matrix(NA_real_,nrow(d),nrow(scenario),dimnames=list(NULL,scenario$key))
for(j in seq_len(nrow(scenario))) {
  ast <- d$ast; alt <- d$alt
  if (scenario$chemistry[j]=='bridged') {
    bridge <- d$year==2017
    ast[bridge] <- 1.018*ast[bridge]+3.762
    alt[bridge] <- 1.013*alt[bridge]+2.688
  }
  Y[,j] <- as.numeric(d$RIDAGEYR*ast/(d$platelets*factors[[scenario$platelet_scenario[j]]]*sqrt(alt))>2.67)
}
if ('high' %in% names(d)) {
  valid <- is.finite(d$high)
  if (any(Y[valid,'none|||measured']!=d$high[valid])) stop('Raw identity fails Step 09 high')
}
# Complete-case adult domain is held constant across all scenarios and periods.
# JKn replicate vectors are evaluated jointly, retaining cross-scenario covariance.
period_result <- list(); rows <- list(); k <- 0L
for(p in periods) {
  message('Fitting age-standardized JKn: ',p)
  ii <- which(d$period==p); z <- d[ii,]
  yy <- Y[ii,,drop=FALSE]
  if (any(table(z$age_band)==0)) stop('Empty age band in ',p)
  design <- svydesign(ids=~psu,strata=~stratum,weights=~weight,data=z,nest=TRUE)
  pdf <- design_df(z$stratum,z$psu); tt <- tq(pdf)
  repdesign <- as.svrepdesign(design,type='JKn',mse=TRUE)
  theta <- function(w,data) {
    w <- as.numeric(w)
    if (length(w)!=nrow(yy) || any(!is.finite(w)) || sum(w)<=0) stop('Invalid replicate weights')
    result <- numeric(ncol(yy))
    for(a in seq_along(levels_age)) {
      idx <- which(z$age_band==levels_age[a]); denom <- sum(w[idx])
      if (!is.finite(denom) || denom<=0) stop('Empty age-band replicate: ',p,' ',levels_age[a])
      result <- result + std$share[a]*colSums(yy[idx,,drop=FALSE]*w[idx])/denom
    }
    if (any(!is.finite(result))) stop('Nonfinite standardized replicate')
    names(result) <- scenario$key
    100*result
  }
  est <- withReplicates(repdesign,theta,return.replicates=FALSE)
  means <- as.numeric(coef(est)); V <- as.matrix(vcov(est))
  if (length(means)!=nrow(scenario) || any(dim(V)!=nrow(scenario))) stop('Covariance mismatch')
  period_result[[p]] <- list(mean=means,cov=V,df=pdf)
  for(j in seq_len(nrow(scenario))) {
    k <- k+1L; se <- sqrt(max(0,V[j,j]))
    rows[[k]] <- data.frame(period=p,platelet_scenario=scenario$platelet_scenario[j],
      chemistry=scenario$chemistry[j],prevalence_pp=means[j],
      ci_lower_pp=max(0,means[j]-tt*se),ci_upper_pp=min(100,means[j]+tt*se),
      n=nrow(z),age_standard=reference,df=pdf)
  }
}
write.csv(do.call(rbind,rows),file.path(out,'age_standardized_prevalence.csv'),row.names=FALSE)
first <- period_result[[periods[1]]]; last <- period_result[[periods[5]]]
change <- last$mean-first$mean
V <- last$cov+first$cov # independent disjoint NHANES survey periods
edf <- first$df+last$df; tt <- tq(edf)
endpoint <- list()
for(j in seq_len(nrow(scenario))) {
  raw_j <- match(paste('none',scenario$chemistry[j],sep='|||'),scenario$key)
  if (is.na(raw_j)) stop('Missing uncorrected chemistry comparator')
  a <- change[raw_j]; b <- change[j]; removed <- a-b
  se_a <- sqrt(max(0,V[raw_j,raw_j])); se_b <- sqrt(max(0,V[j,j]))
  se_removed <- sqrt(max(0,V[raw_j,raw_j]+V[j,j]-2*V[raw_j,j]))
  valid <- (a-tt*se_a>0 || a+tt*se_a<0) && abs(a)>1e-10 &&
    scenario$platelet_scenario[j]!='none'  # no share for the uncorrected comparator itself
  share <- share_lo <- share_hi <- NA_real_
  if (valid) {
    share <- 100*removed/a
    grad <- c(100*b/a^2,-100/a)
    var_share <- grad[1]^2*V[raw_j,raw_j]+grad[2]^2*V[j,j]+2*grad[1]*grad[2]*V[raw_j,j]
    se_share <- sqrt(max(0,var_share))
    share_lo <- share-tt*se_share; share_hi <- share+tt*se_share
  }
  endpoint[[j]] <- data.frame(platelet_scenario=scenario$platelet_scenario[j],
    chemistry=scenario$chemistry[j],raw_change_pp=a,
    raw_ci_lower_pp=a-tt*se_a,raw_ci_upper_pp=a+tt*se_a,
    corrected_change_pp=b,corrected_ci_lower_pp=b-tt*se_b,
    corrected_ci_upper_pp=b+tt*se_b,removed_pp=removed,
    removed_ci_lower_pp=removed-tt*se_removed,
    removed_ci_upper_pp=removed+tt*se_removed,
    share_removed_pct=share,share_ci_lower_pct=share_lo,share_ci_upper_pct=share_hi,
    age_standard=reference,df=edf,ci_method='paired JKn covariance; t(design df)/delta 95%')
}
write.csv(do.call(rbind,endpoint),file.path(out,'age_standardized_endpoint_impact.csv'),row.names=FALSE)
write.csv(data.frame(period=periods,n=vapply(periods,function(p) sum(d$period==p),integer(1)),
                     age_standard=reference),file.path(out,'cohort_counts.csv'),row.names=FALSE)
writeLines(c('Population: MEC-examined US adults age >=20 with complete valid AST, ALT, platelets and survey design fields.',
  'Unlike Lee et al. subgroup analysis, does NOT exclude viral hepatitis or require alcohol/MetS/smoking classification.',
  'FIB-4 uses uncapped age; pregnancy retained. These decisions may differ from the course-project population.',
  paste('Fixed age reference:',reference),
  'Age bands: 20-39, 40-59, 60-79, 80+; direct standardization within each period.',
  'If a standard age distribution was supplied, it was read from age_standard_weights.csv.',
  'Otherwise fixed pooled NHANES 1999-2018 weighted reference is used; NOT the 2000 US census standard.',
  'Scenario definitions follow Step 8/11a; CDC BIOPRO_J AST/ALT backward conversion only for 2017-2018.',
  'Stratified PSU JKn within period, joint vector of all scenarios, paired covariance retained.',
  'Endpoint 95% CIs use t on design df (sum of the two periods\' df); ratio CIs use joint-covariance delta method.',
  'Share removed suppressed when uncorrected endpoint-change 95% CI includes zero.',
  'Platelet corrections are hypothetical measurement-bias sensitivities, NOT CDC calibrations.',
  'The course-project +1.20 to +0.19 pp benchmark is external; no estimates are forced to match.'),
  file.path(out,'13_methods_and_limitations.txt'))
message('PASS: wrote five-period prevalence, paired endpoint impacts and methods to ',out)
