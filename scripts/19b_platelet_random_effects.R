#!/usr/bin/env Rscript
# P14b: survey-based cycle means and REML random-effects meta-regression.
# Run: Rscript scripts/19b_platelet_random_effects.R
# Requires haven, survey, metafor; raw files under nhanes_data/raw/YYYY/.
suppressPackageStartupMessages({library(haven); library(survey); library(metafor)})
a <- grep('^--file=',commandArgs(FALSE),value=TRUE)
if (!length(a)) stop('Run with Rscript scripts/19b_platelet_random_effects.R')
root <- dirname(dirname(normalizePath(sub('^--file=','',a[1]))))
raw <- file.path(root,'nhanes_data','raw')
out <- file.path(root,'results','19_platelet_extras','P14b')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
years <- seq(1999L,2017L,2L)
demos <- c('DEMO',paste0('DEMO_',LETTERS[2:10]))
cbcs <- c('LAB25','L25_B','L25_C',paste0('CBC_',LETTERS[4:10]))
read_xpt <- function(y,n) {
  p <- file.path(raw,as.character(y),paste0(n,'.xpt'))
  if (!file.exists(p)) stop('Missing ',p)
  x <- as.data.frame(haven::read_xpt(p)); names(x) <- toupper(names(x)); x
}
rows <- lapply(seq_along(years),function(i) {
  y <- years[i]; demo <- read_xpt(y,demos[i]); cbc <- read_xpt(y,cbcs[i])
  required <- c('SEQN','RIDAGEYR','RIAGENDR','RIDSTATR','WTMEC2YR','SDMVSTRA','SDMVPSU')
  if (!all(required %in% names(demo))) stop('Missing DEMO fields for ',y)
  if (!all(c('SEQN','LBXPLTSI') %in% names(cbc))) stop('Missing CBC fields for ',y)
  if (anyDuplicated(demo$SEQN) || anyDuplicated(cbc$SEQN)) stop('Duplicate SEQN in ',y)
  x <- merge(demo[,required],cbc[,c('SEQN','LBXPLTSI')],by='SEQN',all.x=TRUE)
  x$year <- y; x
})
d <- do.call(rbind,rows)
d <- subset(d,RIDSTATR==2 & RIDAGEYR>=6 & RIAGENDR %in% c(1,2) &
              is.finite(WTMEC2YR) & WTMEC2YR>1e-70 &
              is.finite(LBXPLTSI) & LBXPLTSI>0 &
              is.finite(SDMVSTRA) & is.finite(SDMVPSU))
d$group <- ifelse(d$RIDAGEYR>=20,'adults','children')
d$female <- as.integer(d$RIAGENDR==2)
d$log_platelets <- log(d$LBXPLTSI)
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
# Reference person: survey-weighted pooled age and female fraction within group.
# Use WTMEC2YR/10 across cycles for the reference person; each cycle
# contributes its two-year population weighting.
# This reference standardizes predictions, but does not affect the per-cycle
# models' own WTMEC2YR survey weights.
refs <- lapply(c('adults','children'),function(g) {
  x <- subset(d,group==g)
  # Reference uses cycle-equal weighting of original WTMEC2YR; avoids
  # requiring WTMEC4YR in the cycle-specific analysis.
  x$ref_weight <- x$WTMEC2YR/10
  # Distinct cycles have distinct design identifiers.
  des <- svydesign(ids=~psu,strata=~stratum,weights=~ref_weight,
                   data=transform(x,stratum=interaction(year,SDMVSTRA),
                                  psu=interaction(year,SDMVSTRA,SDMVPSU)),nest=TRUE)
  z <- svymean(~RIDAGEYR+female,des)
  data.frame(group=g,reference_age=unname(coef(z)['RIDAGEYR']),
             reference_female=unname(coef(z)['female']))
})
refs <- do.call(rbind,refs)
write.csv(refs,file.path(out,'P14b_reference_person.csv'),row.names=FALSE)
cycle_rows <- list()
for (g in c('adults','children')) for (y in years) {
  x <- subset(d,group==g & year==y)
  if (nrow(x)<10) stop('Too few platelet observations for ',g,' ',y)
  r <- refs[refs$group==g,]
  x$age_centered <- x$RIDAGEYR-r$reference_age
  x$female_centered <- x$female-r$reference_female
  des <- svydesign(ids=~SDMVPSU,strata=~SDMVSTRA,weights=~WTMEC2YR,
                   data=x,nest=TRUE)
  if (degf(des)<=0) stop('Insufficient survey degrees of freedom for ',g,' ',y)
  crude <- svymean(~log_platelets,des)
  fit <- svyglm(log_platelets~age_centered+female_centered,design=des)
  # The intercept is the predicted mean at the common age and female fraction.
  cycle_rows[[length(cycle_rows)+1L]] <- data.frame(
    group=g,year=y,n=nrow(x),design_df=degf(des),
    crude_mean=unname(coef(crude)[1]),crude_se=unname(SE(crude)[1]),
    adjusted_mean=unname(coef(fit)['(Intercept)']),
    adjusted_se=sqrt(unname(vcov(fit)['(Intercept)','(Intercept)'])))
}
cycles <- do.call(rbind,cycle_rows)
if (nrow(cycles)!=20 || any(!is.finite(as.matrix(cycles[,c('crude_mean','crude_se','adjusted_mean','adjusted_se')]))))
  stop('Invalid cycle summary')
write.csv(cycles,file.path(out,'P14b_cycle_log_platelet_means.csv'),row.names=FALSE)

# REML random-effects meta-regression with Knapp-Hartung (metafor test='knha').
# The time covariate is centered at the 2009 cycle; a step coefficient then
# represents the abrupt shift at 2009 over and above a common linear trend.
fit_rows <- list(); fitted_rows <- list()
for (g in c('adults','children')) for (version in c('crude','adjusted')) {
  z <- cycles[cycles$group==g,]
  yi <- z[[paste0(version,'_mean')]]
  vi <- z[[paste0(version,'_se')]]^2
  z$post <- as.integer(z$year>=2009)
  z$time <- (z$year-2009)/2
  for (form in c('step_only','step_plus_trend')) {
    mods <- if (form=='step_only') ~post else ~post+time
    fit <- metafor::rma.uni(yi=yi,vi=vi,mods=mods,data=z,method='REML',test='knha')
    idx <- which(rownames(fit$beta)=='post')
    if (length(idx)!=1) stop('Cannot find step coefficient')
    b <- as.numeric(fit$beta[idx,1]); lo <- as.numeric(fit$ci.lb[idx]); hi <- as.numeric(fit$ci.ub[idx])
    tau <- sqrt(fit$tau2)
    # Q-profile CI for tau (metafor default for rma.uni).
    tau_ci <- tryCatch({
      ci <- confint(fit)$random['tau',]
      as.numeric(ci[c('ci.lb','ci.ub')])
    },error=function(e) {warning('Tau CI failed: ',conditionMessage(e));c(NA_real_,NA_real_)})
    fit_rows[[length(fit_rows)+1L]] <- data.frame(
      group=g,version=version,model=form,k=fit$k,
      step_log=b,step_log_ci_lower=lo,step_log_ci_upper=hi,
      step_pct=100*expm1(b),step_pct_ci_lower=100*expm1(lo),
      step_pct_ci_upper=100*expm1(hi),
      step_p=as.numeric(fit$pval[idx]),
      tau_log=tau,tau_log_ci_lower=tau_ci[1],tau_log_ci_upper=tau_ci[2],
      tau_pct=100*expm1(tau),tau_pct_ci_lower=100*expm1(tau_ci[1]),
      tau_pct_ci_upper=100*expm1(tau_ci[2]),
      step_over_tau=if(tau>0) b/tau else NA_real_,
      Q=as.numeric(fit$QE),Q_df=fit$k-fit$p,I2_pct=as.numeric(fit$I2),
      Q_p=as.numeric(fit$QEp),KH_df=fit$k-fit$p)
    fitted_rows[[length(fitted_rows)+1L]] <- data.frame(
      group=g,version=version,model=form,year=z$year,
      observed_log_mean=yi,sampling_se=sqrt(vi),
      fitted_log_mean=as.numeric(fitted(fit)))
  }
}
fits <- do.call(rbind,fit_rows)
write.csv(fits,file.path(out,'P14b_REML_KH_eight_models.csv'),row.names=FALSE)
write.csv(do.call(rbind,fitted_rows),file.path(out,'P14b_fitted_cycle_values.csv'),row.names=FALSE)
# Benchmarks are checks, not enforced assertions: cohort and harmonization may differ.
bench <- subset(fits,(group=='adults' & version=='adjusted') |
                     (group=='children' & version=='adjusted' & model=='step_only'))
write.csv(bench,file.path(out,'P14b_benchmark_comparison_inputs.csv'),row.names=FALSE)
writeLines(c(
 'P14b: 10 survey-weighted cycle means per population; 8 REML meta-regressions.',
 'Per-cycle estimates use WTMEC2YR, SDMVSTRA, SDMVPSU, and log(LBXPLTSI).',
 'Reference age and female share are survey-weighted over the 20 years in each group.',
 'Adjusted cycle mean is the intercept from within-cycle log platelet ~ centered age + centered female.',
 'Sampling variance is the squared design-based SE of the cycle estimate.',
 'Random-effects fits use metafor REML, Knapp-Hartung inference, and profile-likelihood tau CI.',
 'Tau is on the log scale; tau_pct = 100*(exp(tau)-1) is a positive-magnitude interpretation.',
 'Step_over_tau uses the signed log step divided by log-scale tau.',
 'Q and I2 refer to residual heterogeneity after moderators (Q df = k - model coefficients).',
 'Age 80 is top-coded in NHANES; adult age regression treats it as 80.',
 'These estimates cannot prove a laboratory measurement artifact.'),
 file.path(out,'P14b_methods.txt'))
cat('P14b complete:',nrow(cycles),'cycle summaries and',nrow(fits),'models\nOutput:',out,'\n')
