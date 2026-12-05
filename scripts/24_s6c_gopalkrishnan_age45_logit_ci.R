#!/usr/bin/env Rscript
# S6C: Gopalkrishnan main 1999-March 2020, age strictly >45,
# survey-weighted high-FIB4 prevalence with logit-type 95% CIs.
# Run: Rscript scripts/24_s6c_gopalkrishnan_age45_logit_ci.R
suppressPackageStartupMessages(library(survey))
args <- grep('^--file=', commandArgs(FALSE), value=TRUE)
if (!length(args)) stop('Run with Rscript')
root <- dirname(dirname(normalizePath(sub('^--file=', '', args[1]))))
source_path <- file.path(root,'results','17_gopalkrishnan_main','participants.csv')
if (!file.exists(source_path)) stop('Missing Step 17a participants: ',source_path)
d <- read.csv(source_path,stringsAsFactors=FALSE)
need <- c('SEQN','RIDAGEYR','year','period','alcohol_group','high_fib4',
          'eligible_exclude_unknown','eligible_exclude_positive_only','weight','stratum','psu')
if (!all(need %in% names(d))) stop('Missing Step 17a columns: ',paste(setdiff(need,names(d)),collapse=', '))
if (anyDuplicated(d$SEQN)) stop('Duplicate SEQN')
periods <- c('1999-2004','2005-2012','2013-2020')
groups <- c('increased','not_increased')
variants <- c('exclude_unknown','exclude_positive_only')
if (!setequal(unique(d$period),periods)) stop('Unexpected Step 17 periods')
d$design_stratum <- interaction(d$year,d$stratum,drop=TRUE)
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
rows <- list()
for (v in variants) {
  flag <- paste0('eligible_',v)
  x <- d[d[[flag]]==1,]
  if (!nrow(x) || any(!is.finite(x$weight) | x$weight<=0) ||
      anyNA(x[c('stratum','psu','high_fib4','RIDAGEYR')]) ||
      !all(x$high_fib4 %in% c(0,1))) stop('Invalid eligible cohort: ',v)
  des <- svydesign(ids=~psu,strata=~design_stratum,weights=~weight,data=x,nest=TRUE)
  for (p in periods) for (g in groups) {
    sub <- subset(des,period==p & alcohol_group==g & RIDAGEYR>45)
    if (!nrow(sub$variables)) stop('Empty age>45 domain: ',v,' ',p,' ',g)
    fit <- svyciprop(~high_fib4,sub,method='logit',level=0.95,na.rm=FALSE)
    ci <- as.numeric(confint(fit))
    rows[[length(rows)+1L]] <- data.frame(variant=v,period=p,
      alcohol_group=g,age_domain='age_gt45',n=nrow(sub$variables),
      cases=sum(sub$variables$high_fib4),prevalence_pct=100*as.numeric(coef(fit)),
      ci_low_pct=100*ci[1],ci_high_pct=100*ci[2],
      design_df=degf(sub),weighted_population=sum(weights(sub)),
      ci_method='survey svyciprop logit 95%')
  }
}
res <- do.call(rbind,rows)
if (nrow(res)!=12 || any(!is.finite(res$prevalence_pct)) ||
    any(!is.finite(res$ci_low_pct)) || any(!is.finite(res$ci_high_pct)) ||
    any(res$ci_low_pct>res$prevalence_pct | res$ci_high_pct<res$prevalence_pct))
  stop('Invalid S6C estimates')
out <- file.path(root,'results','24_supplementary_tables')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
write.csv(res,file.path(out,'s6c_gopalkrishnan_age_gt45_logit_ci.csv'),row.names=FALSE)
writeLines(c('Gopalkrishnan Step 17 main cohort, 1999-March 2020.',
 'Age >45 is strictly greater than 45; high_fib4 and its age-dependent cutoff are inherited from Step 17a.',
 'Separate hepatitis missingness conventions retained; exclude_positive_only is the main sensitivity convention.',
 'Survey design uses year-specific strata, PSUs and Step 17a era weights.',
 '95% logit-type CIs computed by survey::svyciprop(method="logit") on survey subpopulations.',
 'This script estimates raw prevalence, not paired platelet-correction effects.'),
 file.path(out,'s6c_methods.txt'))
cat('Wrote ',nrow(res),' S6C rows to ',out,'\n',sep='')
