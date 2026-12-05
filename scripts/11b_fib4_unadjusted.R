# Step 11b: supplementary UNADJUSTED survey-weighted prevalence and paired contrasts.
# Run: Rscript scripts/11b_fib4_unadjusted.R
suppressPackageStartupMessages(library(survey))
args <- commandArgs(trailingOnly=FALSE)
script <- sub('^--file=', '', grep('^--file=',args,value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,'results','11_fib4_sensitivity')
d <- read.csv(file.path(out,'participants_scenarios_mec.csv'),stringsAsFactors=FALSE)
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
# 95% CIs use t on design degrees of freedom (NCHS analytic guidelines): df = PSUs - strata;
# for a change between two independent periods, the two periods' df are added.
design_df <- function(stratum,psu) length(unique(paste(stratum,psu,sep='#')))-length(unique(stratum))
tq <- function(df) qt(0.975,df)
# Supplementary analysis is uncapped, pregnancy retained; primary adjusted results are in 11c.
d <- d[d$age_rule=='uncapped',]
b0 <- d[d$platelet_scenario=='none' & d$chemistry=='measured',]
pdf <- sapply(periods,function(p) design_df(paste(p,b0$stratum[b0$period==p]),b0$psu[b0$period==p]))
ydf <- sapply(c(2007,2009),function(y) design_df(b0$stratum[b0$year==y],b0$psu[b0$year==y]))
keys <- unique(d[,c('platelet_scenario','chemistry')])
res <- list(); paired <- list(); nr <- 0; np <- 0
for(i in seq_len(nrow(keys))) {
  ps <- keys$platelet_scenario[i]; chem <- keys$chemistry[i]
  x <- d[d$platelet_scenario==ps & d$chemistry==chem,]
  x$stratum_id <- interaction(x$period,x$stratum,drop=TRUE)
  s <- svydesign(ids=~psu,strata=~stratum_id,weights=~weight,data=x,nest=TRUE)
  for(a in c('all','none','nonheavy','heavy')) for(m in c('all','no','yes')) {
    if((a=='all')!=(m=='all')) next
    vals <- list()
    for(p in periods) {
      z <- if(a=='all') subset(s,period==p) else subset(s,period==p & alcohol==a & mets==m)
      if(nrow(z$variables)==0) next
      q <- tryCatch(svymean(~high,z),error=function(e)e)
      if(inherits(q,'error')) next
      mu <- unname(coef(q)[1]); se <- unname(SE(q)[1]); vals[[p]] <- c(mu=mu,var=se^2)
      nr <- nr+1; res[[nr]] <- data.frame(metric='prevalence',platelet_scenario=ps,chemistry=chem,alcohol=a,mets=m,period=p,estimate_pp=100*mu,ci_lower_pp=100*max(0,mu-tq(pdf[[p]])*se),ci_upper_pp=100*min(1,mu+tq(pdf[[p]])*se),df=pdf[[p]])
    }
    if(all(c(periods[1],periods[5]) %in% names(vals))) {
      v1 <- vals[[periods[1]]]; v2 <- vals[[periods[5]]]; delta <- v2['mu']-v1['mu']; se <- sqrt(v1['var']+v2['var'])
      nr <- nr+1; res[[nr]] <- data.frame(metric='endpoint_change',platelet_scenario=ps,chemistry=chem,alcohol=a,mets=m,period='2015-2018 minus 1999-2002',estimate_pp=100*delta,ci_lower_pp=100*(delta-tq(pdf[[1]]+pdf[[5]])*se),ci_upper_pp=100*(delta+tq(pdf[[1]]+pdf[[5]])*se),df=pdf[[1]]+pdf[[5]])
    }
  }
}
write.csv(if(length(res)) do.call(rbind,res) else data.frame(),file.path(out,'unadjusted_prevalence_mec.csv'),row.names=FALSE)
# Valid paired SE: within-person differences in indicator outcomes, then endpoint difference.
# Use each chemistry scale's raw scenario as comparator; full-sample design retained.
for(chem in unique(d$chemistry)) {
  raw <- d[d$platelet_scenario=='none' & d$chemistry==chem,c('SEQN','year','high')]
  names(raw)[3] <- 'raw_high'
  for(ps in setdiff(unique(d$platelet_scenario),'none')) {
    x <- d[d$platelet_scenario==ps & d$chemistry==chem,]
    x <- merge(x,raw,by=c('SEQN','year'),sort=FALSE,all.x=TRUE)
    if(anyNA(x$raw_high)) stop('Raw scenario missing participant')
    x$contrast <- x$high-x$raw_high
    x$stratum_id <- interaction(x$period,x$stratum,drop=TRUE)
    s <- svydesign(ids=~psu,strata=~stratum_id,weights=~weight,data=x,nest=TRUE)
    for(a in c('all','none','nonheavy','heavy')) for(m in c('all','no','yes')) {
      if((a=='all')!=(m=='all')) next
      vals <- list()
      for(p in c(periods[1],periods[5])) {
        z <- if(a=='all') subset(s,period==p) else subset(s,period==p & alcohol==a & mets==m)
        if(nrow(z$variables)==0) next
        q <- tryCatch(svymean(~contrast,z),error=function(e)e)
        if(inherits(q,'error')) next
        vals[[p]] <- c(mu=unname(coef(q)[1]),var=unname(SE(q)[1])^2)
      }
      if(length(vals)!=2) next
      first <- vals[[periods[1]]]; last <- vals[[periods[5]]]
      delta <- last['mu']-first['mu']; se <- sqrt(first['var']+last['var'])
      np <- np+1; paired[[np]] <- data.frame(platelet_scenario=ps,chemistry=chem,alcohol=a,mets=m,comparison='corrected endpoint change minus raw endpoint change',difference_pp=100*delta,ci_lower_pp=100*(delta-tq(pdf[[1]]+pdf[[5]])*se),ci_upper_pp=100*(delta+tq(pdf[[1]]+pdf[[5]])*se),df=pdf[[1]]+pdf[[5]])
    }
  }
}
write.csv(if(length(paired)) do.call(rbind,paired) else data.frame(),file.path(out,'unadjusted_paired_endpoint_contrasts_mec.csv'),row.names=FALSE)
# Single-cycle breakpoint: 2007-08 vs 2009-10, unadjusted survey-weighted prevalence (two distinct 2-year cycles).
cycle_rows <- list(); nb <- 0
for(ps in unique(d$platelet_scenario)) for(chem in unique(d$chemistry)) {
  x <- d[d$platelet_scenario==ps & d$chemistry==chem & d$year %in% c(2007,2009),]
  x$stratum_id <- interaction(x$year,x$stratum,drop=TRUE)
  s <- svydesign(ids=~psu,strata=~stratum_id,weights=~weight,data=x,nest=TRUE)
  for(a in c('all','none','nonheavy','heavy')) for(m in c('all','no','yes')) {
    if((a=='all')!=(m=='all')) next
    vals <- list()
    for(y in c(2007,2009)) {
      z <- if(a=='all') subset(s,year==y) else subset(s,year==y & alcohol==a & mets==m)
      if(nrow(z$variables)==0) next
      v <- tryCatch(svymean(~high,z),error=function(e)e)
      if(inherits(v,'error')) next
      vals[[as.character(y)]] <- c(est=unname(coef(v)[1]),var=unname(SE(v)[1])^2)
    }
    if(length(vals)!=2) next
    change <- vals[['2009']]['est']-vals[['2007']]['est']; se <- sqrt(vals[['2007']]['var']+vals[['2009']]['var'])
    nb <- nb+1; cycle_rows[[nb]] <- data.frame(platelet_scenario=ps,chemistry=chem,alcohol=a,mets=m,comparison='2009-2010 minus 2007-2008',change_pp=100*change,ci_lower_pp=100*(change-tq(sum(ydf))*se),ci_upper_pp=100*(change+tq(sum(ydf))*se),df=sum(ydf))
  }
}
write.csv(if(length(cycle_rows)) do.call(rbind,cycle_rows) else data.frame(),file.path(out,'breakpoint_2007_2009_mec.csv'),row.names=FALSE)
writeLines(c('Supplementary only: unadjusted survey-weighted FIB-4 >2.67 prevalence.', 'Paired scenario endpoint contrasts use within-person indicator differences and independent-period Taylor variances.', 'These CIs DO NOT apply to adjusted predictive margins or their percent share removed.'),file.path(out,'11b_methods_notes.txt'))
cat('Wrote supplementary unadjusted results to',out,'\n')
