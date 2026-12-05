# Step 17b: published 1999-2020 main analysis (raw FIB-4 only).
# Rscript scripts/17b_gopalkrishnan_main_survey.R
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,'results','17_gopalkrishnan_main')
d <- read.csv(file.path(out,'participants.csv'))
periods <- c('1999-2004','2005-2012','2013-2020')
groups <- c('increased','not_increased')
variants <- c('exclude_unknown','exclude_positive_only')
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
if(anyDuplicated(d$SEQN)) stop('Duplicate SEQN')
if(!setequal(unique(d$period),periods)) stop('Unexpected main-analysis periods')
if(any(!is.finite(d$weight[d$eligible_exclude_positive_only==1]))) stop('Bad survey weights')
d$design_stratum <- interaction(d$year,d$stratum,drop=TRUE)
# Published overall estimates from Supplementary Table 1 (main 1999-2020).
bench <- data.frame(period=rep(periods,each=2),
 alcohol_group=rep(groups,length(periods)),
 published_pct=c(1.8,0.8,2.7,1.4,4.3,1.4),
 published_low_pct=c(0.9,0.7,1.8,1.2,2.7,1.1),
 published_high_pct=c(3.3,1.0,4.2,1.6,6.6,1.7))
rows <- list()
for(v in variants) {
  flag <- paste0('eligible_',v)
  design <- svydesign(ids=~psu,strata=~design_stratum,weights=~weight,
                      data=d,nest=TRUE)
  design <- design[d[[flag]]==1, ]
  for(p in periods) for(g in groups) {
    sub <- subset(design,period==p & alcohol_group==g)
    if(nrow(sub$variables)==0) stop('Empty domain: ',v,' ',p,' ',g)
    q <- svyciprop(~high_fib4,sub,method='logit',level=0.95,na.rm=TRUE)
    ci <- confint(q)
    rows[[length(rows)+1]] <- data.frame(variant=v,period=p,alcohol_group=g,
      n=nrow(sub$variables),cases=sum(sub$variables$high_fib4==1),
      prevalence_pct=100*as.numeric(coef(q)),ci_low_pct=100*ci[1],
      ci_high_pct=100*ci[2],design_df=degf(sub),
      weighted_population=sum(weights(sub)))
  }
}
res <- do.call(rbind,rows)
res <- merge(res,bench,by=c('period','alcohol_group'),all.x=TRUE,sort=FALSE)
res$difference_pp <- res$prevalence_pct-res$published_pct
res <- res[order(match(res$variant,variants),match(res$period,periods),
                 match(res$alcohol_group,groups)),]
write.csv(res,file.path(out,'main_prevalence_comparison.csv'),row.names=FALSE)
counts <- aggregate(cbind(n,cases)~variant+period+alcohol_group,data=res,FUN=sum)
counts$published_n_increased <- ifelse(counts$alcohol_group=='increased',
                                      c('1999-2004'=614,'2005-2012'=992,'2013-2020'=868)[counts$period],NA)
counts$published_cases_increased <- ifelse(counts$alcohol_group=='increased',
                                      c('1999-2004'=15,'2005-2012'=41,'2013-2020'=36)[counts$period],NA)
write.csv(counts,file.path(out,'main_cohort_comparison.csv'),row.names=FALSE)
writeLines(c('Step 17 main-analysis reproduction: 1999-2004, 2005-2012, 2013-March 2020.',
 '2017-March 2020 P_ combined files replace 2017-18 J files.',
 '2013-2020 weights scaled by 2/7.2,2/7.2,3.2/7.2.',
 'Raw FIB-4; age >65 threshold 3.25, otherwise 2.67.',
 'Two hepatitis missingness conventions; not selected post hoc.',
 'Survey lonely PSU: adjust. svyciprop logit CI; author CI method may differ.',
 'P_ALQ and hepatitis variable mapping must be reviewed before publication.',
 capture.output(sessionInfo())),file.path(out,'main_methods_and_session.txt'))
print(res,row.names=FALSE)
print(counts,row.names=FALSE)
