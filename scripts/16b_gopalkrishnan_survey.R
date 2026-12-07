# Gopalkrishnan et al. 1999-2018 sensitivity analysis: weighted FIB-4 prevalence.
# Run: Rscript scripts/16b_gopalkrishnan_survey.R
# Depends on: survey; input from 16a_gopalkrishnan_prepare.py
suppressPackageStartupMessages(library(survey))
args <- commandArgs(trailingOnly=FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root, 'results', '16_gopalkrishnan')
d <- read.csv(file.path(out, 'participants.csv'))
periods <- c('1999-2004', '2005-2012', '2013-2018')
groups <- c('increased', 'not_increased')
if (!all(periods %in% d$period[d$eligible == 1])) stop('Empty period')
if (anyDuplicated(d$SEQN)) stop('Duplicate SEQN')
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
# NHANES masked strata/PSUs may repeat across cycles. Cycle-prefixed strata
# prevent accidentally treating different cycles as identical strata.
d$design_stratum <- interaction(d$year, d$stratum, drop=TRUE)
# Singleton PSUs use the survey package's grand-mean centering adjustment.
# Retain the full design before domain restrictions where possible.
variants <- c('exclude_unknown', 'exclude_positive_only')
bench <- data.frame(period=c('1999-2004','2013-2018','1999-2004','2013-2018'),
  alcohol_group=c('increased','increased','not_increased','not_increased'),
  published_pct=c(1.8,5.6,1.5,2.7),
  published_low_pct=c(1.0,3.7,1.3,2.3),
  published_high_pct=c(3.3,8.3,1.8,3.1))
rows <- list()
for (variant in variants) {
  eligible_col <- paste0('eligible_', variant)
  if (!eligible_col %in% names(d)) stop(paste('Missing', eligible_col))
  design <- svydesign(ids=~psu, strata=~design_stratum, weights=~weight,
                      data=d, nest=TRUE)
  design <- design[d[[eligible_col]] == 1, ]
  for (p in periods) for (g in groups) {
    z <- subset(design, period == p & alcohol_group == g)
    n <- nrow(z$variables)
    if (n == 0) {
      rows[[length(rows)+1]] <- data.frame(variant=variant, period=p,
        alcohol_group=g, n=0, cases=0, prevalence_pct=NA_real_,
        ci_low_pct=NA_real_, ci_high_pct=NA_real_, weighted_population=0)
      next
    }
    q <- tryCatch(svyciprop(~high_fib4, z, method='logit', level=0.95,
                            na.rm=TRUE), error=function(e) {
      stop(sprintf('Survey CI failed: variant=%s period=%s group=%s: %s',
                   variant, p, g, conditionMessage(e)))
    })
    ci <- confint(q)
    rows[[length(rows)+1]] <- data.frame(variant=variant, period=p,
      alcohol_group=g, n=n, cases=sum(z$variables$high_fib4 == 1),
      prevalence_pct=100*as.numeric(coef(q)),
      ci_low_pct=100*ci[1], ci_high_pct=100*ci[2],
      weighted_population=sum(weights(z)))
  }
}
res <- do.call(rbind, rows)
res <- merge(res, bench, by=c('period','alcohol_group'), all.x=TRUE, sort=FALSE)
res <- res[order(match(res$variant,variants),match(res$period,periods),
                 match(res$alcohol_group,groups)),]
res$difference_pp <- res$prevalence_pct - res$published_pct
write.csv(res, file.path(out, 'prevalence_comparison.csv'), row.names=FALSE)
counts <- aggregate(cbind(n,cases)~variant+alcohol_group, data=res, FUN=sum)
counts$published_n <- ifelse(counts$alcohol_group=='increased',2275,39944)
counts$difference_n <- counts$n - counts$published_n
write.csv(counts, file.path(out,'cohort_count_comparison.csv'), row.names=FALSE)
writeLines(c(
 'Sensitivity replication; NHANES 1999-2018, MEC weights scaled by era.',
 'Both hepatitis policies reported: exclude unknown and exclude positive only.',
 'HCV RNA code 3 (2013+) denotes negative screening antibody, per CDC.',
 'ALQ120U 1=week, 2=month, 3=year verified in CDC codebooks.',
 'ALQ121 (2017-18) category upper ends are an assumed rule; participants whose metabolic syndrome cannot be classified are excluded (inferred rule).',
 'Uncorrected platelets and AST/ALT; age-specific FIB-4 thresholds.',
 'Survey lonely PSU policy: adjust; domain lonely PSU adjustment enabled.',
 'Survey CIs: svyciprop(logit), 95%; author interval method not established.',
 'Published non-increased 1999-2004 sensitivity estimate 1.5% differs from main estimate 0.8%.',
 'CDC sources: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/HEPC_H.htm',
 'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/HEPC_I.htm',
 'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/ALQ_I.htm',
 'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/ALQ_J.htm',
 capture.output(sessionInfo())),file.path(out,'methods_and_session.txt'))
print(res, row.names=FALSE)
print(counts, row.names=FALSE)