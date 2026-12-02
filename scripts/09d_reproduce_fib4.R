# Candidate survey implementation; run only after reviewing cohort rules.
library(survey)
args <- commandArgs(trailingOnly=FALSE)
script <- sub('^--file=', '', grep('^--file=',args,value=TRUE)[1])
out <- file.path(dirname(dirname(normalizePath(script))), 'results','09_reproduce_fib4')
d <- read.csv(file.path(out,'participants_analysis_population.csv'))
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
d$period <- factor(d$period); d$age45 <- factor(d$age45); d$sex <- factor(d$sex); d$smoking <- factor(d$smoking)
# Preserve masked strata across paired cycles; separate independent 4-year periods.
d$stratum_id <- interaction(d$period,d$stratum,drop=TRUE)
s <- svydesign(ids=~psu,strata=~stratum_id,weights=~weight,data=d,nest=TRUE)
s <- subset(s,eligible==1)
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
rows <- list(); issues <- list()
add <- function(metric,a,m,p,e,l=NA,u=NA) {rows[[length(rows)+1]] <<- data.frame(metric=metric,alcohol=a,mets=m,period=p,estimate=e,ci_lower=l,ci_upper=u)}
add('count','all','all','1999-2018',nrow(s$variables))
for (p in periods) {
  z <- subset(s,period==p); if(nrow(z$variables)==0) next
  q <- svymean(~high,z); ci <- coef(q)+c(-1,1)*1.96*SE(q); add('overall','all','all',p,100*coef(q),100*max(0,ci[1]),100*min(1,ci[2]))
}
for(a in c('none','nonheavy','heavy')) for(m in c('no','yes')) {
  add('count',a,m,'1999-2018',sum(s$variables$alcohol==a & s$variables$mets==m))
  for(p in periods) {
    z <- subset(s,period==p); if(nrow(z$variables)==0) next
    z <- update(z, member=as.numeric(alcohol==a & mets==m)); q <- svymean(~member,z); ci <- coef(q)+c(-1,1)*1.96*SE(q)
    add('figure1',a,m,p,100*coef(q),100*max(0,ci[1]),100*min(1,ci[2]))
  }
}
# Figure 2: marginally adjusted probability. One logistic model per period (all six groups,
# age45, sex, smoking); each group's prediction is averaged over that period's whole eligible
# sample with every person assigned to the group (predictive margins). Delta-method SEs,
# conditional on the period's covariate distribution. Periods are independent samples, so the
# change between the first and last period has variance se1^2 + se2^2.
groups <- c('none|no','nonheavy|no','heavy|no','none|yes','nonheavy|yes','heavy|yes')
s <- update(s, group=factor(paste(alcohol,mets,sep='|'),levels=groups))
margins <- list()
for(p in periods) tryCatch({
  z <- subset(s,period==p); fit <- svyglm(high~group+age45+sex+smoking,design=z,family=quasibinomial())
  if(anyNA(coef(fit)) || !fit$converged) stop('Nonestimable model')
  ref <- z$variables; w <- weights(z); w <- w/sum(w); V <- vcov(fit); b <- coef(fit)
  for(g in groups) {
    ref$group <- factor(g,levels=groups); X <- model.matrix(delete.response(terms(fit)),ref,contrasts.arg=fit$contrasts,xlev=fit$xlevels); X <- X[,names(b),drop=FALSE]
    pr <- plogis(drop(X%*%b)); est <- sum(w*pr); grad <- colSums(X*(w*pr*(1-pr))); se <- sqrt(drop(t(grad)%*%V%*%grad))
    margins[[paste(g,p)]] <- c(est=est,se=se); am <- strsplit(g,'|',fixed=TRUE)[[1]]
    add('figure2',am[1],am[2],p,100*est,100*max(0,est-1.96*se),100*min(1,est+1.96*se))
  }
},error=function(e) {issues[[length(issues)+1]] <<- data.frame(alcohol='all',mets=p,error=conditionMessage(e))})
for(g in groups) {
  x <- margins[[paste(g,periods[1])]]; y <- margins[[paste(g,periods[5])]]; if(is.null(x)||is.null(y)) next
  est <- y[['est']]-x[['est']]; se <- sqrt(x[['se']]^2+y[['se']]^2); am <- strsplit(g,'|',fixed=TRUE)[[1]]
  add('figure2_change',am[1],am[2],'2015-2018 minus 1999-2002',100*est,100*(est-1.96*se),100*(est+1.96*se))
}
write.csv(do.call(rbind,rows),file.path(out,'reproduced_estimates.csv'),row.names=FALSE)
write.csv(if(length(issues)) do.call(rbind,issues) else data.frame(alcohol=character(),mets=character(),error=character()),file.path(out,'model_errors.csv'),row.names=FALSE)
writeLines(c('Candidate: MEC weights (WTMEC4YR 1999-2002, WTMEC2YR/2 later); one logistic model per period with six alcohol x MetS groups, age45, sex, smoking; predictive margins over each period\'s eligible sample; delta-method SEs conditional on that distribution; change SE from independent periods; normal CI clipped for probabilities; lonely PSU adjust.',capture.output(sessionInfo())),file.path(out,'model_specification.txt'))

