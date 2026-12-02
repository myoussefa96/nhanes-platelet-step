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
  tryCatch({
    z <- subset(s,alcohol==a & mets==m); fit <- svyglm(high~period+age45+sex+smoking,design=z,family=quasibinomial())
    if(anyNA(coef(fit)) || !fit$converged) stop('Nonestimable model')
    ref <- z$variables; w <- weights(z); w <- w/sum(w); V <- vcov(fit); b <- coef(fit); preds <- list()
    for(p in periods) {
      ref$period <- factor(p,levels=levels(d$period)); X <- model.matrix(delete.response(terms(fit)),ref,contrasts.arg=fit$contrasts,xlev=fit$xlevels); X <- X[,names(b),drop=FALSE]
      pr <- plogis(drop(X%*%b)); est <- sum(w*pr); g <- colSums(X*(w*pr*(1-pr))); se <- sqrt(drop(t(g)%*%V%*%g)); preds[[p]] <- list(est=est,g=g)
      add('figure2',a,m,p,100*est,100*max(0,est-1.96*se),100*min(1,est+1.96*se))
    }
    x <- preds[[periods[1]]]; y <- preds[[periods[5]]]; g <- y$g-x$g; est <- y$est-x$est; se <- sqrt(drop(t(g)%*%V%*%g)); add('figure2_change',a,m,'2015-2018 minus 1999-2002',100*est,100*(est-1.96*se),100*(est+1.96*se))
  },error=function(e) {issues[[length(issues)+1]] <<- data.frame(alcohol=a,mets=m,error=conditionMessage(e))})
}
write.csv(do.call(rbind,rows),file.path(out,'reproduced_estimates.csv'),row.names=FALSE)
write.csv(if(length(issues)) do.call(rbind,issues) else data.frame(alcohol=character(),mets=character(),error=character()),file.path(out,'model_errors.csv'),row.names=FALSE)
writeLines(c('Candidate: fasting weights; subgroup-specific pooled logistic models; fixed subgroup weighted covariate distribution; delta-method covariance conditional on reference distribution; normal CI clipped for probabilities; lonely PSU adjust.',capture.output(sessionInfo())),file.path(out,'model_specification.txt'))

