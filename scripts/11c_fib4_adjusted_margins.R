# Step 11c: period-specific, six-group, survey-adjusted predictive margins.
# Run: Rscript scripts/11c_fib4_adjusted_margins.R
suppressPackageStartupMessages(library(survey))
args <- commandArgs(trailingOnly=FALSE)
script <- sub('^--file=', '', grep('^--file=',args,value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,'results','11_fib4_sensitivity')
r09 <- file.path(root,'results','09_reproduce_fib4')
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
alcohols <- c('none','nonheavy','heavy'); mets <- c('no','yes')
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
# 95% CIs use t on design degrees of freedom (NCHS analytic guidelines): df = PSUs - strata;
# for a change between two independent periods, the two periods' df are added.
design_df <- function(stratum,psu) length(unique(paste(stratum,psu,sep='#')))-length(unique(stratum))
tq <- function(df) qt(0.975,df)

# IMPORTANT: Step 09d on the researcher's machine must use the SAME joint
# group+covariates period model and full-period standardization as below.
# A copy of 09d that instead models each group separately is NOT equivalent.
reference_path <- file.path(r09,'reproduced_estimates.csv')
if (!file.exists(reference_path)) reference_path <- file.path(r09,'reproduced_estimates_mec_period.csv')
if (!file.exists(reference_path)) stop('No Step 09 estimates CSV for mandatory 30-point identity check')
reference <- read.csv(reference_path,stringsAsFactors=FALSE)
reference <- reference[reference$metric=='figure2',]
if (nrow(reference)!=30L) stop('Step 09 reference must have exactly 30 Figure 2 rows; found ',nrow(reference))
if (anyDuplicated(reference[c('alcohol','mets','period')])) stop('Duplicate Step 09 Figure 2 keys')

d <- read.csv(file.path(out,'participants_scenarios_mec.csv'),stringsAsFactors=FALSE)
needed <- c('platelet_scenario','chemistry','age_rule','pregnant_flag','high','period','alcohol','mets','age45','sex','smoking','stratum','psu','weight')
if (length(setdiff(needed,names(d)))) stop('Missing columns: ',paste(setdiff(needed,names(d)),collapse=', '))
keys <- unique(d[c('platelet_scenario','chemistry','age_rule')])
rows <- list(); issues <- list(); k <- 0L; j <- 0L
add <- function(...) {k <<- k+1L; rows[[k]] <<- data.frame(...)}
problem <- function(...) {j <<- j+1L; issues[[j]] <<- data.frame(...)}

# Fit ONCE per period, across all six groups. Standardize every group's
# predictions over ALL participants in that period, not its own subgroup.
fit_period <- function(z,p) {
  fit <- svyglm(high ~ group + age45 + sex + smoking, design=z, family=quasibinomial())
  b <- coef(fit)
  if (!isTRUE(fit$converged) || anyNA(b) || any(!is.finite(b))) stop('Nonestimable joint model')
  V <- vcov(fit)
  ref <- z$variables
  w <- as.numeric(weights(z)); w <- w/sum(w)
  ans <- list()
  for(a in alcohols) for(m in mets) {
    label <- paste(a,m,sep='__')
    nd <- ref; nd$group <- factor(label,levels=levels(ref$group))
    X <- model.matrix(delete.response(terms(fit)),data=nd,
                      contrasts.arg=fit$contrasts,xlev=fit$xlevels)
    X <- X[,names(b),drop=FALSE]
    pr <- plogis(drop(X %*% b))
    est <- sum(w*pr)
    g <- colSums(X * as.numeric(w*pr*(1-pr)))
    v <- as.numeric(t(g)%*%V%*%g)
    if (!is.finite(v) || v < -1e-12) stop('Invalid predictive-margin variance')
    ans[[label]] <- list(est=est,var=max(0,v),n=sum(ref$alcohol==a & ref$mets==m))
  }
  ans
}

for(i in seq_len(nrow(keys))) for(preg in c('retained','excluded')) {
  ps <- keys$platelet_scenario[i]; chem <- keys$chemistry[i]; ar <- keys$age_rule[i]
  x <- d[d$platelet_scenario==ps & d$chemistry==chem & d$age_rule==ar,]
  if (preg=='excluded') x <- x[x$pregnant_flag==0,]
  x$period <- factor(x$period,levels=periods)
  x$age45 <- factor(x$age45); x$sex <- factor(x$sex); x$smoking <- factor(x$smoking)
  x$group <- factor(paste(x$alcohol,x$mets,sep='__'),
                    levels=as.vector(outer(alcohols,mets,paste,sep='__')))
  x$stratum_id <- interaction(x$period,x$stratum,drop=TRUE)
  s <- svydesign(ids=~psu,strata=~stratum_id,weights=~weight,data=x,nest=TRUE)
  margins <- list()
  pdf <- sapply(periods,function(p) design_df(paste(p,x$stratum[x$period==p]),x$psu[x$period==p]))
  for(p in periods) {
    z <- subset(s,period==p)
    val <- tryCatch(fit_period(z,p),error=function(e)e)
    if (inherits(val,'error')) {
      problem(platelet_scenario=ps,chemistry=chem,age_rule=ar,pregnancy=preg,period=p,error=conditionMessage(val))
      next
    }
    margins[[p]] <- val
    for(a in alcohols) for(m in mets) {
      v <- val[[paste(a,m,sep='__')]]; se <- sqrt(v$var)
      add(metric='figure2',platelet_scenario=ps,chemistry=chem,age_rule=ar,pregnancy=preg,
          alcohol=a,mets=m,period=p,estimate_pp=100*v$est,
          ci_lower_pp=100*max(0,v$est-tq(pdf[[p]])*se),ci_upper_pp=100*min(1,v$est+tq(pdf[[p]])*se),n=v$n,se_pp=100*se,df=pdf[[p]])
    }
  }
  if (all(c(periods[1],periods[5]) %in% names(margins))) for(a in alcohols) for(m in mets) {
    label <- paste(a,m,sep='__'); first <- margins[[periods[1]]][[label]]; last <- margins[[periods[5]]][[label]]
    change <- last$est-first$est; se <- sqrt(last$var+first$var)
    add(metric='figure2_change',platelet_scenario=ps,chemistry=chem,age_rule=ar,pregnancy=preg,
        alcohol=a,mets=m,period='2015-2018 minus 1999-2002',estimate_pp=100*change,
        ci_lower_pp=100*(change-tq(pdf[[1]]+pdf[[5]])*se),ci_upper_pp=100*(change+tq(pdf[[1]]+pdf[[5]])*se),n=NA_integer_,se_pp=100*se,df=pdf[[1]]+pdf[[5]])
  }
}
res <- if(length(rows)) do.call(rbind,rows) else data.frame()
# Fail CLOSED before writing any primary results when the baseline differs.
base <- res[res$metric=='figure2' & res$platelet_scenario=='none' & res$chemistry=='measured' &
            res$age_rule=='uncapped' & res$pregnancy=='retained',]
if(nrow(base)!=30L) stop('Identity check: baseline did not produce all 30 Figure 2 estimates')
check <- merge(base,reference,by=c('alcohol','mets','period'),all=TRUE)
if(nrow(check)!=30L || anyNA(check$estimate_pp) || anyNA(check$estimate)) stop('Identity check: missing or duplicate matching keys')
diff <- abs(check$estimate_pp-check$estimate)
write.csv(check,file.path(out,'adjusted_identity_check_mec.csv'),row.names=FALSE)
if(any(!is.finite(diff)) || max(diff)>1e-8) {
  stop(sprintf('FAIL: Step 11c does not reproduce Step 09 Figure 2. Max absolute difference = %.12g percentage points. Check actual 09d formula, factor levels, reference population and weights.',max(diff)))
}
write.csv(res,file.path(out,'adjusted_margins_mec.csv'),row.names=FALSE)
write.csv(if(length(issues)) do.call(rbind,issues) else data.frame(error=character()),
          file.path(out,'adjusted_model_issues_mec.csv'),row.names=FALSE)
changes <- res[res$metric=='figure2_change' & res$age_rule=='uncapped' & res$pregnancy=='retained',]
ref <- changes[changes$platelet_scenario=='none',c('chemistry','alcohol','mets','estimate_pp','ci_lower_pp','ci_upper_pp')]
names(ref)[4:6] <- c('raw_change_pp','raw_ci_lower_pp','raw_ci_upper_pp')
comp <- merge(changes,ref,by=c('chemistry','alcohol','mets'),all.x=TRUE)
comp$removed_pp <- comp$raw_change_pp-comp$estimate_pp
comp$share_removed_pct <- ifelse(abs(comp$raw_change_pp)>1e-10,100*comp$removed_pp/comp$raw_change_pp,NA_real_)
# A share of a change that is not clearly different from zero is not interpretable (e.g. >100%).
comp$raw_change_clear <- comp$raw_ci_lower_pp>0 | comp$raw_ci_upper_pp<0
comp$share_removed_pct <- ifelse(comp$raw_change_clear,comp$share_removed_pct,NA_real_)
comp$share_ci_status <- 'Not estimated: covariance-aware paired adjusted-margin variance required'
write.csv(comp,file.path(out,'adjusted_share_removed_mec.csv'),row.names=FALSE)
writeLines(c('Joint period-specific svyglm(high ~ group + age45 + sex + smoking), one model per period and scenario.',
             'Each group standardized to the FULL period sample, using survey weights.',
             'Delta-method model variance conditions on the empirical reference covariate distribution.',
             'Endpoint-change CI combines disjoint period variances; share-removed CI not estimated.',
             'Mandatory exact 30-point identity check against Step 09 passed (tolerance 1e-8 pp).'),
           file.path(out,'11c_methods_notes.txt'))
cat('PASS: all 30 Step 09 baseline estimates match within 1e-8 pp. Wrote adjusted margins to',out,'\n')
