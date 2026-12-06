# Step 22: Lee et al. fasting-subsample adjusted predictive margins and paired JKn endpoint changes.
# Run: Rscript scripts/22_lee_fasting_paired_jkn.R
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
infile <- file.path(root,'results/09_reproduce_fib4/participants_analysis_population_fasting.csv')
scfile <- file.path(root,'results/08_correction_factors/sensitivity_scenarios.csv')
outdir <- file.path(root,'results/22_lee_fasting'); dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
if(!file.exists(infile) || !file.exists(scfile)) stop('Run 09c --scenario fasting and Step 08 first')
d <- read.csv(infile,stringsAsFactors=FALSE); sc <- read.csv(scfile)
fac <- sc$platelet_multiplier[sc$scenario=='boundary_86']
if(length(fac)!=1 || !is.finite(fac) || fac<=1) stop('Missing valid boundary_86 multiplier')
d <- d[d$eligible==1,]
need <- c('SEQN','period','year','alcohol','mets','age45','sex','smoking','weight','stratum','psu','fib4','high')
if(length(setdiff(need,names(d)))) stop('Missing fields: ',paste(setdiff(need,names(d)),collapse=', '))
if(!nrow(d) || anyDuplicated(d$SEQN) || anyNA(d[need]) || any(d$weight<=0)) stop('Invalid fasting eligible cohort')
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
groups <- as.vector(outer(c('none','nonheavy','heavy'),c('no','yes'),paste,sep='__'))
d$group <- factor(paste(d$alcohol,d$mets,sep='__'),levels=groups)
d$age45 <- factor(d$age45); d$sex <- factor(d$sex); d$smoking <- factor(d$smoking)
d$corrected <- as.integer(d$fib4/ifelse(d$year>=2009,fac,1)>2.67)
if(any(d$corrected>d$high)) stop('Correction increased FIB-4 prevalence')
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
# Fit both outcomes on exactly the same participants and replicate weights.
fit_period <- function(p) {
  z <- d[d$period==p,]; if(!nrow(z)) stop('Empty period: ',p)
  z$stratum_id <- interaction(z$year,z$stratum,drop=TRUE)
  design <- svydesign(ids=~psu,strata=~stratum_id,weights=~weight,data=z,nest=TRUE)
  rep <- as.svrepdesign(design,type='JKn',mse=TRUE)
  X <- model.matrix(~group+age45+sex+smoking,data=z)
  XP <- lapply(groups,function(g) { nd <- z; nd$group <- factor(g,levels=groups); model.matrix(~group+age45+sex+smoking,data=nd) })
  theta <- function(w,data) {
    w <- as.numeric(w); if(length(w)!=nrow(z) || any(!is.finite(w))) stop('Bad replicate weights')
    out <- numeric(2*length(groups))
    for(j in 1:2) {
      y <- if(j==1) z$high else z$corrected
      # Scale weights for numerical stability; scaling does not change logistic estimates.
      ww <- w/mean(w[w>0]); fit <- suppressWarnings(glm.fit(x=X,y=y,weights=ww,family=binomial()))
      if(!isTRUE(fit$converged) || anyNA(fit$coefficients) || any(!is.finite(fit$coefficients))) stop('Nonestimable replicate logistic fit: ',p)
      for(k in seq_along(groups)) out[(j-1)*length(groups)+k] <- 100*weighted.mean(plogis(drop(XP[[k]]%*%fit$coefficients)),w)
    }
    out
  }
  est <- withReplicates(rep,theta,return.replicates=FALSE)
  list(mu=as.numeric(coef(est)),V=as.matrix(vcov(est)),df=degf(rep),n=nrow(z))
}
fits <- setNames(lapply(periods,fit_period),periods)
rows <- list(); changes <- list()
for(p in periods) {
  f <- fits[[p]]; crit <- qt(.975,f$df)
  for(j in 1:2) for(k in seq_along(groups)) {
    ix <- (j-1)*length(groups)+k; se <- sqrt(max(0,f$V[ix,ix])); parts <- strsplit(groups[k],'__',fixed=TRUE)[[1]]
    rows[[length(rows)+1]] <- data.frame(period=p,alcohol=parts[1],mets=parts[2],scenario=c('none','boundary_86')[j],estimate_pp=f$mu[ix],se_pp=se,ci_lower_pp=f$mu[ix]-crit*se,ci_upper_pp=f$mu[ix]+crit*se,df=f$df,n_period=f$n)
  }
}
a <- fits[[periods[1]]]; b <- fits[[periods[5]]]; crit <- qt(.975,a$df+b$df)
for(j in 1:2) for(k in seq_along(groups)) {
  ix <- (j-1)*length(groups)+k; diff <- b$mu[ix]-a$mu[ix]; se <- sqrt(max(0,a$V[ix,ix]+b$V[ix,ix])); parts <- strsplit(groups[k],'__',fixed=TRUE)[[1]]
  changes[[length(changes)+1]] <- data.frame(alcohol=parts[1],mets=parts[2],scenario=c('none','boundary_86')[j],change_pp=diff,se_pp=se,ci_lower_pp=diff-crit*se,ci_upper_pp=diff+crit*se,df=a$df+b$df)
}
# The raw/corrected change covariance is available from the paired within-period matrices.
for(k in seq_along(groups)) {
  i <- k; j <- length(groups)+k; delta <- (b$mu[i]-a$mu[i])-(b$mu[j]-a$mu[j]); variance <- a$V[i,i]+a$V[j,j]-2*a$V[i,j]+b$V[i,i]+b$V[j,j]-2*b$V[i,j]
  parts <- strsplit(groups[k],'__',fixed=TRUE)[[1]]
  changes[[length(changes)+1]] <- data.frame(alcohol=parts[1],mets=parts[2],scenario='removed_by_correction',change_pp=delta,se_pp=sqrt(max(0,variance)),ci_lower_pp=delta-crit*sqrt(max(0,variance)),ci_upper_pp=delta+crit*sqrt(max(0,variance)),df=a$df+b$df)
}
# Share of the uncorrected endpoint change removed by the platelet correction.
# Delta method uses the paired JKn covariance between the two changes.
# Undefined when the uncorrected change CI includes zero (Step 12b convention).
shares <- list()
for(k in seq_along(groups)) {
  ir <- k; ic <- length(groups)+k
  raw <- b$mu[ir]-a$mu[ir]
  corrected <- b$mu[ic]-a$mu[ic]
  vraw <- a$V[ir,ir]+b$V[ir,ir]
  vcorr <- a$V[ic,ic]+b$V[ic,ic]
  covar <- a$V[ir,ic]+b$V[ir,ic]
  raw_lo <- raw-crit*sqrt(max(0,vraw))
  raw_hi <- raw+crit*sqrt(max(0,vraw))
  valid <- is.finite(raw) && abs(raw)>1e-10 &&
    is.finite(raw_lo) && is.finite(raw_hi) && (raw_lo>0 || raw_hi<0)
  share <- lo <- hi <- NA_real_
  if(valid) {
    share <- 100*(raw-corrected)/raw
    grad <- c(100*corrected/raw^2,-100/raw)
    varshare <- grad[1]^2*vraw+grad[2]^2*vcorr+2*grad[1]*grad[2]*covar
    se <- sqrt(max(0,varshare))
    lo <- share-crit*se; hi <- share+crit*se
  }
  parts <- strsplit(groups[k],'__',fixed=TRUE)[[1]]
  display <- if(valid) sprintf('%.0f%% (%.0f to %.0f)',share,lo,hi) else '\u2014'
  shares[[length(shares)+1]] <- data.frame(
    alcohol=parts[1],mets=parts[2],raw_change_pp=raw,
    raw_ci_lower_pp=raw_lo,raw_ci_upper_pp=raw_hi,
    corrected_change_pp=corrected,share_removed_pct=share,
    share_removed_ci_lower_pct=lo,share_removed_ci_upper_pct=hi,
    share_removed_display=display,df=a$df+b$df,
    ci_method='paired JKn covariance; t/delta 95%',stringsAsFactors=FALSE)
}
write.csv(do.call(rbind,shares),file.path(outdir,'fasting_share_removed.csv'),row.names=FALSE,na='')
write.csv(do.call(rbind,rows),file.path(outdir,'fasting_adjusted_margins.csv'),row.names=FALSE)
write.csv(do.call(rbind,changes),file.path(outdir,'fasting_endpoint_changes.csv'),row.names=FALSE)
message('Wrote Step 22 results. Check against paper targets: none/yes 1.37 (-0.20,2.95); nonheavy/yes 1.18 (0.01,2.35). Do not assume a match.')