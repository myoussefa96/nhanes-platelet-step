# Step 12b: paired JKn replicate-weight CIs for adjusted endpoint attenuation.
# Run: Rscript scripts/12b_adjusted_replicate_ci_diagnostic.R
# Requires survey package and Step 11c's validated adjusted_margins_mec.csv.
# Uses the SAME replicate weights for every platelet/chemistry scenario, so
# cross-scenario covariance is retained. Only the two endpoint periods are fit.
cli <- commandArgs(trailingOnly=TRUE)
age_rule <- if (length(cli)) cli[1] else 'uncapped'
if (!age_rule %in% c('uncapped', 'cap80')) stop('age_rule must be uncapped or cap80')
suppressPackageStartupMessages(library(survey))
args <- commandArgs(trailingOnly=FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
in_dir <- file.path(root, 'results', '11_fib4_sensitivity')
out_dir <- file.path(root, 'results', '12_fib4_impact')
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)
# 95% CIs use t on design degrees of freedom (NCHS analytic guidelines): df = PSUs - strata;
# for a change between two independent periods, the two periods' df are added.
design_df <- function(stratum,psu) length(unique(paste(stratum,psu,sep='#')))-length(unique(stratum))
tq <- function(df) qt(0.975,df)

source_csv <- file.path(in_dir, 'participants_scenarios_mec.csv')
if (!file.exists(source_csv)) stop('Missing Step 11a scenario participants')
identity <- read.csv(file.path(in_dir, 'adjusted_identity_check_mec.csv'))
if (nrow(identity)!=30 || max(abs(identity$estimate_pp-identity$estimate))>1e-8)
  stop('Step 11c 30-point identity check has not passed')

message('Reading scenario records (may require substantial RAM)...')
d <- read.csv(source_csv, stringsAsFactors=FALSE)
d <- d[d$age_rule==age_rule & d$period %in% c('1999-2002','2015-2018'), ]
if (anyDuplicated(d[c('period','SEQN','platelet_scenario','chemistry')]))
  stop('Duplicate participant/scenario rows')
scenario <- unique(d[c('platelet_scenario','chemistry')])
scenario <- scenario[order(scenario$chemistry,scenario$platelet_scenario),]
scenario$key <- paste(scenario$platelet_scenario,scenario$chemistry,sep='|||')
if (!all(c('none|||measured','none|||bridged') %in% scenario$key))
  stop('Missing baseline scenarios')
alcohols <- c('none','nonheavy','heavy'); mets <- c('no','yes')
groups <- as.vector(outer(alcohols,mets,paste,sep='__'))
labels <- as.vector(outer(scenario$key,groups,paste,sep='@@'))

fit_one_period <- function(p) {
  x <- d[d$period==p,]
  # Build base covariates in a deterministic participant order.
  base <- x[x$platelet_scenario=='none' & x$chemistry=='measured',]
  base <- base[order(base$SEQN),]
  if (!nrow(base) || anyDuplicated(base$SEQN)) stop('Invalid baseline IDs: ',p)
  base$group <- factor(paste(base$alcohol,base$mets,sep='__'),levels=groups)
  base$age45 <- factor(base$age45)
  base$sex <- factor(base$sex)
  base$smoking <- factor(base$smoking)
  X <- model.matrix(~group+age45+sex+smoking,data=base)
  XP <- lapply(groups,function(g) {
    nd <- base; nd$group <- factor(g,levels=groups)
    model.matrix(~group+age45+sex+smoking,data=nd)
  })
  Y <- matrix(NA_integer_,nrow=nrow(base),ncol=nrow(scenario))
  for(j in seq_len(nrow(scenario))) {
    z <- x[x$platelet_scenario==scenario$platelet_scenario[j] &
           x$chemistry==scenario$chemistry[j],c('SEQN','high')]
    if (anyDuplicated(z$SEQN) || nrow(z)!=nrow(base)) stop('Scenario cohort drift: ',p)
    idx <- match(base$SEQN,z$SEQN)
    if (anyNA(idx)) stop('Scenario missing participant: ',p)
    Y[,j] <- as.integer(z$high[idx])
  }
  # Period-specific survey design; stratified jackknife replicate weights.
  design <- svydesign(ids=~psu,strata=~stratum,weights=~weight,data=base,nest=TRUE)
  pdf <- design_df(base$stratum,base$psu)
  repdesign <- as.svrepdesign(design,type='JKn',mse=TRUE)
  call_index <- 0L
  theta <- function(w,data) {
    call_index <<- call_index + 1L
    if (length(w)!=nrow(X) || any(!is.finite(w))) stop('Invalid replicate weights')
    w <- as.numeric(w)
    out <- numeric(length(labels)); names(out) <- labels
    for(j in seq_len(ncol(Y))) {
      # Rescale weights to mean 1 for fitting (as svyglm does). With raw NHANES weights
      # (thousands), binomial()'s starting values (w*y+0.5)/(w+1) sit almost exactly on 0/1,
      # and IRLS fails or 'converges' to nonsense. Coefficients do not depend on weight scale.
      fit <- suppressWarnings(glm.fit(x=X,y=Y[,j],weights=w/mean(w),family=binomial()))
      if (!isTRUE(fit$converged) || anyNA(fit$coefficients) ||
          any(!is.finite(fit$coefficients))) {
        active <- w > 0 & is.finite(w)
        group_counts <- tapply(active,base$group,sum)
        failcols <- names(fit$coefficients)[!is.finite(fit$coefficients)]
        diag <- data.frame(period=p,call_index=call_index,
          platelet_scenario=scenario$platelet_scenario[j],
          chemistry=scenario$chemistry[j],
          converged=isTRUE(fit$converged),rank=fit$rank,
          n_columns=ncol(X),n_active=sum(active),
          nonfinite_coefficients=paste(failcols,collapse=';'),
          active_group_counts=paste(names(group_counts),group_counts,sep=':',collapse=';'))
        diagnostic_path <- file.path(out_dir,'12b_failed_replicate_diagnostic.csv')
        write.csv(diag,diagnostic_path,row.names=FALSE)
        stop('Non-estimable fit: period=',p,' call=',call_index,
             ' scenario=',scenario$key[j],
             ' rank=',fit$rank,'/',ncol(X),
             '; diagnostics written to ',diagnostic_path)
      }
      for(k in seq_along(groups)) {
        pred <- plogis(drop(XP[[k]] %*% fit$coefficients))
        out[(j-1)*length(groups)+k] <- 100*weighted.mean(pred,w)
      }
    }
    out
  }
  # withReplicates evaluates the joint vector on all jackknife replicates,
  # returning its FULL covariance matrix, including scenario covariance.
  est <- withReplicates(repdesign,theta,return.replicates=FALSE)
  list(mean=as.numeric(coef(est)), cov=as.matrix(vcov(est)), df=pdf)
}
message('Fitting 1999-2002 JKn replicate models...')
first <- fit_one_period('1999-2002')
message('Fitting 2015-2018 JKn replicate models...')
last <- fit_one_period('2015-2018')
change <- last$mean-first$mean
V <- last$cov+first$cov  # independent disjoint NHANES survey periods
edf <- first$df+last$df; tt <- tq(edf)
if (length(change)!=length(labels) || !all(dim(V)==length(labels)))
  stop('Replicate covariance dimension mismatch')

# Verify central estimates against Step 11c before writing any CI.
margins <- read.csv(file.path(in_dir,'adjusted_margins_mec.csv'))
changes <- margins[margins$metric=='figure2_change' & margins$age_rule==age_rule &
                   margins$pregnancy=='retained',]
output <- list(); n <- 0L
for(j in seq_len(nrow(scenario))) for(k in seq_along(groups)) {
  name <- scenario$key[j]; raw <- paste('none',scenario$chemistry[j],sep='|||')
  raw_j <- match(raw,scenario$key)
  ix <- (j-1)*length(groups)+k
  ir <- (raw_j-1)*length(groups)+k
  alcohol <- strsplit(groups[k],'__',fixed=TRUE)[[1]][1]
  mets <- strsplit(groups[k],'__',fixed=TRUE)[[1]][2]
  ref <- changes[changes$platelet_scenario==scenario$platelet_scenario[j] &
                 changes$chemistry==scenario$chemistry[j] &
                 changes$alcohol==alcohol & changes$mets==mets,]
  if (nrow(ref)!=1 || abs(change[ix]-ref$estimate_pp)>1e-5)
    stop('Replicate point estimate differs from Step 11c: ',name,' ',groups[k],
         ' difference=',if(nrow(ref)) change[ix]-ref$estimate_pp else NA)
  a <- change[ir]; b <- change[ix]; removed <- a-b
  vremoved <- V[ir,ir]+V[ix,ix]-2*V[ir,ix]
  se_removed <- sqrt(max(0,vremoved))
  # Ratio CI via delta method applied to the JKn *joint covariance*.
  # Suppress the ratio if the Step 11c uncorrected 95% CI includes zero.
  baseline <- changes[changes$platelet_scenario=='none' &
                      changes$chemistry==scenario$chemistry[j] &
                      changes$alcohol==alcohol & changes$mets==mets,]
  valid <- nrow(baseline)==1 &&
           (baseline$ci_lower_pp>0 || baseline$ci_upper_pp<0) && abs(a)>1e-10
  share <- share_lo <- share_hi <- NA_real_
  if (valid) {
    share <- 100*(a-b)/a
    grad <- c(100*b/a^2,-100/a)
    vr <- grad[1]^2*V[ir,ir]+grad[2]^2*V[ix,ix]+2*grad[1]*grad[2]*V[ir,ix]
    sr <- sqrt(max(0,vr))
    share_lo <- share-tt*sr; share_hi <- share+tt*sr
  }
  n <- n+1L
  output[[n]] <- data.frame(platelet_scenario=scenario$platelet_scenario[j],
    chemistry=scenario$chemistry[j],alcohol=alcohol,mets=mets,
    removed_pp=removed,removed_ci_lower_pp=removed-tt*se_removed,
    removed_ci_upper_pp=removed+tt*se_removed,
    raw_change_pp=a,raw_ci_lower_pp=a-tt*sqrt(max(0,V[ir,ir])),raw_ci_upper_pp=a+tt*sqrt(max(0,V[ir,ir])),
    corrected_change_pp=b,corrected_ci_lower_pp=b-tt*sqrt(max(0,V[ix,ix])),corrected_ci_upper_pp=b+tt*sqrt(max(0,V[ix,ix])),
    df=edf,
    share_removed_pct=share,share_removed_ci_lower_pct=share_lo,
    share_removed_ci_upper_pct=share_hi,ci_method='paired JKn covariance; t(design df)/delta 95%')
}
ans <- do.call(rbind,output)
ans$age_rule <- age_rule
output_name <- if (age_rule == 'uncapped') 'adjusted_paired_replicate_ci.csv' else 'adjusted_paired_replicate_ci_cap80.csv'
write.csv(ans,file.path(out_dir,output_name),row.names=FALSE)
message('Wrote paired adjusted JKn confidence intervals: ',nrow(ans),' rows')
