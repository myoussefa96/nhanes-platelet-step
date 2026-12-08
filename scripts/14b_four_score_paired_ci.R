# Step 14b: directly age-standardized, paired JKn comparisons of four scores.
# Run: Rscript scripts/14b_four_score_paired_ci.R
# Requires Step 13 fixed standard and Step 14a score inputs.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=',args,value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
out <- file.path(root,'results','14_four_scores')
d <- read.csv(file.path(out,'adult_score_inputs.csv'),stringsAsFactors=FALSE)
std <- read.csv(file.path(root,'results','13_whole_population','age_standard_used.csv'))
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
# 95% CIs use t on design degrees of freedom (NCHS analytic guidelines): df = PSUs - strata;
# for a change between two independent periods, the two periods' df are added.
design_df <- function(stratum,psu) length(unique(paste(stratum,psu,sep='#')))-length(unique(stratum))
tq <- function(df) qt(0.975,df)
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
ages <- c('20-39','40-59','60-79','80+')
if (!setequal(std$age_band,ages) || abs(sum(std$share)-1)>1e-8) stop('Invalid Step 13 standard')
std <- std$share[match(ages,std$age_band)]
if (!setequal(d$period,periods) || anyDuplicated(d$SEQN)) stop('Invalid Step 14a population')
# Reuse the Step 13 correction scenarios, including age-specific and percentile maps.
r08 <- file.path(root,'results','08_correction_factors')
sc <- read.csv(file.path(r08,'sensitivity_scenarios.csv'))
a <- read.csv(file.path(r08,'age_specific_factors.csv'))
q <- read.csv(file.path(r08,'percentile_factors.csv'))
cy <- read.csv(file.path(r08,'cycle_specific_factors.csv'))
post <- d$year>=2009
fac <- list()
for(i in seq_len(nrow(sc))) fac[[sc$scenario[i]]] <- ifelse(post,sc$platelet_multiplier[i],1)
f <- rep(NA_real_,nrow(d))
for(i in seq_len(nrow(a))) {
  hit <- d$RIDAGEYR>=a$age_min[i] & d$RIDAGEYR<=a$age_max[i]
  if(any(!is.na(f[hit]))) stop('Overlapping age factor ranges')
  f[hit] <- a$platelet_multiplier[i]
}
if(anyNA(f)) stop('Missing age factors')
fac[['adult_age_specific']] <- ifelse(post,f,1)
q <- q[q$age_group=='age20plus',]
q <- q[order(q$observed_platelet_anchor),]
if(nrow(q)<2 || any(diff(q$observed_platelet_anchor)<=0)) stop('Bad percentile anchors')
mapped <- approx(q$observed_platelet_anchor,q$target_platelet_anchor,
                 xout=d$platelets,rule=2)$y
lo <- d$platelets<q$observed_platelet_anchor[1]
hi <- d$platelets>tail(q$observed_platelet_anchor,1)
mapped[lo] <- d$platelets[lo]*q$target_platelet_anchor[1]/q$observed_platelet_anchor[1]
mapped[hi] <- d$platelets[hi]*tail(q$target_platelet_anchor,1)/tail(q$observed_platelet_anchor,1)
fac[['percentile_age20plus']] <- ifelse(post,mapped/d$platelets,1)
cm <- cy$platelet_multiplier[match(d$year,cy$year)]
if(anyNA(cm)) stop('Missing cycle factors')
fac[['child_cycle_specific']] <- ifelse(post,cm,1)
if(!('none' %in% names(fac)) || any(abs(fac[['none']]-1)>1e-12)) stop('Missing identity scenario')
if(any(!vapply(fac,function(v) all(is.finite(v)&v>0),logical(1)))) stop('Invalid factors')
# 2017-18 Roche -> Beckman backward bridge ONLY (CDC BIOPRO_J).
# Albumin LBXSAL is g/dL; GGT LBXSGTSI is U/L.
# Reference cholesterol LBXTC from TCHOL_J: CDC reports no 2017-18
# laboratory method, equipment or site change; no bridge is applied.
bridge <- d$year==2017
scores <- list(); y <- list(); meta <- list(); t <- 0L
for(chem in c('measured','bridged')) {
  ast <- d$ast; alt <- d$alt; alb <- d$albumin; ggt <- d$ggt
  if(chem=='bridged') {
    ast[bridge] <- 1.018*ast[bridge]+3.762
    alt[bridge] <- 1.013*alt[bridge]+2.688
    alb[bridge] <- 1.044*alb[bridge]+0.01128
    ggt[bridge] <- 0.8042*ggt[bridge]+2.363
  }
  for(s in names(fac)) {
    plt <- d$platelets*fac[[s]]
    fib <- d$RIDAGEYR*ast/(plt*sqrt(alt))
    apri <- (ast/40)*100/plt # NHANES platelets already in 10^9/L; AST ULN 40 U/L
    # NAFLD fibrosis score: -1.675 + .037 age + .094 BMI + 1.13 IFG/DM
    # + .99 AST/ALT - .013 platelets - .66 albumin. Diagnosed DM proxy only.
    nfs <- -1.675+0.037*d$RIDAGEYR+0.094*d$bmi+1.13*d$diabetes_proxy+
           0.99*ast/alt-0.013*plt-0.66*alb
    # Forns: 7.811 - 3.131 ln(platelets) + 0.781 ln(GGT)
    # + 3.467 ln(age) - 0.014 cholesterol(mg/dL).
    forns <- 7.811-3.131*log(plt)+0.781*log(ggt)+
             3.467*log(d$RIDAGEYR)-0.014*d$cholesterol
    values <- list(FIB4_high=as.numeric(fib>2.67),FIB4_low=as.numeric(fib<1.3),
      # APRI > t compared exactly as 100*AST > 40*t*platelets: (AST/40)*100/plt can land a
      # floating-point hair above t when APRI equals t exactly (e.g. AST 11, platelets 55).
      APRI_gt1=as.numeric(100*ast>40*plt),APRI_gt05=as.numeric(100*ast>20*plt),
      APRI_gt07=as.numeric(100*ast>28*plt),NFS_gt0676=as.numeric(nfs>0.676),
      Forns_gt69=as.numeric(forns>6.9))
    for(nm in names(values)) {
      key <- paste(nm,chem,s,sep='|||'); y[[key]] <- values[[nm]]
      t <- t+1L; meta[[t]] <- data.frame(key=key,score=nm,chemistry=chem,platelet_scenario=s)
    }
  }
}
meta <- do.call(rbind,meta)
# Reject any nonpositive GGT in Forns before log(); 14a masks these as NA.
# Per-score complete cases held constant across platelet/chemistry scenarios.
# Different scores may have different complete-case domains; report explicitly.
mat <- do.call(cbind,y)
if(any(!is.finite(d$weight)) || any(d$weight<=0)) stop('Invalid weights')
results <- list(); prevalence <- list(); ri <- 0L; pi <- 0L
for(nm in unique(meta$score)) {
  cols <- which(meta$score==nm)
  keep <- apply(is.finite(mat[,cols,drop=FALSE]),1,all)
  dd <- d[keep,]; yy <- mat[keep,cols,drop=FALSE]; mm <- meta[cols,]
  if (!nrow(dd)) stop('No complete cases for ',nm)
  if(any(!is.finite(yy))) stop('Nonfinite score outcome')
  rr <- list()
  for(p in periods) {
    ix <- which(dd$period==p); z <- dd[ix,]; Y <- yy[ix,,drop=FALSE]
    if(!length(ix) || !setequal(z$age_band,ages)) stop('Missing score-age domain: ',nm,' ',p)
    des <- svydesign(ids=~psu,strata=~stratum,weights=~weight,data=z,nest=TRUE)
    rep <- as.svrepdesign(des,type='JKn',mse=TRUE)
    theta <- function(w,data) {
      w <- as.numeric(w); ans <- numeric(ncol(Y))
      for(k in seq_along(ages)) {
        jj <- which(z$age_band==ages[k]); den <- sum(w[jj])
        if(!is.finite(den) || den<=0) stop('Empty replicate age domain: ',nm,' ',p)
        ans <- ans + std[k]*colSums(Y[jj,,drop=FALSE]*w[jj])/den
      }
      names(ans) <- mm$key; 100*ans
    }
    est <- withReplicates(rep,theta,return.replicates=FALSE)
    rr[[p]] <- list(mean=as.numeric(coef(est)),cov=as.matrix(vcov(est)),df=design_df(z$stratum,z$psu))
    for(j in seq_len(nrow(mm))) {
      pi <- pi+1L; prevalence[[pi]] <- data.frame(score=nm,period=p,
        chemistry=mm$chemistry[j],platelet_scenario=mm$platelet_scenario[j],
        prevalence_pp=rr[[p]]$mean[j],n=nrow(z))
    }
  }
  delta <- rr[[periods[5]]]$mean-rr[[periods[1]]]$mean
  V <- rr[[periods[5]]]$cov+rr[[periods[1]]]$cov
  edf <- rr[[periods[5]]]$df+rr[[periods[1]]]$df; tt <- tq(edf)
  for(j in seq_len(nrow(mm))) {
    raw <- which(mm$chemistry==mm$chemistry[j] & mm$platelet_scenario=='none')
    if(length(raw)!=1) stop('Missing baseline')
    aa <- delta[raw]; bb <- delta[j]; red <- aa-bb
    sa <- sqrt(max(0,V[raw,raw])); sb <- sqrt(max(0,V[j,j]))
    sr <- sqrt(max(0,V[raw,raw]+V[j,j]-2*V[raw,j]))
    stable <- abs(aa)>1e-10 && (aa-tt*sa>0 || aa+tt*sa<0)
    share <- sl <- su <- NA_real_
    if(stable) {
      share <- 100*red/aa
      grad <- c(100*bb/aa^2,-100/aa)
      vs <- grad[1]^2*V[raw,raw]+grad[2]^2*V[j,j]+2*grad[1]*grad[2]*V[raw,j]
      ss <- sqrt(max(0,vs)); sl <- share-tt*ss; su <- share+tt*ss
    }
    ri <- ri+1L; results[[ri]] <- data.frame(score=nm,chemistry=mm$chemistry[j],
      platelet_scenario=mm$platelet_scenario[j],n_first=sum(dd$period==periods[1]),
      n_last=sum(dd$period==periods[5]),
      raw_change_pp=aa,raw_ci_lower_pp=aa-tt*sa,raw_ci_upper_pp=aa+tt*sa,
      corrected_change_pp=bb,corrected_ci_lower_pp=bb-tt*sb,
      corrected_ci_upper_pp=bb+tt*sb,removed_pp=red,
      removed_ci_lower_pp=red-tt*sr,removed_ci_upper_pp=red+tt*sr,df=edf,
      share_removed_pct=share,share_ci_lower_pct=sl,share_ci_upper_pct=su,
      ci_method='paired JKn covariance; t(design df)/delta 95%')
  }
  message('Finished ',nm,': n=',nrow(dd))
}
# Step 13 identity: same full MEC adults, age standard, uncorrected FIB-4.
# Check the measured, none endpoint estimate AND CI, not a rounded target.
step13 <- read.csv(file.path(root,'results','13_whole_population',
                             'age_standardized_endpoint_impact.csv'))
ref <- step13[step13$platelet_scenario=='none' & step13$chemistry=='measured',]
res <- do.call(rbind,results)
check <- res[res$score=='FIB4_high' & res$platelet_scenario=='none' &
             res$chemistry=='measured',]
fields <- c('raw_change_pp','raw_ci_lower_pp','raw_ci_upper_pp')
if (nrow(ref)!=1 || nrow(check)!=1 ||
    any(!is.finite(unlist(ref[fields]))) ||
    any(!is.finite(unlist(check[fields]))) ||
    max(abs(as.numeric(ref[1,fields])-as.numeric(check[1,fields])))>1e-8)
  stop('Step 13 FIB4_high measured/none identity FAILED; check cohort, standard and design')
message('PASS: Step 13 FIB4_high endpoint estimate and CI identity (1e-8 pp)')
write.csv(res,file.path(out,'four_score_endpoint_impact.csv'),row.names=FALSE)
write.csv(do.call(rbind,prevalence),file.path(out,'four_score_prevalence.csv'),row.names=FALSE)
message('Wrote ',file.path(out,'four_score_endpoint_impact.csv'))
