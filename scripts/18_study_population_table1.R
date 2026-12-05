#!/usr/bin/env Rscript
# Step 18: Table 1 for OUR platelet-discontinuity study, NHANES 1999-2018.
# Run: Rscript scripts/18_study_population_table1.R
# Input: Step 14a adult_score_inputs.csv (adult MEC sample with valid baseline
# AST, ALT, and platelet measurements; NOT the Step 17 alcohol cohort).
# Outputs: results/18_study_population_table1/*.csv and methods.txt
suppressPackageStartupMessages(library(survey))
args <- grep('^--file=', commandArgs(FALSE), value=TRUE)
if (!length(args)) stop('Run with Rscript scripts/18_study_population_table1.R')
root <- dirname(dirname(normalizePath(sub('^--file=', '', args[1]))))
src <- file.path(root, 'results/14_four_scores/adult_score_inputs.csv')
out <- file.path(root, 'results/18_study_population_table1')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
if (!file.exists(src)) stop('Missing Step 14a input: ', src, '\nRun uv run scripts/14a_prepare_four_scores.py first.')
d <- read.csv(src, stringsAsFactors=FALSE, check.names=FALSE)
required <- c('SEQN','year','RIDAGEYR','RIAGENDR','platelets','ast','alt',
              'weight','stratum','psu')
missing <- setdiff(required,names(d))
if (length(missing)) stop('Missing required fields: ', paste(missing,collapse=', '))
if (anyDuplicated(d$SEQN)) stop('Duplicate SEQN: inspect upstream merge')
expected <- seq(1999,2017,2)
if (!setequal(unique(d$year),expected)) stop('Expected all ten NHANES 1999-2018 cycles')
# Step 14a uses the Step 09c adult MEC score-input cohort, with no alcohol,
# hepatitis, diabetes, or complete-case requirement for NFS/Forns.
d <- subset(d, RIDAGEYR >= 20 & is.finite(RIDAGEYR) &
              is.finite(platelets) & platelets > 0 &
              is.finite(ast) & ast >= 0 & is.finite(alt) & alt > 0 &
              is.finite(weight) & weight > 0 &
              !is.na(stratum) & !is.na(psu))
if (!nrow(d)) stop('Empty analytic population')
# Columns: the five four-year analysis periods of Steps 11-13 (as Lee et al.).
d$era <- factor(d$period,levels=c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018'))
if (anyNA(d$era)) stop('Unexpected period values')
# Step 09c defines weight = WTMEC4YR (1999-2002) or WTMEC2YR/2
# (2003 onward). Dividing by 5 pools the ten 2-year cycles into 20 years:
# WTMEC4YR/5 for 1999-2002 and WTMEC2YR/10 for 2003-2018.
# Constant scaling does not change means/quantiles but documents pooled weights.
d$pooled_weight <- d$weight/5
# Strata/PSU identifiers must be cycle-specific across the pooled survey.
d$survey_stratum <- interaction(d$year,d$stratum,drop=TRUE)
d$survey_psu <- interaction(d$survey_stratum,d$psu,drop=TRUE)
d$female <- ifelse(d$RIAGENDR %in% c(1,2),as.numeric(d$RIAGENDR==2),NA_real_)
d$fib4 <- d$RIDAGEYR*d$ast/(d$platelets*sqrt(d$alt))
d$high_fib4_267 <- as.numeric(d$fib4 > 2.67)
d$apri <- (d$ast/40)*100/d$platelets  # AST ULN=40 U/L, as in Step 14b
# NFS uses Step 14's explicitly labeled diagnosed-diabetes proxy.
if (all(c('bmi','albumin','diabetes_proxy') %in% names(d))) {
  d$nfs_proxy <- -1.675+0.037*d$RIDAGEYR+0.094*d$bmi+
    1.13*d$diabetes_proxy+0.99*d$ast/d$alt-
    0.013*d$platelets-0.66*d$albumin
}
if (all(c('ggt','cholesterol') %in% names(d))) {
  d$forns <- 7.811-3.131*log(d$platelets)+0.781*log(ifelse(d$ggt>0,d$ggt,NA_real_))+
    3.467*log(d$RIDAGEYR)-0.014*d$cholesterol
}
# Report race categories only when original RIDRETH1 is available; no
# unverified cross-cycle category harmonization is attempted.
if ('RIDRETH1' %in% names(d)) {
  for (code in 1:5) d[[paste0('race_',code)]] <- ifelse(d$RIDRETH1 %in% 1:5,
                                                          as.numeric(d$RIDRETH1==code),NA_real_)
}
# Self-reported diagnosed diabetes, NOT biochemical diabetes.
if ('diabetes' %in% names(d)) {
  d$diagnosed_diabetes <- ifelse(d$diabetes %in% c(1,2,3),as.numeric(d$diabetes==1),NA_real_)
}
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
design <- svydesign(ids=~survey_psu,strata=~survey_stratum,weights=~pooled_weight,
                    data=d,nest=TRUE)
# Estimate within each domain using the full survey design.
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018','Overall')
get_design <- function(p) if (p=='Overall') design else subset(design,era==p)
metrics <- list(
  list(label='Age, years',field='RIDAGEYR',kind='mean'),
  list(label='Female, %',field='female',kind='percent'),
  list(label='BMI, kg/m2',field='bmi',kind='mean'),
  list(label='Diagnosed diabetes, %',field='diagnosed_diabetes',kind='percent'),
  list(label='High FIB-4 (>2.67), %',field='high_fib4_267',kind='percent'),
  list(label='AST, U/L',field='ast',kind='quantile'),
  list(label='ALT, U/L',field='alt',kind='quantile'),
  list(label='Platelets, 10^9/L',field='platelets',kind='quantile'),
  list(label='FIB-4 (uncorrected)',field='fib4',kind='quantile'),
  list(label='APRI (uncorrected)',field='apri',kind='quantile'),
  list(label='NFS (diabetes proxy; uncorrected)',field='nfs_proxy',kind='quantile'),
  list(label='Forns index (uncorrected)',field='forns',kind='quantile')
)
if ('RIDRETH1' %in% names(d)) {
  labels <- c('Mexican American','Other Hispanic','Non-Hispanic White',
              'Non-Hispanic Black','Other race/multiracial')
  extra <- lapply(1:5,function(k) list(label=paste0('Race/ethnicity: ',labels[k],', %'),
                                      field=paste0('race_',k),kind='percent'))
  metrics <- append(metrics,extra,after=2)
}
result <- list(); availability <- list(); k <- 0L; a <- 0L
for (p in periods) {
  des <- get_design(p)
  dd <- des$variables
  k <- k+1L
  result[[k]] <- data.frame(characteristic='Participants, n (unweighted)',
                             period=p,n_available=nrow(dd),estimate=nrow(dd),
                             se=NA_real_,q25=NA_real_,q75=NA_real_,display=format(nrow(dd),big.mark=','))
  # pooled_weight = Step 09c weight / 5 is normalized over all 10 cycles.
  # Each four-year period (two cycles) needs the Step 09c weight itself, so rescale its weight sum by 5.
  # This affects population totals only, not the survey-weighted estimates.
  pop_factor <- if (p == 'Overall') 1 else 5
  pop_millions <- sum(weights(des),na.rm=TRUE) * pop_factor / 1e6
  k <- k+1L
  result[[k]] <- data.frame(characteristic='Weighted population (millions)',period=p,
                           n_available=nrow(dd),estimate=pop_millions,
                           se=NA_real_,q25=NA_real_,q75=NA_real_,
                           display=sprintf('%.1f',pop_millions))
  for (m in metrics) {
    field <- m$field
    if (!field %in% names(dd)) {
      k <- k+1L
      result[[k]] <- data.frame(characteristic=m$label,period=p,n_available=0,
                               estimate=NA_real_,se=NA_real_,q25=NA_real_,q75=NA_real_,
                               display='Not available')
      next
    }
    v <- suppressWarnings(as.numeric(dd[[field]]))
    good <- is.finite(v)
    n <- sum(good)
    a <- a+1L
    availability[[a]] <- data.frame(period=p,characteristic=m$label,
                                    n_population=nrow(dd),n_available=n,
                                    n_missing=nrow(dd)-n)
    estimate <- se <- q25 <- q75 <- NA_real_
    display <- 'Not estimable'
    if (n>0) {
      subdes <- des[good, ]
      f <- as.formula(paste0('~',field))
      if (m$kind %in% c('mean','percent')) {
        fit <- tryCatch(svymean(f,subdes,na.rm=TRUE),error=function(e) NULL)
        if (!is.null(fit)) {
          estimate <- unname(coef(fit)[1])
          if (m$kind=='percent') {
            se <- 100*unname(SE(fit)[1])
            estimate <- 100*estimate
            display <- sprintf('%.1f%%',estimate)
          } else {
            variance_fit <- tryCatch(svyvar(f,subdes,na.rm=TRUE),
                                     error=function(e) NULL)
            sd_value <- if (is.null(variance_fit)) NA_real_ else
              sqrt(as.numeric(coef(variance_fit)[1]))
            se <- unname(SE(fit)[1])  # Retained in audit output, not Table 1.
            display <- if (is.finite(sd_value))
              sprintf('%.1f (%.1f)',estimate,sd_value) else 'Not estimable'
          }
        }
      } else {
        fit <- tryCatch(svyquantile(f,subdes,quantiles=c(.25,.5,.75),
                                    ci=FALSE,na.rm=TRUE),error=function(e) NULL)
        if (!is.null(fit)) {
          vals <- as.numeric(coef(fit))
          if (length(vals)==3 && all(is.finite(vals))) {
            q25<-vals[1];estimate<-vals[2];q75<-vals[3]
            digits <- if (field %in% c('fib4','apri','nfs_proxy','forns')) 2L else 1L
            fmt <- paste0('%.',digits,'f (%.',digits,'f to %.',digits,'f)')
            display <- sprintf(fmt,estimate,q25,q75)
          }
        }
      }
    }
    k <- k+1L
    result[[k]] <- data.frame(characteristic=m$label,period=p,n_available=n,
                             estimate=estimate,se=se,q25=q25,q75=q75,display=display)
  }
}
long <- do.call(rbind,result)
wide <- reshape(long[,c('characteristic','period','display')],idvar='characteristic',
                timevar='period',direction='wide')
ordered <- unique(long$characteristic)
wide <- wide[match(ordered,wide$characteristic),]
names(wide) <- sub('^display\\.','',names(wide))
write.csv(long,file.path(out,'table1_long.csv'),row.names=FALSE,na='')
write.csv(wide,file.path(out,'table1_wide.csv'),row.names=FALSE,na='')
if (length(availability)) write.csv(do.call(rbind,availability),
                                    file.path(out,'variable_availability.csv'),row.names=FALSE)
flow <- aggregate(SEQN~year+era,data=d,FUN=length)
names(flow)[3] <- 'n_analytic'
write.csv(flow,file.path(out,'analytic_counts_by_cycle.csv'),row.names=FALSE)
notes <- c(
  'Step 18 - NHANES platelet-discontinuity study Table 1 (1999-2018).',
  paste('Source:',src),
  'Population: adults age >=20, examined in MEC, valid positive platelets and ALT, nonnegative AST, and usable survey design/weight; as retained by Step 14a.',
  'Not the Gopalkrishnan alcohol/hepatitis-restricted population.',
  'Period columns: 1999-2002, 2003-2006, 2007-2010, 2011-2014, 2015-2018 (the Step 11-13 analysis periods) and Overall (10 cycles).',
  'Weights: Step 09c weight / 5; equivalent to WTMEC4YR/5 in 1999-2002 and WTMEC2YR/10 in 2003-2018.',
  'Survey design: cycle-specific strata and PSU; Taylor linearization for estimation precision (not shown as SD).',
  'Table cells: n unweighted; means survey-weighted mean (weighted SD from sqrt(svyvar)); percentages survey-weighted %; medians survey-weighted median (IQR).',
  'High FIB-4 outcome is FIB-4 >2.67 at all ages (not the age-dependent Gopalkrishnan cutoff).',
  'Diagnosed diabetes: code 1=yes; codes 2=no and 3=borderline are counted as no; other codes missing.',
  'Weighted population (millions): each four-year period uses the Step 09c weight; Overall (ten cycles) uses Step 09c weight / 5. The common design weights remain / 5 for all other estimates.',
  'Continuous-score medians are from measured, uncorrected laboratory values.',
  'APRI uses AST upper limit of normal 40 U/L.',
  'NFS uses the existing diabetes_proxy from Step 14a, which may have a different borderline coding from the descriptive diagnosed-diabetes row.',
  'Race/ethnicity only shown if original RIDRETH1 is present; categories are historical RIDRETH1 codes.',
  'Variable availability is recorded separately; per-variable available-case estimates do not share identical denominators.',
  'The 2007-2010 period combines a pre-step (2007-08) and a post-step (2009-10) cycle.',
  'This is a descriptive table; differences between periods do not identify a discontinuity at the 2009 boundary.',
  paste('R version:',R.version.string),
  paste('survey version:',as.character(packageVersion('survey')))
)
writeLines(notes,file.path(out,'table1_methods.txt'))
cat('Wrote Step 18 outputs to ',out,'\n',sep='')
print(wide,row.names=FALSE)