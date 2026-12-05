#!/usr/bin/env Rscript
# Step 19: independent platelet-discontinuity corroboration, NHANES 1999-2018.
# Run: Rscript scripts/19_platelet_discontinuity_extras.R
# Requires: haven, survey. Raw DEMO and CBC XPT files from Steps 07/15.
# Analyses: P4 pooled survey-weighted eras; P7 age bands; P11 CBC controls;
# P14 historical adjacent-cycle changes. All estimates are descriptive.
suppressPackageStartupMessages({library(haven); library(survey)})
a <- grep('^--file=', commandArgs(FALSE), value=TRUE)
if (!length(a)) stop('Run with Rscript scripts/19_platelet_discontinuity_extras.R')
root <- dirname(dirname(normalizePath(sub('^--file=', '', a[1]))))
raw <- file.path(root, 'nhanes_data', 'raw')
out <- file.path(root, 'results', '19_platelet_extras')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
years <- seq(1999L, 2017L, by=2L)
demos <- c('DEMO',paste0('DEMO_',LETTERS[2:10]))
cbcs <- c('LAB25','L25_B','L25_C',paste0('CBC_',LETTERS[4:10]))
markers <- c(Platelets='LBXPLTSI', MPV='LBXMPSI', WBC='LBXWBCSI',
             RBC='LBXRBCSI', Hemoglobin='LBXHGB', Hematocrit='LBXHCT',
             MCV='LBXMCVSI', MCH='LBXMCHSI', MCHC='LBXMC', RDW='LBXRDW')
read_xpt <- function(y,n) {
  p <- file.path(raw,as.character(y),paste0(n,'.xpt'))
  if (!file.exists(p)) stop('Missing file: ',p)
  d <- as.data.frame(haven::read_xpt(p))
  names(d) <- toupper(names(d)); d
}
rows <- vector('list',length(years)); audit <- list()
for (i in seq_along(years)) {
  y <- years[i]; demo <- read_xpt(y,demos[i]); cbc <- read_xpt(y,cbcs[i])
  if (anyDuplicated(demo$SEQN) || anyDuplicated(cbc$SEQN)) stop('Duplicate SEQN in ',y)
  need <- c('SEQN','RIDAGEYR','RIAGENDR','RIDSTATR','WTMEC2YR','SDMVSTRA','SDMVPSU')
  if (y %in% c(1999L,2001L)) need <- c(need,'WTMEC4YR')
  if (!all(need %in% names(demo))) stop('Missing DEMO fields in ',y)
  present <- intersect(unname(markers),names(cbc))
  x <- merge(demo[,need],cbc[,c('SEQN',present),drop=FALSE],by='SEQN',all.x=TRUE)
  if (!'WTMEC4YR' %in% names(x)) x$WTMEC4YR <- NA_real_
  for (m in setdiff(unname(markers),names(x))) x[[m]] <- NA_real_
  for (m in names(markers)) audit[[length(audit)+1L]] <- data.frame(
    year=y,marker=m,variable=unname(markers[m]),available=unname(markers[m]) %in% present,
    n_nonmissing=sum(is.finite(x[[unname(markers[m])]])))
  x$year <- y; rows[[i]] <- x
}
d <- do.call(rbind,rows)
d$pooled_weight <- ifelse(d$year<=2001, d$WTMEC4YR*2/10, d$WTMEC2YR/10)
d <- subset(d,RIDSTATR==2 & is.finite(pooled_weight) & pooled_weight>1e-70 &
              is.finite(WTMEC2YR) & WTMEC2YR>1e-70 &
              is.finite(SDMVSTRA) & is.finite(SDMVPSU) &
              is.finite(RIDAGEYR) & RIAGENDR %in% c(1,2) & RIDAGEYR>=6)
if (!nrow(d) || !setequal(unique(d$year),years)) stop('Missing age 6+ observations in some cycles')
d$group <- ifelse(d$RIDAGEYR>=20,'adults','children')
d$female <- as.integer(d$RIAGENDR==2)
d$post <- as.integer(d$year>=2009)
d$era <- ifelse(d$post==1,'2009-2018','1999-2008')
d$age_band <- cut(d$RIDAGEYR,breaks=c(6,20,40,60,80,Inf),right=FALSE,
                  labels=c('6-19','20-39','40-59','60-79','80+'))
d$stratum19 <- interaction(d$year,d$SDMVSTRA,drop=TRUE)
d$psu19 <- interaction(d$stratum19,d$SDMVPSU,drop=TRUE)
# NCHS four-year MEC weight applies to BOTH 1999-2000 and 2001-2002.
# P4 pooled weights normalize ten two-year cycles; adjacent steps use WTMEC2YR.
options(survey.lonely.psu='adjust',survey.adjust.domain.lonely=TRUE)
design <- survey::svydesign(ids=~psu19,strata=~stratum19,weights=~pooled_weight,
                            data=d,nest=TRUE)
design_cycle <- survey::svydesign(ids=~psu19,strata=~stratum19,weights=~WTMEC2YR,
                                  data=d,nest=TRUE)
if (survey::degf(design)<=0) stop('No survey design degrees of freedom')
ci_df <- function(des) {
  df <- survey::degf(des)
  if (!is.finite(df) || df<=0) stop('No degrees of freedom in subset design')
  df
}
write.csv(do.call(rbind,audit),file.path(out,'input_variable_audit.csv'),row.names=FALSE)
write.csv(as.data.frame(table(d$year)),file.path(out,'age6plus_mec_counts_by_cycle.csv'),row.names=FALSE)

# Survey-weighted arithmetic means; domain subsetting preserves design structure.
mean_ci <- function(des,variable) {
  z <- survey::svymean(as.formula(paste0('~',variable)),des,na.rm=TRUE)
  est <- unname(coef(z)[1]); se <- unname(SE(z)[1]);
  c(mean=est,se=se,lower=est-qt(.975,ci_df(des))*se,upper=est+qt(.975,ci_df(des))*se)
}
# Log-link regression reports a geometric mean contrast, not an arithmetic
# ratio. Full design and complete-case domain retained by subset().
log_step <- function(des,variable,adjust=TRUE,term='post',include_age=TRUE) {
  des <- des[is.finite(des$variables[[variable]]) & des$variables[[variable]]>0, ]
  form <- as.formula(paste0('log(',variable,') ~ ',term,
                            if (adjust) paste0(if (include_age) ' + RIDAGEYR' else '', ' + female') else ''))
  fit <- survey::svyglm(form,design=des,family=gaussian())
  b <- unname(coef(fit)[term]); se <- sqrt(unname(vcov(fit)[term,term]))
  if (!is.finite(b) || !is.finite(se)) stop('Non-finite model coefficient: ',variable)
  df <- ci_df(des)
  crit <- qt(.975,df)
  c(log_ratio=b,se=se,change_pct=100*expm1(b),
    lower_pct=100*expm1(b-crit*se),upper_pct=100*expm1(b+crit*se),
    p_value=2*pt(-abs(b/se),df=df),n=nrow(des$variables),design_df=df)
}

# P4: pooled era comparisons, separately for adults and children.
platelet <- 'LBXPLTSI'
p4means <- list(); p4models <- list(); p4arithmetic <- list()
for (g in c('adults','children')) {
  dg <- subset(design,group==g)
  mm <- do.call(rbind,lapply(c('1999-2008','2009-2018'),function(era) {
    des <- dg[dg$variables$era==era & is.finite(dg$variables$LBXPLTSI) & dg$variables$LBXPLTSI>0, ]
    z <- mean_ci(des,platelet)
    data.frame(group=g,era=era,n=nrow(des$variables),t(z),row.names=NULL)
  }))
  p4means[[g]] <- mm
  p4arithmetic[[g]] <- data.frame(group=g,
    arithmetic_mean_pct_change=100*(mm$mean[2]/mm$mean[1]-1),
    note='Ratio of pooled survey-weighted arithmetic era means')
  for (adj in c(FALSE,TRUE)) {
    x <- log_step(dg,platelet,adjust=adj)
    p4models[[length(p4models)+1L]] <- data.frame(group=g,
      model=if(adj) 'age_sex_adjusted' else 'unadjusted',t(x),row.names=NULL)
  }
}
write.csv(do.call(rbind,p4means),file.path(out,'P4_weighted_platelet_era_means.csv'),row.names=FALSE)
write.csv(do.call(rbind,p4arithmetic),file.path(out,'P4_arithmetic_change.csv'),row.names=FALSE)
write.csv(do.call(rbind,p4models),file.path(out,'P4_geometric_era_contrasts.csv'),row.names=FALSE)

# P7: 2007-to-2009 age-specific changes with original cycle MEC weights.
p7means <- list(); p7steps <- list()
for (band in levels(d$age_band)) {
  sub <- subset(design_cycle,age_band==band)
  for (era in c('1999-2008','2009-2018')) {
    subera <- sub[sub$variables$era==era & is.finite(sub$variables$LBXPLTSI) & sub$variables$LBXPLTSI>0, ]
    z <- mean_ci(subera,platelet)
    p7means[[length(p7means)+1L]] <- data.frame(age_band=band,era=era,
      n=nrow(subera$variables),t(z),row.names=NULL)
  }
  boundary <- subset(sub,year %in% c(2007,2009))
  boundary$variables$later <- as.integer(boundary$variables$year==2009)
  x <- log_step(boundary,platelet,adjust=TRUE,term='later',include_age=(band!='80+'))
  valid <- is.finite(boundary$variables$LBXPLTSI) & boundary$variables$LBXPLTSI>0
  p7steps[[length(p7steps)+1L]] <- data.frame(age_band=band,
    n_2007=sum(valid & boundary$variables$later==0),
    n_2009=sum(valid & boundary$variables$later==1),
    t(x),row.names=NULL)
}
write.csv(do.call(rbind,p7means),file.path(out,'P7_age_band_means.csv'),row.names=FALSE)
write.csv(do.call(rbind,p7steps),file.path(out,'P7_age_band_geometric_contrasts.csv'),row.names=FALSE)
# Two P7 interaction Wald tests: adults only (4 bands), and ages 6+ (5 bands).
# Both use the same cycle-specific MEC-weighted survey design and model form.
p7_tests <- list()
for (scope in c('adults_4_bands','all_5_bands')) {
  boundary <- subset(design_cycle,year %in% c(2007,2009) &
                     is.finite(LBXPLTSI) & LBXPLTSI>0 &
                     (scope=='all_5_bands' | group=='adults'))
  boundary$variables$later <- as.integer(boundary$variables$year==2009)
  boundary$variables$age_band <- droplevels(boundary$variables$age_band)
  starts <- c('6-19'=6,'20-39'=20,'40-59'=40,'60-79'=60,'80+'=80)
  boundary$variables$age_within <- ifelse(boundary$variables$age_band=='80+',0,
    boundary$variables$RIDAGEYR - starts[as.character(boundary$variables$age_band)])
  joint <- survey::svyglm(log(LBXPLTSI) ~ later*age_band +
                          age_band:age_within + age_band:female,design=boundary)
  wald <- survey::regTermTest(joint,~later:age_band,df=survey::degf(boundary))
  numerator_df <- as.numeric(wald$df)
  denominator_df <- as.numeric(wald$ddf)
  F_value <- as.numeric(wald$Ftest)
  p_value <- as.numeric(wald$p)
  if (length(F_value)!=1 || length(numerator_df)!=1 ||
      length(denominator_df)!=1 || length(p_value)!=1 ||
      any(!is.finite(c(F_value,numerator_df,denominator_df,p_value))))
    stop('Could not extract P7 Wald test statistics for ',scope)
  p7_tests[[scope]] <- data.frame(bands=scope,F=F_value,
    numerator_df=numerator_df,denominator_df=denominator_df,p=p_value)
  if (scope=='adults_4_bands')
    writeLines(capture.output(print(wald)),file.path(out,'P7_age_band_equal_steps_Wald.txt'))
}
write.csv(do.call(rbind,p7_tests),file.path(out,'P7_age_band_equal_steps_Wald.csv'),row.names=FALSE)

# P11: every adjacent-cycle boundary, separately for adults (S3A) and
# children (S3B). Each two-cycle contrast uses original WTMEC2YR.
p11 <- list()
for (g in c('adults','children')) for (i in seq_len(length(years)-1L)) {
  early <- years[i]; late <- years[i+1L]
  boundary <- subset(design_cycle,year %in% c(early,late) & group==g)
  boundary$variables$later <- as.integer(boundary$variables$year==late)
  for (m in names(markers)) {
    var <- unname(markers[m])
    x <- tryCatch(log_step(boundary,var,adjust=TRUE,term='later'),error=function(e)e)
    if (inherits(x,'error')) {
      p11[[length(p11)+1L]] <- data.frame(group=g,earlier_year=early,
        later_year=late,marker=m,variable=var,status=conditionMessage(x),
        log_ratio=NA_real_,se=NA_real_,change_pct=NA_real_,
        lower_pct=NA_real_,upper_pct=NA_real_,p_value=NA_real_,
        n=NA_real_,design_df=NA_real_)
    } else {
      p11[[length(p11)+1L]] <- data.frame(group=g,earlier_year=early,
        later_year=late,marker=m,variable=var,status='ok',
        as.list(x),row.names=NULL)
    }
  }
}
p11 <- do.call(rbind,p11)
# BH adjustment across the ten CBC measures within each group and boundary.
p11$p_bh <- ave(p11$p_value,interaction(p11$group,p11$earlier_year),
                FUN=function(x) p.adjust(x,method='BH'))
write.csv(subset(p11,group=='adults'),
          file.path(out,'P11_CBC_all_boundaries_Table_S3A_adults.csv'),row.names=FALSE)
write.csv(subset(p11,group=='children'),
          file.path(out,'P11_CBC_all_boundaries_Table_S3B_children.csv'),row.names=FALSE)

# P14: adjacent-cycle steps within each group using original cycle MEC weights.
p14 <- list()
for (g in c('adults','children')) for (i in seq_len(length(years)-1L)) {
  early <- years[i]; later <- years[i+1L]
  sub <- subset(design_cycle,year %in% c(early,later) & group==g)
  sub$variables$later <- as.integer(sub$variables$year==later)
  for (adj in c(FALSE,TRUE)) {
    x <- log_step(sub,platelet,adjust=adj,term='later')
    p14[[length(p14)+1L]] <- data.frame(group=g,earlier_year=early,later_year=later,
      model=if(adj) 'age_sex_adjusted' else 'unadjusted',t(x),row.names=NULL)
  }
}
p14 <- do.call(rbind,p14)
p14$absolute_change_rank <- ave(abs(p14$change_pct),interaction(p14$group,p14$model),
                                FUN=function(x) rank(-x,ties.method='min'))
p14$is_2009_boundary <- p14$earlier_year==2007 & p14$later_year==2009
write.csv(p14,file.path(out,'P14_adjacent_cycle_changes.csv'),row.names=FALSE)
# Reference prediction interval and two-sided predictive t-test on PERCENT scale.
p14_reference <- list()
for (g in c('adults','children')) {
  ref <- subset(p14,group==g & model=='age_sex_adjusted' &
                !is_2009_boundary)$change_pct
  observed <- subset(p14,group==g & model=='age_sex_adjusted' &
                     is_2009_boundary)$change_pct
  if (length(ref)!=8L || length(observed)!=1L || any(!is.finite(c(ref,observed))))
    stop('Expected 8 reference steps and one 2009 step for ',g)
  ref_mean <- mean(ref); ref_sd <- sd(ref)
  if (!is.finite(ref_sd) || ref_sd<=0) stop('Zero reference SD for ',g)
  predictive_se <- ref_sd*sqrt(1+1/8)
  half <- qt(.975,df=7)*predictive_se
  test_t <- (observed-ref_mean)/predictive_se
  p14_reference[[g]] <- data.frame(group=g,n_reference=8L,
    reference_mean_pct=ref_mean,reference_sd_pct=ref_sd,
    lower_prediction_pct=ref_mean-half,upper_prediction_pct=ref_mean+half,
    observed_2009_pct=observed,predictive_t=test_t,p_value=2*pt(-abs(test_t),df=7),
    outside_reference_interval=(observed<ref_mean-half | observed>ref_mean+half))
}
write.csv(do.call(rbind,p14_reference),
          file.path(out,'P14_non2009_prediction_interval.csv'),row.names=FALSE)

notes <- c(
  'Step 19: platelet-discontinuity corroboration; NHANES 1999-2018.',
  'Population: MEC-examined participants age >=6, adults >=20 and children 6-19 analyzed separately for P4, P11 and P14.',
  'Weighting: P4 uses 1999-2002 WTMEC4YR*2/10 and 2003-2018 WTMEC2YR/10; P7/P11/P14 use cycle-specific WTMEC2YR.',
  'Design: cycle-specific strata and PSU identifiers, Taylor-linearized survey variance, t confidence limits using subset-design degrees of freedom.',
  'P4: weighted arithmetic means by era and their percent difference; log-regression contrasts are GEOMETRIC ratios and are labeled separately.',
  'P7: 2007-to-2009 step for age bands 6-19, 20-39, 40-59, 60-79, 80+; no age slope for capped 80+; adult-only and ages-6+ Wald tests with band-specific age and sex effects and explicit subset design degrees of freedom; per-cycle boundary n included.',
  'P11: all nine adjacent-cycle boundaries for platelet + nine other CBC variables, separately in adults (Table S3A) and children (Table S3B); age/sex-adjusted geometric percent changes, 95% CIs, raw and BH-adjusted p-values (within group and boundary).',
  'P14: adjacent-cycle age/sex-adjusted and unadjusted geometric percent changes; rank within group and model. Predictive interval and two-sided t-test from eight non-2009 adjusted PERCENT steps: mean +/- t(7)*SD*sqrt(1+1/8).',
  'IMPORTANT: 2009 step is an observed association, not proof of an instrument artifact or exclusive platelet change.',
  'IMPORTANT: CBC analyzer changes and CDC analytic notes require discussion; raw variables must be reviewed for cross-cycle equivalence.',
  'IMPORTANT: pooled era comparisons reflect secular trends as well as a possible boundary discontinuity.',
  'P4 adult and child samples differ from Step 18 chemistry-complete sample; do not directly compare their denominators.',
  'Outputs are computed only when this script runs locally against the original NHANES XPT files.'
)
writeLines(notes,file.path(out,'methods_and_cautions.txt'))
cat('Step 19 complete: ',out,'\n',sep='')