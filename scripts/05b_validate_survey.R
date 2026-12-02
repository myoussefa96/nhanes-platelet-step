#!/usr/bin/env Rscript
# Independent validation of Step 5, plus full survey-domain sensitivity.
suppressPackageStartupMessages({library(haven); library(survey)})
arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
root <- dirname(dirname(normalizePath(sub('^--file=', '', arg[1]))))
raw <- file.path(root, 'nhanes_data', 'raw')
out <- file.path(root, 'results', '05b_validate_survey')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
years <- seq(1999, 2017, 2)
demos <- c('DEMO', paste0('DEMO_', LETTERS[2:10]))
cbcs <- c('LAB25','L25_B','L25_C',paste0('CBC_', LETTERS[4:10]))
read_file <- function(year, name) {
  x <- as.data.frame(read_xpt(file.path(raw, year, paste0(name,'.xpt'))))
  names(x) <- toupper(names(x)); x
}
people <- do.call(rbind, lapply(seq_along(years), function(i) {
  d <- read_file(years[i], demos[i])
  c <- read_file(years[i], cbcs[i])
  stopifnot(!anyDuplicated(d$SEQN), !anyDuplicated(c$SEQN))
  d <- d[,c('SEQN','RIDAGEYR','RIDSTATR','WTMEC2YR','RIAGENDR','SDMVSTRA','SDMVPSU')]
  d <- merge(d, c[,c('SEQN','LBXPLTSI')], by='SEQN', all.x=TRUE)
  d$year <- years[i]; d
}))
d <- subset(people, RIDSTATR == 2 & is.finite(WTMEC2YR) & WTMEC2YR >= 1e-70 & is.finite(SDMVSTRA) & is.finite(SDMVPSU))
d$stratum <- interaction(d$year,d$SDMVSTRA,drop=TRUE)
d$cluster <- interaction(d$stratum,d$SDMVPSU,drop=TRUE)
d$post <- as.integer(d$year >= 2009)
d$female <- as.integer(d$RIAGENDR == 2)
d$valid <- with(d, is.finite(RIDAGEYR) & is.finite(LBXPLTSI) & LBXPLTSI > 0 & RIAGENDR %in% c(1,2))
options(survey.lonely.psu='fail')
make_design <- function(x) svydesign(ids=~cluster, strata=~stratum, weights=~weight, data=x, nest=TRUE)
fit_one <- function(design, label) {
  fit <- svyglm(log(LBXPLTSI) ~ post + RIDAGEYR + female, design=design, family=gaussian())
  beta <- unname(coef(fit)['post']); se <- sqrt(vcov(fit)['post','post'])
  df <- degf(design); margin <- qt(.975,df)*se
  data.frame(analysis=label, n=nrow(design$variables), df=df, log_step=beta, se=se,
             change_pct=100*expm1(beta), ci_lower=100*expm1(beta-margin), ci_upper=100*expm1(beta+margin))
}
groups <- c('age20plus', 'age6to19')
results_list <- list()
comparison_list <- list()
pyfile <- file.path(root,'results','05_breakpoint','regression_results.csv')
python_results <- if (file.exists(pyfile)) read.csv(pyfile) else NULL
fields <- c('n','df','log_step','se','change_pct','ci_lower','ci_upper')
for (group in groups) {
  age_ok <- if (group == 'age20plus') d$RIDAGEYR >= 20 else d$RIDAGEYR >= 6 & d$RIDAGEYR <= 19
  d$eligible <- d$valid & age_ok
  a <- subset(d, eligible)
  stopifnot(nrow(a)>0, length(unique(a$year))==10)
  scale <- mean(a$WTMEC2YR)
  a$weight <- a$WTMEC2YR / scale
  d$weight <- d$WTMEC2YR / scale
  matched <- fit_one(make_design(a), 'R_matched')
  domain <- fit_one(subset(make_design(d), eligible), 'R_full_domain')
  results_list[[group]] <- data.frame(age_group=group, rbind(matched,domain))
  cat(group, ': matched PSUs=',length(unique(a$cluster)), ', strata=',length(unique(a$stratum)), '\n',sep='')
  if (!is.null(python_results)) {
    p <- subset(python_results, age_group==group & model=='age_sex' & variance_method=='stratified_taylor')
    stopifnot(nrow(p)==1, all(fields %in% names(p)))
    pv <- as.numeric(unlist(p[1,fields])); rv <- as.numeric(unlist(matched[1,fields]))
    comparison_list[[group]] <- data.frame(age_group=group, metric=fields, python=pv, R=rv, difference=rv-pv, matches=abs(rv-pv)<1e-7)
  }
}
results <- do.call(rbind, results_list)
write.csv(results,file.path(out,'r_results.csv'),row.names=FALSE)
print(results,row.names=FALSE,digits=10)
if (length(comparison_list)) {
  comparison <- do.call(rbind,comparison_list)
  write.csv(comparison,file.path(out,'python_comparison.csv'),row.names=FALSE)
  print(comparison,row.names=FALSE,digits=10)
  for (group in groups) {
    ok <- all(comparison_list[[group]]$matches %in% TRUE)
    cat(group, ': ', if (ok) 'PASS: matched Python and R estimates' else 'CHECK: differences require investigation', '\n',sep='')
  }
} else warning('Python regression_results.csv not found; comparison skipped')
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))

