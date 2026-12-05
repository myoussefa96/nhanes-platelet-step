#!/usr/bin/env Rscript
# Step 25: adult platelet counts in the 2017-March 2020 pre-pandemic files compared with 2015-2016.
# Adults >= 20, MEC-examined, positive MEC weight, platelet count > 0.
# Weights: WTMECPRP (2017-March 2020) and WTMEC2YR (2015-2016); strata nested within file.
# CIs: t on design df (single file for each mean; both files added for the difference).
# Run: Rscript scripts/25_prepandemic_platelets.R
suppressPackageStartupMessages({library(haven); library(survey)})
args <- grep('^--file=', commandArgs(FALSE), value=TRUE)
if (!length(args)) stop('Run with Rscript')
root <- dirname(dirname(normalizePath(sub('^--file=', '', args[1]))))
raw <- file.path(root, 'nhanes_data', 'raw')
out <- file.path(root, 'results', '25_prepandemic_platelets')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(survey.lonely.psu='adjust', survey.adjust.domain.lonely=TRUE)

read_cycle <- function(folder, demo, cbc, weight, label) {
  p <- file.path(raw, folder, c(demo, cbc))
  if (!all(file.exists(p))) stop('Missing raw files: ', paste(p[!file.exists(p)], collapse=', '))
  a <- as.data.frame(read_xpt(p[1])); b <- as.data.frame(read_xpt(p[2]))
  if (anyDuplicated(a$SEQN) || anyDuplicated(b$SEQN)) stop('Duplicate SEQN in ', label)
  m <- merge(a[, c('SEQN', 'RIDSTATR', 'RIDAGEYR', weight, 'SDMVSTRA', 'SDMVPSU')], b[, c('SEQN', 'LBXPLTSI')])
  # SAS transport stores zero as about 5e-79, so positive weights are tested with >= 1e-70.
  m <- m[m$RIDSTATR == 2 & m$RIDAGEYR >= 20 & is.finite(m[[weight]]) & m[[weight]] >= 1e-70 &
         is.finite(m$LBXPLTSI) & m$LBXPLTSI > 0 & !is.na(m$SDMVSTRA) & !is.na(m$SDMVPSU), ]
  data.frame(SEQN=m$SEQN, platelets=m$LBXPLTSI, w=m[[weight]], file=label,
             stratum=paste(label, m$SDMVSTRA), psu=m$SDMVPSU)
}
z <- rbind(read_cycle('2015', 'DEMO_I.xpt', 'CBC_I.xpt', 'WTMEC2YR', '2015-2016'),
           read_cycle('2017P', 'P_DEMO.xpt', 'P_CBC.xpt', 'WTMECPRP', '2017-March 2020'))
z$stratum <- as.integer(factor(z$stratum))  # numeric strata codes; survey warns on text strata
des <- svydesign(ids=~psu, strata=~stratum, weights=~w, data=z, nest=TRUE)
files <- c('2015-2016', '2017-March 2020')

means <- do.call(rbind, lapply(files, function(f) {
  s <- subset(des, file == f); m <- svymean(~platelets, s); df <- degf(s)
  est <- as.numeric(coef(m)); se <- as.numeric(SE(m)); q <- qt(0.975, df)
  data.frame(file=f, n=nrow(s$variables), mean=est, se=se, ci_lower=est - q * se, ci_upper=est + q * se, design_df=df)
}))
by <- svyby(~platelets, ~file, des, svymean, covmat=TRUE)
df_diff <- sum(means$design_df); q <- qt(0.975, df_diff)
d <- svycontrast(by, c(-1, 1))
r <- svycontrast(by, quote(100 * (`2017-March 2020` / `2015-2016` - 1)))
contrast <- data.frame(
  measure=c('difference_10e9_per_L', 'percent_difference'),
  estimate=c(as.numeric(coef(d)), as.numeric(coef(r))),
  se=c(as.numeric(SE(d)), as.numeric(SE(r))), design_df=df_diff)
contrast$ci_lower <- contrast$estimate - q * contrast$se
contrast$ci_upper <- contrast$estimate + q * contrast$se
write.csv(means, file.path(out, 'adult_platelet_means.csv'), row.names=FALSE)
write.csv(contrast, file.path(out, 'prepandemic_vs_2015_2016.csv'), row.names=FALSE)
writeLines(c(
  'Step 25: adult (>= 20) platelet counts, 2017-March 2020 pre-pandemic files (P_DEMO, P_CBC) vs 2015-2016 (DEMO_I, CBC_I).',
  'MEC-examined, positive MEC weight (WTMECPRP; WTMEC2YR), platelet count > 0; strata nested within file.',
  'Means: Taylor linearisation, t on the design df of each file. Difference: t on the sum of both files\' df.',
  'Percent difference: delta method on the ratio of the two means.'),
  file.path(out, 'methods.txt'))
print(means, row.names=FALSE); print(contrast, row.names=FALSE)
