# Step 21 (P8): logit-scale confidence intervals for Lee-style Figure 2 and Figure S1.
# Run: Rscript scripts/21_p8_logit_figure2_CIs.R
# Input must contain design-based SE (percentage points) and design df for each margin.
args <- commandArgs(FALSE)
script_arg <- grep('^--file=', args, value=TRUE)
if (length(script_arg) != 1L) stop('Run using Rscript scripts/21_p8_logit_figure2_CIs.R')
root <- dirname(dirname(normalizePath(sub('^--file=', '', script_arg))))
input <- file.path(root, 'results', '11_fib4_sensitivity', 'adjusted_margins_mec.csv')
outdir <- file.path(root, 'results', '21_p8_logit_CIs')
if (!file.exists(input)) stop('Missing ', input, '; run Step 11c first.')
d <- read.csv(input, stringsAsFactors=FALSE, check.names=FALSE)
required <- c('metric','platelet_scenario','chemistry','age_rule','pregnancy',
              'alcohol','mets','period','estimate_pp','se_pp','df')
missing <- setdiff(required, names(d))
if (length(missing)) stop('Missing required columns in Step 11c output: ',
                          paste(missing,collapse=', '),
                          '. Re-run or extend Step 11c to export design-based se_pp and df; ',
                          'do not infer them from clipped Wald confidence limits.')
periods <- c('1999-2002','2003-2006','2007-2010','2011-2014','2015-2018')
groups <- expand.grid(alcohol=c('none','nonheavy','heavy'),mets=c('no','yes'),
                      period=periods,stringsAsFactors=FALSE)
selected <- d[d$metric=='figure2' &
              d$platelet_scenario %in% c('none','boundary_86') &
              d$chemistry=='measured' & d$age_rule=='uncapped' &
              d$pregnancy=='retained', ,drop=FALSE]
if (nrow(selected)!=60L) stop('Expected 60 rows (30 per scenario); found ',nrow(selected))
keys <- c('platelet_scenario','alcohol','mets','period')
if (anyDuplicated(selected[keys])) stop('Duplicate scenario/group/period rows')
for (scenario in c('none','boundary_86')) {
  x <- selected[selected$platelet_scenario==scenario,,drop=FALSE]
  matched <- merge(groups,x[c('alcohol','mets','period')],by=c('alcohol','mets','period'))
  if (nrow(x)!=30L || nrow(matched)!=30L) stop('Incomplete 30-cell grid: ',scenario)
}
p <- selected$estimate_pp/100
se <- selected$se_pp/100
df <- selected$df
if (any(!is.finite(p)|p<=0|p>=1)) stop('Logit CI undefined for p<=0 or p>=1; inspect the affected margins')
if (any(!is.finite(se)|se<0) || any(!is.finite(df)|df<=0)) stop('Invalid SE or survey design df')
tcrit <- qt(.975,df)
logit_se <- se/(p*(1-p))
selected$logit_se <- logit_se
selected$ci_lower_pp_logit <- 100*plogis(qlogis(p)-tcrit*logit_se)
selected$ci_upper_pp_logit <- 100*plogis(qlogis(p)+tcrit*logit_se)
selected$figure <- ifelse(selected$platelet_scenario=='none','Figure 2','Figure S1')
selected <- selected[order(match(selected$platelet_scenario,c('none','boundary_86')),
                           match(selected$period,periods),selected$alcohol,selected$mets),]
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
write.csv(selected,file.path(outdir,'P8_figure2_S1_logit_CIs.csv'),row.names=FALSE)
for (scenario in c('none','boundary_86')) {
  x <- selected[selected$platelet_scenario==scenario,]
  write.csv(x,file.path(outdir,paste0('P8_',if(scenario=='none') 'Figure2' else 'FigureS1',
                                       '_logit_CIs.csv')),row.names=FALSE)
}
check <- selected[selected$platelet_scenario=='none' & selected$alcohol=='heavy' &
                  selected$mets=='no' & selected$period=='2015-2018',]
message(sprintf('Benchmark heavy/no-MetS, 2015-2018 (uncorrected): %.2f (%.2f to %.2f)%%; target 7.91 (2.57 to 21.84)%%',
                check$estimate_pp,check$ci_lower_pp_logit,check$ci_upper_pp_logit))
message('Wrote 60 P8 rows to ',outdir)