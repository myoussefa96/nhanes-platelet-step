# Step 23b: completeness by two-year cycle.
# Run: Rscript scripts/23b_completeness_by_cycle.R   (part of make step23)
# Reads (does not modify): Step 09 full MEC population. Writes only to results/23b_completeness_by_cycle/.
#
# Examined adults (>= 20) with a platelet count and with all FIB-4 components, examined children (6-19)
# with a platelet count; weighted % (WTMEC2YR) and age/sex of included versus excluded participants.
suppressPackageStartupMessages(library(survey))
args <- commandArgs(FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
root <- dirname(dirname(normalizePath(script)))
res <- file.path(root, 'results')
out <- file.path(res, '23b_completeness_by_cycle')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
d <- read.csv(file.path(res, '09_reproduce_fib4', 'participants_analysis_population_mec.csv'), stringsAsFactors=FALSE)
d <- d[d$RIDSTATR == 2 & is.finite(d$WTMEC2YR) & d$WTMEC2YR > 0, ]
rowsB <- list()
for (grp in c('adults','children')) {
  z0 <- if (grp == 'adults') d[d$RIDAGEYR >= 20, ] else d[d$RIDAGEYR >= 6 & d$RIDAGEYR <= 19, ]
  for (yr in sort(unique(z0$year))) {
    z <- z0[z0$year == yr, ]; w <- z$WTMEC2YR
    plt <- is.finite(z$platelets) & z$platelets > 0
    inc <- if (grp == 'adults') plt & is.finite(z$ast) & z$ast >= 0 & is.finite(z$alt) & z$alt > 0 else plt
    rowsB[[length(rowsB)+1]] <- data.frame(group=grp, cycle=sprintf('%d-%d', yr, yr+1), n_examined=nrow(z),
      n_platelet=sum(plt), pct_platelet_weighted=100*sum(w[plt])/sum(w), n_included=sum(inc),
      pct_included_weighted=100*sum(w[inc])/sum(w),
      age_included=sum(w[inc]*z$RIDAGEYR[inc])/sum(w[inc]), age_excluded=sum(w[!inc]*z$RIDAGEYR[!inc])/sum(w[!inc]),
      female_included_pct=100*sum(w[inc]*(z$RIAGENDR[inc] == 2))/sum(w[inc]),
      female_excluded_pct=100*sum(w[!inc]*(z$RIAGENDR[!inc] == 2))/sum(w[!inc]), row.names=NULL) }
}
write.csv(do.call(rbind, rowsB), file.path(out, 'completeness_by_cycle.csv'), row.names=FALSE)
writeLines(c('Step 23b: completeness by two-year cycle. Code: scripts/23b_completeness_by_cycle.R (make step23).',
  'Completeness among examined participants, WTMEC2YR; adults need platelets, AST and ALT; children need platelets.'),
  file.path(out, 'README_methods.txt'))
message('PASS: wrote Step 23b outputs to ', out)
