#!/usr/bin/env Rscript
# Step 15: adjacent NHANES cycle platelet contrasts and persistent level shift.
# Run: Rscript scripts/15_cycle_boundaries.R
suppressPackageStartupMessages({library(haven); library(survey)})
args <- grep('^--file=', commandArgs(FALSE), value=TRUE)
root <- dirname(dirname(normalizePath(sub('^--file=', '', args[1]))))
raw <- file.path(root, 'nhanes_data', 'raw')
out <- file.path(root, 'results', '15_cycle_boundaries')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
years <- seq(1999, 2017, 2)
demos <- c('DEMO',paste0('DEMO_',LETTERS[2:10]))
cbcs <- c('LAB25','L25_B','L25_C',paste0('CBC_',LETTERS[4:10]))
read_xpt <- function(year, name) {
  p <- file.path(raw, year, paste0(name,'.xpt'))
  if (!file.exists(p)) stop('Missing NHANES file: ',p)
  x <- as.data.frame(haven::read_xpt(p)); names(x) <- toupper(names(x)); x
}
all <- do.call(rbind, lapply(seq_along(years), function(i) {
  a <- read_xpt(years[i], demos[i]); b <- read_xpt(years[i], cbcs[i])
  stopifnot(!anyDuplicated(a$SEQN), !anyDuplicated(b$SEQN))
  cols <- c('SEQN','RIDAGEYR','RIDSTATR','WTMEC2YR','RIAGENDR','SDMVSTRA','SDMVPSU')
  stopifnot(all(cols %in% names(a)), 'LBXPLTSI' %in% names(b))
  a <- merge(a[,cols],b[,c('SEQN','LBXPLTSI')],by='SEQN',all.x=TRUE)
  a$year <- years[i]; a
}))
all <- subset(all, RIDSTATR==2 & is.finite(WTMEC2YR) & WTMEC2YR>=1e-70 &
              is.finite(SDMVSTRA) & is.finite(SDMVPSU) &
              is.finite(RIDAGEYR) & RIAGENDR %in% c(1,2) &
              is.finite(LBXPLTSI) & LBXPLTSI>0)
all$female <- as.integer(all$RIAGENDR==2)
all$stratum <- interaction(all$year,all$SDMVSTRA,drop=TRUE)
all$cluster <- interaction(all$stratum,all$SDMVPSU,drop=TRUE)
options(survey.lonely.psu='fail')
# Distinct cycle strata and PSU identifiers; normalize weights only for numeric stability.
mkdesign <- function(d) {
  d$weight <- d$WTMEC2YR/mean(d$WTMEC2YR)
  survey::svydesign(ids=~cluster,strata=~stratum,weights=~weight,data=d,nest=TRUE)
}
extract <- function(fit, design, term='later_cycle') {
  b <- unname(coef(fit)[term]); se <- sqrt(unname(vcov(fit)[term,term]))
  if (!is.finite(b) || !is.finite(se)) stop('Non-finite regression estimate')
  df <- survey::degf(design)
  if (df<=0) stop('No survey degrees of freedom')
  half <- qt(.975,df)*se
  c(log_coef=b, log_se=se, df=df, pct_change=100*expm1(b),
    ci_lower_pct=100*expm1(b-half), ci_upper_pct=100*expm1(b+half))
}
results <- list(); persistence <- list(); k <- 0L; j <- 0L
for (grp in c('age20plus','age6to19')) {
  d <- if (grp=='age20plus') subset(all,RIDAGEYR>=20) else subset(all,RIDAGEYR>=6 & RIDAGEYR<=19)
  if (!identical(sort(unique(d$year)),years)) stop('Missing cycles in ',grp)
  for (i in seq_len(length(years)-1L)) {
    early <- years[i]; later <- years[i+1L]
    pair <- subset(d,year %in% c(early,later))
    pair$later_cycle <- as.integer(pair$year==later)
    des <- mkdesign(pair)
    for (model in c('unadjusted','age_sex')) {
      f <- if (model=='unadjusted') log(LBXPLTSI)~later_cycle else log(LBXPLTSI)~later_cycle+RIDAGEYR+female
      fit <- survey::svyglm(f,design=des,family=gaussian())
      v <- extract(fit,des)
      k <- k+1L
      results[[k]] <- data.frame(age_group=grp,earlier_cycle=sprintf('%d-%d',early,early+1),
        later_cycle=sprintf('%d-%d',later,later+1),earlier_year=early,later_year=later,
        model=model,n_earlier=sum(pair$year==early),n_later=sum(pair$year==later),
        n_total=nrow(pair),t(v),row.names=NULL)
    }
  }
  # Persistence: 1999-2007 vs 2009-2017, with design-based CI for arithmetic means.
  d$post <- as.integer(d$year>=2009)
  des <- mkdesign(d)
  mean_fit <- survey::svyglm(LBXPLTSI~post,design=des,family=gaussian())
  b <- unname(coef(mean_fit)['post']); se <- sqrt(unname(vcov(mean_fit)['post','post']))
  df <- survey::degf(des); half <- qt(.975,df)*se
  means <- survey::svyby(~LBXPLTSI,~post,des,survey::svymean,keep.var=TRUE)
  pre <- means$LBXPLTSI[means$post==0]; post <- means$LBXPLTSI[means$post==1]
  # Log-model comparison is included separately; it estimates geometric, not arithmetic, mean ratios.
  logfit <- survey::svyglm(log(LBXPLTSI)~post,design=des,family=gaussian())
  logb <- unname(coef(logfit)['post']); logse <- sqrt(unname(vcov(logfit)['post','post']))
  j <- j+1L
  persistence[[j]] <- data.frame(age_group=grp,pre_era='1999-2007',post_era='2009-2017',
    n_pre=sum(d$post==0),n_post=sum(d$post==1),mean_pre=pre,mean_post=post,
    difference_platelets_1e9_L=b,ci_lower_difference=b-half,ci_upper_difference=b+half,
    arithmetic_mean_pct_change=100*(post/pre-1),
    geometric_mean_pct_change=100*expm1(logb),
    geometric_ci_lower_pct=100*expm1(logb-qt(.975,df)*logse),
    geometric_ci_upper_pct=100*expm1(logb+qt(.975,df)*logse),df=df)
}
boundary <- do.call(rbind,results)
persist <- do.call(rbind,persistence)
write.csv(boundary,file.path(out,'boundary_steps.csv'),row.names=FALSE)
write.csv(persist,file.path(out,'persistence.csv'),row.names=FALSE)
# One figure: identical y-axis limits for direct adult/child comparison.
plot_boundaries <- function() {
  groups <- c('age20plus', 'age6to19')
  lim <- range(c(boundary$ci_lower_pct, boundary$ci_upper_pct, 0), finite=TRUE)
  pad <- max(1, diff(lim)*.08)
  ylim <- lim + c(-pad, pad)
  par(mfrow=c(1,2), mar=c(9,4.7,3,1), oma=c(2.4,0,2.4,0))
  for (grp in groups) {
    x <- subset(boundary, age_group==grp)
    early <- unique(x$earlier_year)
    later <- unique(x$later_year)
    labels <- paste0(early, intToUtf8(8594), later)
    plot(NA, xlim=c(.5,length(labels)+.5), ylim=ylim, xaxt='n', xlab='',
         ylab='Geometric mean change (%)',
         main=if(grp=='age20plus') 'Adults (20+)' else 'Children (6-19)')
    axis(1, at=seq_along(labels), labels=labels, las=2, cex.axis=.75)
    abline(h=0, lty=2, col='gray55')
    for (m in c('unadjusted','age_sex')) {
      a <- subset(x,model==m)
      a <- a[match(later,a$later_year),]
      xx <- seq_along(labels)+if(m=='unadjusted') -.10 else .10
      cc <- if(m=='unadjusted') '#2B6CB0' else '#D97706'
      segments(xx,a$ci_lower_pct,xx,a$ci_upper_pct,col=cc,lwd=2)
      segments(xx-.045,a$ci_lower_pct,xx+.045,a$ci_lower_pct,col=cc)
      segments(xx-.045,a$ci_upper_pct,xx+.045,a$ci_upper_pct,col=cc)
      points(xx,a$pct_change,pch=if(m=='unadjusted') 16 else 17,col=cc,cex=.85)
    }
    legend('topright',legend=c('Unadjusted','Age/sex adjusted'),
           col=c('#2B6CB0','#D97706'),pch=c(16,17),bty='n',cex=.75)
  }
  mtext('Change from previous NHANES two-year cycle (boundary start years)',
        side=1,outer=TRUE,line=.7,cex=.9)
  mtext('% change in geometric mean platelet count (95% survey CIs)',
        side=3,outer=TRUE,line=.8,cex=1.1)
}
png(file.path(out,'boundary_steps.png'),width=2400,height=1150,res=200)
plot_boundaries()
dev.off()
pdf(file.path(out,'boundary_steps.pdf'),width=12,height=5.75)
plot_boundaries()
dev.off()
# Persistence pools 2-year MEC weights per cycle; this is documented rather
# than presented as NCHS's preferred 1999-2002 combined-cycle weighting.
writeLines(capture.output(sessionInfo()),file.path(out,'session_info.txt'))
cat('Saved:',file.path(out,'boundary_steps.csv'),'\n')
cat('Saved:',file.path(out,'persistence.csv'),'\n')
cat('Saved figure: boundary_steps.png and boundary_steps.pdf\n')
print(persist,row.names=FALSE)
