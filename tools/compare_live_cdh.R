# Compare current suite outputs with a freshly executed official R oracle.
args <- commandArgs(TRUE);stopifnot(length(args)>=2L)
library(didsuiteR)
official <- read.csv(args[1]);output <- args[2]
dir.create(output,recursive=TRUE,showWarnings=FALSE)
stopifnot(nrow(official)==162L,all(official$status=="PASS"))
rows <- list()
for(design in unique(official$design)) for(adjusted in 0:1) for(effects in 1:3) {
  d <- read.csv(paste0("tests/fixtures/cdh/",design,".csv"))
  b <- official[official$design==design & official$adjusted==adjusted & official$effects==effects,]
  for(i in seq_len(nrow(b))) {
    q <- b[i,];sub <- if(q$deletion==0)d else d[d$state!=q$deletion,]
    f <- did_suite(sub,"y","time","state",gvar="g",estimators="cdh",
      covariates=if(adjusted)c("x1","x2")else character(),inference=if(q$deletion==0)"standard"else"native",
      estimator_options=list(cdh=list(effects=effects)))
    expected <- c(estimate=q$estimate,native_se=q$native_se)
    if(q$deletion==0) {
      del <- b$estimate[b$deletion!=0]; G <- length(del)
      expected <- c(expected,jackknife_se=sqrt((G-1)/G*sum((del-mean(del))^2)))
    }
    for(metric in names(expected)) {
      actual <- f$summary[[metric]];gap <- abs(actual-expected[[metric]])
      rows[[length(rows)+1L]] <- data.frame(design,adjusted,effects,deletion=q$deletion,metric,
        suite=actual,official=expected[[metric]],absolute_gap=gap,tolerance=1e-8,
        status=if(is.finite(gap)&&gap<=1e-8)"PASS"else"MISMATCH")
    }
  }
}
diff <- do.call(rbind,rows)
write.csv(diff,file.path(output,"numerical-diff.csv"),row.names=FALSE)
jsonlite::write_json(list(values=nrow(diff),passed=sum(diff$status=="PASS"),
  status=if(all(diff$status=="PASS"))"PASS"else"MISMATCH",max_gap=max(diff$absolute_gap),
  scope="CDH binary absorbing common/staggered; 1-3 horizons; adjustment; native SE and every deletion",engine=unique(official$engine)),
  file.path(output,"numerical-status.json"),pretty=TRUE,auto_unbox=TRUE)
stopifnot(nrow(diff)==342L,all(diff$status=="PASS"))
cat("PASS: 342 live official R numerical comparisons\n")
