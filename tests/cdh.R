library(didsuiteR)
ref <- read.csv(file.path("fixtures","cdh","reference.csv"))
for(design in unique(ref$design)) for(adjusted in 0:1) for(effects in 1:3) {
 d <- read.csv(file.path("fixtures","cdh",paste0(design,".csv")))
 block <- ref[ref$design==design & ref$adjusted==adjusted & ref$effects==effects,]
 run <- function(sub,method="standard") did_suite(sub,"y","time","state",gvar="g",estimators="cdh",
   covariates=if(adjusted)c("x1","x2")else character(),inference=method,
   estimator_options=list(cdh=list(effects=effects)))
 full <- run(d); row <- full$summary[1,]
 stopifnot(row$status=="PASS",row$jackknife_df==7,
           abs(row$jackknife_se-block$jackknife_se[block$deletion==0])<2e-11)
 for(i in seq_len(nrow(block))) {
   deletion <- block$deletion[i]
   f <- if(deletion==0) full else run(d[d$state!=deletion,],"native")
   stopifnot(abs(f$summary$estimate-block$estimate[i])<2e-11,
             abs(f$summary$native_se-block$native_se[i])<2e-10)
 }
}
d <- read.csv(file.path("fixtures","cdh","single_cohorts.csv"))
f <- did_suite(d[d$state %in% c(1,3,4),],"y","time","state",gvar="g",estimators="cdh")
stopifnot(f$summary$status=="PARTIAL",
          f$details$cdh$methods$jackknife$status=="IDENTIFICATION_FAILURE",
          is.finite(f$summary$estimate),is.na(f$summary$jackknife_se))
cat("CDH: 162 official comparisons and changing-support jackknife checks passed\n")
d <- read.csv(file.path("fixtures","cdh","weighted.csv"))
a <- as.matrix(read.csv(file.path("fixtures","cdh","assignments.csv"),header=FALSE)); colnames(a)<-NULL
reference <- read.csv(file.path("fixtures","cdh","inference_reference.csv"))
extended <- read.csv(file.path("fixtures","cdh","extended_reference.csv"))
for(setting in 0:3) {
 f <- did_suite(d,"y","time","state",gvar="g",estimators="cdh",inference="full",assignments=a,
   covariates=if(setting>0)c("x1","x2")else character(),weights=if(setting==3)"w" else NULL,
   estimator_options=list(cdh=list(effects=3,control_group=if(setting==2)"never" else "not_yet")))
 row <- f$summary; ref <- reference[reference$setting==setting,]
 fields <- c("estimate","native_se","jackknife_se","ri_beta_p","ri_t_native_p")
 stopifnot(row$status=="PASS",max(abs(unlist(row[fields])-unlist(ref[fields])))<2e-11)
 ex <- extended[extended$setting==setting,]; m <- f$details$cdh$methods
 for(i in seq_len(nrow(ex))) {
   q <- ex[i,]
   value <- if(q$draw<0) m$jackknife$value$deletions[-q$draw] else if(q$draw>0) m$ri_beta$value$statistics[q$draw] else row$estimate
   stopifnot(abs(value-q$estimate)<2e-11)
   if(q$draw>0) stopifnot(abs(m$ri_t_native$value$statistics[q$draw]-q$estimate/q$native_se)<2e-11)
 }
}
cat("CDH: shared-assignment, never-control, and weighted oracle checks passed\n")

# Both spellings route options, complete jackknife, and RI to the same estimator.
ref <- reference[reference$setting==1,]
for(selection in c("cdh","dch")) for(option_key in c("cdh","dch")) {
  options <- setNames(list(list(effects=3)),option_key)
  f <- did_suite(d,"y","time","state",gvar="g",estimators=selection,
      covariates=c("x1","x2"),inference="full",assignments=a,estimator_options=options)
  stopifnot(f$summary$estimator=="cdh",f$summary$status=="PASS",identical(names(f$details),"cdh"),
    max(abs(unlist(f$summary[fields])-unlist(ref[fields])))<2e-11,
    length(f$details$cdh$methods$jackknife$value$deletions)==8,
    identical(names(options),option_key))
}
fails <- function(expr) stopifnot(inherits(tryCatch({force(expr); NULL}, error=identity),"error"))
fails(did_suite(d,"y","time","state",gvar="g",estimators=c("cdh","dch")))
fails(did_suite(d,"y","time","state",gvar="g",estimators="dch",
    estimator_options=list(cdh=list(),dch=list())))
fails(did_suite(d,"y","time","state",gvar="g",estimators="dch_unknown"))
f <- did_suite(d,"y","time","state",gvar="g",estimators="all",inference="point",
    covariates=c("x1","x2"),estimator_options=list(dch=list(effects=3)))
row <- f$summary[f$summary$estimator=="cdh",]
stopifnot(nrow(f$summary)==10,nrow(row)==1,row$status=="PASS",abs(row$estimate-ref$estimate)<2e-11)
cat("CDH: dch alias, option routing, all-selection, and duplicate rejection passed\n")
