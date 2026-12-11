library(didsuiteR)
d <- read.csv(file.path("fixtures","cdh","staggered.csv"))
f <- did_suite(d,"y","time","state",gvar="g",estimators="cdh",event_study=TRUE,
    estimator_options=list(cdh=list(effects=3)))
stopifnot(nrow(f$events)==3,all(f$events$status==0),nrow(f$event_deletions$cdh)==8,
    all(f$events$n_treated_clusters>0))
for(i in 1:8) {
  reduced <- did_suite(d[d$state!=i,],"y","time","state",gvar="g",estimators="cdh",inference="point",
      estimator_options=list(cdh=list(effects=3)))
  stopifnot(max(abs(f$event_deletions$cdh[i,]-reduced$details$cdh$point$value$events$estimate))<2e-12)
}
file <- tempfile(fileext=".png"); plot_events(f,ci_method="jackknife",file=file)
stopifnot(file.info(file)$size>1000);unlink(file)
if(requireNamespace("faststackedR",quietly=TRUE)) {
  s <- did_suite(d,"y","time","state",gvar="g",estimators="stacked",event_study=TRUE,
      estimator_options=list(stacked=list(event_window=c(-1,1))))
  stopifnot(nrow(s$events)==3,s$events$status[s$events$event_time==-1]==3,
    all(s$events$n_treated_clusters>0),nrow(s$event_deletions$stacked)==8)
}
if(requireNamespace("fastlpdidR",quietly=TRUE)) {
  cell <- aggregate(cbind(y,x1,x2)~state+time+g,d,mean)
  lp <- did_suite(cell,"y","time","state",gvar="g",unit="state",data_mode="panel",estimators="lpdid",
    event_study=TRUE,estimator_options=list(lpdid=list(event_window=c(-1,1))))
  stopifnot(nrow(lp$events)==3,lp$events$status[lp$events$event_time==-1]==3,
    all(lp$events$n_treated_clusters[lp$events$event_time>=0]>0),nrow(lp$event_deletions$lpdid)==8)
  long <- did_suite(cell,"y","time","state",gvar="g",unit="state",data_mode="panel",estimators="lpdid",
    event_study=TRUE,estimator_options=list(lpdid=list(event_window=c(-1,12))))
  stopifnot(nrow(long$events)==14,any(is.finite(long$events$estimate[long$events$event_time>=0])),
    all(long$events$status[long$events$event_time>=7]==1),long$event_status$status=="PARTIAL",
    is.na(long$events$native_ll[long$events$event_time==-1]))
}
cat("PASS genuine dynamic event schema, complete deletion coefficients, CIs, counts and plot\n")
named <- did_suite(d,"y","time","state",gvar="g",event_study=TRUE,
  specifications=list(short=list(estimator="cdh",options=list(effects=1)),
    long=list(estimator="cdh",options=list(effects=3))))
stopifnot(nrow(named$events)==4,ncol(named$event_deletions$short)==1,
  ncol(named$event_deletions$long)==3,identical(names(named$event_deletions),c("short","long")))
wide <- did_suite(d,"y","time","state",gvar="g",estimators="cdh",event_study=TRUE,
  estimator_options=list(cdh=list(effects=13)))
stopifnot(nrow(wide$events)==13,all(wide$events$status[wide$events$event_time>=7]==1))
d$y <- 0
zero <- did_suite(d,"y","time","state",gvar="g",estimators="cdh",event_study=TRUE,
  estimator_options=list(cdh=list(effects=3)))
stopifnot(all(zero$events$status==2),all(is.na(zero$events$native_ll)),
  all(is.na(zero$events$jackknife_ll)),zero$event_status$status=="PARTIAL")
stopifnot(length(zero$details$cdh$methods$jackknife$value$deletions)==8,
  nrow(zero$diagnostics$deletions)==8,zero$summary$jackknife_status_code==4)
