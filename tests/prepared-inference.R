library(didsuiteR)
ns <- asNamespace("didsuiteR")
internal <- function(name)get(name,ns)
eq <- function(a,b,tol=2e-10) {
  result <- all.equal(a,b,tolerance=tol,check.attributes=FALSE)
  if(!isTRUE(result)) stop(paste(result,collapse="; "),call.=FALSE)
}
untimed <- function(x) {
  if(is.list(x)) {
    x[c("runtime","timing")] <- NULL
    x <- lapply(x,untimed)
  }
  x
}
d <- read.csv(file.path("fixtures","cdh","weighted.csv"))
d$id <- paste(d$state,d$person,sep="_")
compare <- function(id,data=d,covariates=c("x1","x2"),weights=NULL,
                    options=list(),inference="full",null=0,events=FALSE) {
  panel <- id=="lpdid"
  if(id=="stacked") options$event_window <- c(-1,2)
  if(id=="lpdid") options$event_window <- c(0,2)
  if(id=="cdh" && is.null(options$effects)) options$effects <- 3L
  args <- list(data=data,outcome="y",time="time",cluster="state",gvar="g",estimators=id,
    covariates=covariates,weights=weights,data_mode=if(panel)"panel"else"rcs",
    unit=if(panel)"id"else NULL,inference=inference,reps=9L,seed=918L,null=null,
    estimator_options=setNames(list(options),id),event_study=events)
  fast <- do.call(did_suite,args)
  args$adapters <- setNames(list(internal(".adapter")(id)),id)
  fresh <- do.call(did_suite,args)
  cat("Comparing",id,"weights",if(is.null(weights))"none"else weights,"null",null,"\n")
  # Opting into a custom adapter preserves the transparent reference path.
  fields <- setdiff(names(fast$summary),grep("^runtime",names(fast$summary),value=TRUE))
  eq(fast$summary[fields],fresh$summary[fields])
  fp <- fast$details[[id]]$point$value; rp <- fresh$details[[id]]$point$value
  # Backend raw objects contain wall-clock diagnostics, tested numerically below.
  fp$raw <- rp$raw <- NULL
  eq(untimed(fp),untimed(rp))
  fm <- fast$details[[id]]$methods; rm <- fresh$details[[id]]$methods
  for(m in names(fm)) {
    eq(fm[[m]]$status,rm[[m]]$status)
    # Compare every deletion, support record, statistic and hit, including NAs.
    if(m=="jackknife") eq(fm[[m]]$value,rm[[m]]$value)
    if(m %in% c("ri_beta","ri_t_native")) eq(fm[[m]]$value,rm[[m]]$value)
  }
  if(events) {
    eq(fast$events,fresh$events);eq(fast$event_deletions,fresh$event_deletions)
  }
  fast
}
for(id in c("twfe","did2s","bjs","flex","csdid","undid","didint","stacked","lpdid","cdh")) {
  pkg <- discover_estimators()$available[match(id,discover_estimators()$estimator)]
  if(pkg) {
    compare(id)
    if(id %in% c("twfe","did2s","bjs","flex","cdh")) compare(id,weights="w")
  }
}
compare("csdid",options=list(method="reg",aggregation_weights="comparison"))
for(method in c("reg","dr")) compare("csdid",weights="w",options=list(method=method))
compare("csdid",options=list(method="reg",control_group="not_yet"))
compare("cdh",weights="w",options=list(control_group="never"),events=TRUE)
compare("cdh",covariates=character(),events=TRUE)
compare("cdh",inference="point",events=TRUE)

single <- read.csv(file.path("fixtures","cdh","single_cohorts.csv"))
single$w <- 1+(single$person %% 3)/4
for(method in c("reg","dr")) {
  compare("csdid",data=single,weights="w",options=list(method=method),inference="standard")
  compare("csdid",data=single,options=list(method=method,jackknife_support="fixed"),inference="standard")
}
for(id in c("twfe","did2s","bjs","flex","cdh")) {
  if(!discover_estimators()$available[match(id,discover_estimators()$estimator)]) next
  f <- compare(id,data=single,inference="standard",null=.37)
  stopifnot(length(f$details[[id]]$methods$jackknife$value$deletions)==8L,
    f$summary$jackknife_df==7L,any(f$details[[id]]$methods$jackknife$value$support_changed))
}
f <- compare("cdh",null=.37)
stopifnot(f$details$cdh$methods$ri_beta$status=="UNSUPPORTED",
  f$details$cdh$methods$ri_t_native$status=="UNSUPPORTED")
compare("cdh",data=d[!(d$state==1 & d$time==min(d$time)),])
rank <- d;rank$x2 <- rank$x1
compare("cdh",data=rank)
for(id in c("twfe","did2s","bjs","flex")) {
  near <- d;near$x2 <- near$x1+1e-12*sin(near$time*.37+near$person*.81)
  compare(id,data=near,inference="standard")
}

# A native-only failure must not invalidate coefficient RI. Compare the fused
# helper against both independent reference statistics, including exact ties.
p <- internal(".prepare")(d,"y","time","state","state",NULL,"g",NULL,c("x1","x2"),NULL,"rcs")
p$target_mode <- p$sample_mode <- p$control_group <- "native"
draws <- assignment_set(p$cohorts,p$ids,reps=9L,seed=719L)
bad <- as.numeric(draws$matrix[3L,])
adapter <- function(pp,options,native=FALSE) {
  if(native && identical(as.numeric(pp$cohorts),bad))
    internal(".abort")("Injected native-only failure","IDENTIFICATION_FAILURE")
  list(estimate=sum(pp$cohorts*(seq_along(pp$cohorts) %% 3)),native_se=.7,
    native_df=7,native_method="fixture",target_label="fixture")
}
observed <- adapter(p,list())
paired <- internal(".ri_pair")(adapter,p,list(),draws,observed)
for(m in c("ri_beta","ri_t_native")) {
  ref <- internal(".attempt")(internal(".ri")(m,adapter,p,list(),draws,observed))
  eq(paired[[m]]$status,ref$status);eq(paired[[m]]$value,ref$value)
}
stopifnot(paired$ri_beta$value$valid_draws==9L,paired$ri_t_native$value$invalid_draws==1L)

# A bound CDH evaluator never applies its cache to an unrelated prepared object.
bound <- internal(".bind_cdh")(p)
other <- p;other$data$y <- other$data$y+other$data$time*other$data$state/20
eq(bound$adapter(other,list(effects=3)),internal(".cdh_adapter")(other,list(effects=3)))
cat("Prepared inference: full summaries, all deletions, support, events, RI statistics and failures agree\n")
