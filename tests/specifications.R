library(didsuiteR)
d <- read.csv(file.path("fixtures","cdh","staggered.csv"))
specs <- list(plain=list(estimator="cdh",covariates=character(),options=list(effects=2)),
              adjusted=list(estimator="dch",covariates=c("x1","x2"),options=list(effects=2)))
set.seed(2026); before <- .Random.seed
f <- did_suite(d,"y","time","state",gvar="g",specifications=specs,inference="full",reps=9,seed=32)
stopifnot(identical(before,.Random.seed),all(f$summary$status=="PASS"),
    all(f$sample_comparison$ri_shared),identical(f$assignments$plain$matrix,f$assignments$adjusted$matrix))
g <- did_suite(d,"y","time","state",gvar="g",specifications=rev(specs),inference="full",reps=9,seed=32)
stopifnot(identical(f$assignments$plain$matrix,g$assignments$plain$matrix))
d$x1[1] <- NA_real_
h <- did_suite(d,"y","time","state",gvar="g",specifications=specs,inference="ri_beta",reps=9,seed=32)
stopifnot(h$sample_comparison$rows_excluded[1]==0,h$sample_comparison$rows_excluded[2]==1,
  !any(h$sample_comparison$ri_shared),!h$sample_comparison$same_analysis_as_first[2],
  all(h$summary$status=="PASS"))
bad <- tryCatch(did_suite(d,"y","time","state",gvar="g",covariates="x1",estimators="cdh"),error=identity)
stopifnot(inherits(bad,"error"))
bad <- tryCatch(did_suite(d,"y","time","state",gvar="g",specifications=specs,
    inference="ri_beta",assignments=f$assignments$plain$matrix),error=identity)
stopifnot(inherits(bad,"error"))
cat("PASS named specifications, exact sample comparison, shared/independent deterministic RI\n")
if(requireNamespace("fastrcsdid",quietly=TRUE)) {
  d <- read.csv(file.path("fixtures","cdh","weighted.csv"))
  a <- as.matrix(read.csv(file.path("fixtures","cdh","assignments.csv"),header=FALSE));colnames(a)<-NULL
  models <- list(RA=list(estimator="csdid",options=list(method="reg")),
    DRIPW=list(estimator="csdid",options=list(method="dripw")),CDH=list(estimator="cdh",options=list(effects=3)))
  fit <- did_suite(d,"y","time","state",gvar="g",covariates=c("x1","x2"),
    specifications=models,inference="full",assignments=list(RA=a,DRIPW=a,CDH=a))
  stopifnot(all(fit$summary$status=="PASS"),all(fit$sample_comparison$same_analysis_as_first),
    identical(fit$assignments$RA$matrix,fit$assignments$DRIPW$matrix),
    all(fit$sample_comparison$ri_shared[1:2]),!fit$sample_comparison$ri_shared[3])
}

# Hashes select short buckets; full structures determine cache identity.
local({
  original_hash <- getFromNamespace(".specification_hash","didsuiteR")
  assignInNamespace(".specification_hash",function(key) paste(rep("a",64),collapse=""),ns="didsuiteR")
  on.exit(assignInNamespace(".specification_hash",original_hash,ns="didsuiteR"),add=TRUE)
  d <- read.csv(file.path("fixtures","cdh","weighted.csv"));d$x1[1L] <- NA_real_
  specs <- list(plain=list(estimator="cdh",covariates=character(),options=list(effects=2)),
    adjusted=list(estimator="cdh",covariates=c("x1","x2"),options=list(effects=2)),
    duplicate=list(estimator="cdh",covariates=character(),options=list(effects=2)))
  f <- did_suite(d,"y","time","state",gvar="g",specifications=specs,inference="full",reps=19,seed=32)
  stopifnot(all(f$summary$status=="PASS"),length(unique(f$sample_comparison$nclusters))==1L,
    f$sample_comparison$rows_excluded[2L]==1L,
    identical(f$assignments$plain$matrix,f$assignments$duplicate$matrix),
    !identical(f$assignments$plain$matrix,f$assignments$adjusted$matrix),
    identical(f$sample_comparison$ri_shared,c(TRUE,FALSE,TRUE)),
    length(unique(f$sample_comparison$assignment_group))==2L)
  reversed <- did_suite(d,"y","time","state",gvar="g",specifications=rev(specs),inference="full",reps=19,seed=32)
  stopifnot(identical(f$assignments$plain$matrix,reversed$assignments$plain$matrix),
    identical(f$assignments$adjusted$matrix,reversed$assignments$adjusted$matrix))
  bad <- tryCatch(did_suite(d,"y","time","state",gvar="g",specifications=specs,
    inference="ri_beta",assignments=f$assignments$plain$matrix),error=identity)
  stopifnot(inherits(bad,"error"),grepl("identical analysis samples",conditionMessage(bad)))
})
cat("PASS exact full-structure cache identity and supplied-matrix rejection under forced hash collisions\n")
