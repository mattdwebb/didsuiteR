library(didsuiteR)
d <- read.csv(file.path("fixtures","cdh","single_cohorts.csv"))
f <- did_suite(d,"y","time","state",gvar="g",estimators="cdh",
    estimator_options=list(cdh=list(effects=3)))
info <- didsuite_diagnostics(f,print=FALSE)
stopifnot(info$summary$n_treated_clusters==2,info$summary$n_control_clusters==6,
  nrow(info$deletions)==8,any(nzchar(info$deletions$cohorts_removed)),
  any(info$deletions$support_changed),all(is.finite(info$deletions$estimate)))
if(requireNamespace("suitedidintR",quietly=TRUE)) {
 g <- did_suite(d,"y","time","state",gvar="g",estimators="didint")
 stopifnot(g$summary$native_status_code==2,g$summary$jackknife_status_code==0,
   g$summary$point_status_code==0)
}
bad <- function(...) stop("fixture runtime failure")
h <- did_suite(d,"y","time","state",gvar="g",estimators="twfe",adapters=list(twfe=bad))
stopifnot(h$summary$point_status_code==5,h$summary$native_status_code==5)
cat("PASS cluster/cohort/deletion diagnostics and unavailable-versus-failure status codes\n")
