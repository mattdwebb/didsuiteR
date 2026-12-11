library(didsuiteR)
if(requireNamespace("suitedidintR",quietly=TRUE)) {
  base <- file.path("fixtures","didint_common")
  ref <- read.csv(file.path(base,"internal_jackknife.csv"))
  ref$adjusted <- as.logical(ref$adjusted); stopifnot(!anyNA(ref$adjusted))
  for(design in c("common","common_sparse","single_cohorts")) for(adjusted in c(FALSE,TRUE)) {
    d <- read.csv(file.path(base,paste0(design,".csv")))
    expected <- ref[ref$design==design & ref$adjusted==adjusted & ref$ccc=="int",]
    stopifnot(nrow(expected)==9)
    f <- did_suite(d,"y","time","state",gvar="g",estimators="didint",
      covariates=if(adjusted)c("x1","x2")else character(),inference="jackknife")
    row <- f$summary[1,]; jk <- f$details$didint$methods$jackknife$value
    stopifnot(length(jk$deletions)==8)
    stopifnot(row$status=="PASS",abs(row$estimate-expected$estimate[expected$deletion==0])<2e-11,
      abs(row$jackknife_se-expected$jackknife_se[expected$deletion==0])<2e-11,
      row$jackknife_df==7,max(abs(jk$deletions-expected$estimate[expected$deletion>0]))<2e-11)
  }
  d <- read.csv(file.path(base,"common.csv"))
  draws <- as.matrix(read.csv(file.path(base,"common_assignments.csv"),header=FALSE)); colnames(draws)<-NULL
  f <- did_suite(d,"y","time","state",gvar="g",estimators="didint",covariates=c("x1","x2"),
    inference="ri_beta",assignments=draws)
  expected <- read.csv(file.path(base,"common_ri.csv"))
  summary <- read.csv(file.path(base,"common_ri_summary.csv"))
  expected$adjusted <- as.logical(expected$adjusted); summary$adjusted <- as.logical(summary$adjusted)
  stopifnot(sum(expected$adjusted & expected$draw>0)==19,
    length(f$details$didint$methods$ri_beta$value$statistics)==19)
  stopifnot(max(abs(f$details$didint$methods$ri_beta$value$statistics-expected$estimate[expected$adjusted & expected$draw>0]))<2e-11,
    f$summary$ri_beta_p==summary$p_value[summary$adjusted])
  cat("PASS suite common-adoption and surviving-staggered deletions; RI draws\n")
}
