# Run from the repository root after installing this suite and its pinned DID-INT backend.
args <- commandArgs(TRUE)
output <- if(length(args)) args[1] else "upstream-pinned"
dir.create(output,recursive=TRUE,showWarnings=FALSE)
library(didsuiteR)
if(!requireNamespace("suitedidintR",quietly=TRUE)) stop("Pinned DID-INT backend is required; no skipped numerical gate")
for(path in list.files("tests/fixtures",pattern="^PROVENANCE.json$",recursive=TRUE,full.names=TRUE)) {
  manifest <- jsonlite::fromJSON(path)
  for(file in names(manifest$sha256)) if(digest::digest(file=file.path(dirname(path),file),algo="sha256")!=manifest$sha256[[file]])
    stop("Fixture hash mismatch: ",file)
}
rows <- list()
record <- function(family,design,adjusted,effects,deletion,metric,actual,expected) {
  tol <- if(metric=="native_se")2e-10 else 2e-11
  gap <- abs(actual-expected)
  rows[[length(rows)+1L]] <<- data.frame(family,design,adjusted,effects,deletion,metric,actual,expected,
    absolute_gap=gap,tolerance=tol,status=if(is.finite(gap)&&gap<=tol)"PASS" else "MISMATCH")
}
ref <- read.csv("tests/fixtures/cdh/reference.csv")
for(design in unique(ref$design)) for(adjusted in 0:1) for(effects in 1:3) {
  d <- read.csv(paste0("tests/fixtures/cdh/",design,".csv"))
  block <- ref[ref$design==design & ref$adjusted==adjusted & ref$effects==effects,]
  for(i in seq_len(nrow(block))) {
    q <- block[i,]; sub <- if(q$deletion==0)d else d[d$state!=q$deletion,]
    f <- did_suite(sub,"y","time","state",gvar="g",estimators="cdh",
      covariates=if(adjusted)c("x1","x2")else character(),inference=if(q$deletion==0)"standard" else "native",
      estimator_options=list(cdh=list(effects=effects)))
    for(metric in c("estimate","native_se",if(q$deletion==0)"jackknife_se"))
      record("cdh",design,adjusted,effects,q$deletion,metric,f$summary[[metric]],q[[metric]])
  }
}
ref <- read.csv("tests/fixtures/didint_common/internal_jackknife.csv")
ref$adjusted <- as.logical(ref$adjusted)
for(design in unique(ref$design)) for(adjusted in c(FALSE,TRUE)) {
  block <- ref[ref$design==design & ref$adjusted==adjusted & ref$ccc=="int",]
  d <- read.csv(paste0("tests/fixtures/didint_common/",design,".csv"))
  f <- did_suite(d,"y","time","state",gvar="g",estimators="didint",inference="jackknife",
    covariates=if(adjusted)c("x1","x2") else character())
  for(i in seq_len(nrow(block))) {
    q <- block[i,]
    actual <- if(q$deletion==0)f$summary$estimate else f$details$didint$methods$jackknife$value$deletions[q$deletion]
    record("didint",design,as.integer(adjusted),0,q$deletion,"estimate",actual,q$estimate)
    if(q$deletion==0) record("didint",design,as.integer(adjusted),0,0,"jackknife_se",f$summary$jackknife_se,q$jackknife_se)
  }
}
diff <- do.call(rbind,rows)
utils::write.csv(diff,file.path(output,"numerical-diff.csv"),row.names=FALSE)
manifest <- list(values=nrow(diff),passed=sum(diff$status=="PASS"),status=if(all(diff$status=="PASS"))"PASS" else "MISMATCH",
  maximum_absolute_gap=max(diff$absolute_gap),R=R.version.string,suite=as.character(packageVersion("didsuiteR")),
  didint_backend=as.character(packageVersion("suitedidintR")),
  upstreams=lapply(c("cdh","didint_common"),function(id) jsonlite::fromJSON(paste0("tests/fixtures/",id,"/PROVENANCE.json"))),
  scope="Frozen official CDH Stata and DID-INT Julia numerical oracles; current upstream source is checked separately")
jsonlite::write_json(manifest,file.path(output,"status.json"),pretty=TRUE,auto_unbox=TRUE)
stopifnot(nrow(diff)==422L,all(diff$status=="PASS"))
cat("PASS: 422 pinned upstream numerical comparisons\n")
