library(didsuiteR)
ns <- asNamespace("didsuiteR")
internal <- function(name)get(name,ns)
context <- list(workers=1L,checkpoint=tempfile("ri-jobs-"),resume=TRUE,progress=FALSE,
  label="fixture",manifest=charToRaw("exact fixture and software identity"),fingerprint="test-identity",block_size=3L)
evaluate <- function(i)list(beta=list(status="PASS",value=if(i==2L)NA_real_ else i/7,reason=""),
  native=list(status=if(i==3L)"IDENTIFICATION_FAILURE"else"PASS",value=if(i==3L)NULL else -i*.21,
    reason=if(i==3L)"injected native failure"else""))
set.seed(512);before <- .Random.seed
serial <- internal(".ri_jobs")(evaluate,7L,context)
stopifnot(identical(before,.Random.seed))
context$workers <- 2L
resumed <- internal(".ri_jobs")(function(i)stop("completed job must not rerun"),7L,context)
stopifnot(identical(serial,resumed))
# Remove one completed block to simulate interruption; rerun only its indices.
generation <- list.dirs(context$checkpoint,recursive=FALSE,full.names=TRUE)
unlink(file.path(generation,"block-000000004-000000006.json"))
restarted <- internal(".ri_jobs")(evaluate,7L,context)
stopifnot(identical(serial,restarted),identical(before,.Random.seed))
context$resume <- FALSE
parallel <- internal(".ri_jobs")(evaluate,7L,context)
stopifnot(identical(serial,parallel),length(list.dirs(context$checkpoint,recursive=FALSE))==2L)
context$resume <- TRUE;context$manifest <- charToRaw("changed outcomes")
stopifnot(inherits(try(internal(".ri_jobs")(evaluate,7L,context),silent=TRUE),"try-error"))
context$manifest <- charToRaw("exact fixture and software identity")
generation <- tail(sort(list.dirs(context$checkpoint,recursive=FALSE)),1L)
block <- file.path(generation,"block-000000001-000000003.json")
contents <- readLines(block,warn=FALSE);writeLines(sub("test-identity","wrong-identity",contents),block)
stopifnot(inherits(try(internal(".ri_jobs")(evaluate,7L,context),silent=TRUE),"try-error"))
# A concurrent writer is rejected before selecting a generation.
stopifnot(dir.create(file.path(context$checkpoint,"writer.lock")))
stopifnot(inherits(try(internal(".ri_jobs")(evaluate,7L,context),silent=TRUE),"try-error"))
unlink(context$checkpoint,recursive=TRUE)
cat("PASS exact checkpoint records, failures, parallel order, restart, identity, corruption, writer lock, RNG\n")

# Normal public command: real estimation, not only the worker engine.
d <- read.csv(file.path("fixtures","cdh","weighted.csv"))
args <- list(data=d,outcome="y",time="time",cluster="state",gvar="g",estimators="cdh",
  covariates=c("x1","x2"),inference=c("ri_beta","ri_t_native"),reps=7L,seed=918L,
  estimator_options=list(cdh=list(effects=3L)))
one <- do.call(did_suite,args)
stopifnot(inherits(try(do.call(did_suite,c(args,list(ri_workers=26L))),silent=TRUE),"try-error"))
directory <- tempfile("cdh-ri-")
two <- do.call(did_suite,c(args,list(ri_workers=2L,ri_checkpoint=directory)))
again <- do.call(did_suite,c(args,list(ri_workers=1L,ri_checkpoint=directory)))
for(method in c("ri_beta","ri_t_native")) {
  a <- one$details$cdh$methods[[method]]$value
  b <- two$details$cdh$methods[[method]]$value
  c <- again$details$cdh$methods[[method]]$value
  stopifnot(isTRUE(all.equal(a,b,tolerance=2e-10)),identical(b,c))
}
args$data$y <- args$data$y+.001
stopifnot(inherits(try(do.call(did_suite,c(args,list(ri_checkpoint=directory))),silent=TRUE),"try-error"))
unlink(directory,recursive=TRUE)
cat("PASS serial/parallel/resumed normal CDH command and exact-data invalidation\n")
