library(didsuiteR)
d <- read.csv(file.path("fixtures","cdh","staggered.csv"))
f <- did_suite(d,"y","time","state",gvar="g",estimators="cdh",level=.9)
s <- f$summary
stopifnot(abs(s$native_ci_lower-(s$estimate-qnorm(.95)*s$native_se))<1e-13,
  abs(s$jackknife_ci_upper-(s$estimate+qt(.95,7)*s$jackknife_se))<1e-13)
f$summary$model <- "ATT_a&b|c"
for(format in c("latex","markdown")) {
  file <- tempfile(); export_results(f,file,format)
  text <- paste(readLines(file),collapse="\n")
  stopifnot(grepl("Native-studentized RI",text,fixed=TRUE),grepl("Jackknife",text,fixed=TRUE),
    grepl("90",text,fixed=TRUE),grepl("CDH average total effect",text,fixed=TRUE))
  if(format=="latex") stopifnot(grepl("\\toprule",text,fixed=TRUE),grepl("ATT\\_a\\&b|c",text,fixed=TRUE))
  else stopifnot(grepl("ATT_a&b\\|c",text,fixed=TRUE))
  fail <- tryCatch(export_results(f,file,format),error=identity)
  stopifnot(inherits(fail,"error")); export_results(f,file,format,replace=TRUE)
  unlink(file)
}
print(f); print(f,full=TRUE)
cat("PASS confidence distributions, compact/full print, publication exports and escaping\n")
