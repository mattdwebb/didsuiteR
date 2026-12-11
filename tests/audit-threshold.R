library(didsuiteR)
p <- list(data=data.frame(cluster=1:6,.didsuite_g=c(3,3,3,0,0,0)),cluster='cluster')
adapter <- function(pp,options,native) list(estimate=1+sum(pp$data$cluster)*1e-16)
err <- didsuiteR:::.jack(adapter,p,list(),list(estimate=1),0)
stopifnot(err$status=='IDENTIFICATION_FAILURE',grepl('Zero jackknife variance',err$failures),
          length(err$deletions)==6,nrow(err$support_details)==6,all(is.finite(err$deletions)))
cat('DIDSUITE_AUDIT_THRESHOLD_PASS\n')
