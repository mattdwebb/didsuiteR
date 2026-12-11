.support_keys <- function(support) {
  if(is.null(support)) return(NULL)
  if(is.data.frame(support) || is.matrix(support)) {
    keys <- intersect(c("cluster","state","group","g","cohort","t","time","horizon","event_time"),colnames(support))
    if(!length(keys)) return(NULL)
    return(apply(as.data.frame(support)[keys],1,paste,collapse=":"))
  }
  as.character(support)
}
.method_code <- function(status,method,id,point_ok) {
  if(is.null(status)) return(1L)
  if(status=="PASS") return(0L)
  if(status=="UNSUPPORTED" && point_ok && method %in% c("native","ri_t_native") && id %in% c("undid","didint")) return(2L)
  if(status=="UNSUPPORTED") return(3L)
  if(status=="IDENTIFICATION_FAILURE") return(4L)
  5L
}
.diagnostic_result <- function(x,p,requested) {
  labels <- c("PASS","NOT_REQUESTED","NATIVE_UNAVAILABLE","UNSUPPORTED","IDENTIFICATION_FAILURE","NUMERICAL_FAILURE")
  methods <- list(); deletions <- list()
  s <- x$summary
  s$n_control_clusters <- length(unique(p$data[[p$cluster]][p$data$.didsuite_g==0]))
  s$n_treated_clusters <- length(unique(p$data[[p$cluster]][p$data$.didsuite_g>0]))
  s$supported_periods <- paste(sort(unique(p$data[[p$time]])),collapse=",")
  for(i in seq_len(nrow(s))) {
    id <- s$estimator[i]; detail <- x$details[[id]]; point_ok <- detail$point$status=="PASS"
    for(method in c("point","native","jackknife","ri_beta","ri_t_native")) {
      rec <- if(method=="point")detail$point else detail$methods[[method]]
      code <- .method_code(rec$status,method,id,point_ok)
      if(method!="point" && method %in% requested && !point_ok) code <- .method_code(detail$point$status,method,id,FALSE)
      s[[paste0(method,"_status_code")]][i] <- code
      s[[paste0(method,"_status")]][i] <- labels[code+1L]
      reason <- if(is.null(rec$reason))"" else rec$reason
      methods[[length(methods)+1L]] <- data.frame(model=id,estimator=id,method=method,code=code,
        status=labels[code+1L],reason=reason,stringsAsFactors=FALSE)
    }
    del <- detail$methods$jackknife$value$support_details
    if(!is.null(del)) { del$model <- id; del$estimator <- id; deletions[[id]] <- del }
  }
  summary <- s[c("model","estimator","nobs","nclusters","n_treated_clusters","n_control_clusters","cohorts_used","supported_periods")]
  summary$period_scope <- "analysis periods; estimator internal target support is recorded separately"
  x$summary <- s
  x$diagnostics <- list(summary=summary,methods=do.call(rbind,methods),
    deletions=if(length(deletions))do.call(rbind,deletions) else data.frame())
  x
}
didsuite_diagnostics <- function(x,print=TRUE) {
  .require(inherits(x,"didsuite_result"),"Expected didsuite_result")
  if(print) {
    print(x$diagnostics$summary,row.names=FALSE)
    bad <- x$diagnostics$methods[!x$diagnostics$methods$code %in% c(0L,1L),,drop=FALSE]
    if(nrow(bad)) print(bad,row.names=FALSE)
    if(nrow(x$diagnostics$deletions)) {
      d <- x$diagnostics$deletions
      changed <- d[d$support_changed | d$status!="PASS",,drop=FALSE]
      if(nrow(changed)) print(changed,row.names=FALSE)
    }
  }
  invisible(x$diagnostics)
}
