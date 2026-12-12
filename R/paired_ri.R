# Built-in adapters share point estimates between native and point requests.
# Evaluate both reference statistics together, retaining separate failures.
# User-supplied adapters keep the independent reference path in .ri.
.ri_pair <- function(adapter,p,options,draws,observed,methods=c("ri_beta","ri_t_native"),jobs=NULL) {
  start <- proc.time()[[3L]]
  pair <- function(pp,native=TRUE) {
    pp$.inference_internal <- TRUE
    n <- if(native) .attempt(adapter(pp,options,TRUE)) else NULL
    f <- if(native && n$status=="PASS") n else .attempt(adapter(pp,options,FALSE))
    coefficient <- .attempt({
      .require(f$status=="PASS",f$reason,f$status)
      if(identical(observed$jackknife_support,"fixed") && !is.null(observed$support))
        .require(identical(f$value$support,observed$support),
          "Assignment changes estimand support","IDENTIFICATION_FAILURE")
      f$value$estimate
    })
    studentized <- if(!native) NULL else .attempt({
      .require(coefficient$status=="PASS",coefficient$reason,coefficient$status)
      .require(n$status=="PASS",n$reason,n$status)
      fit <- n$value
      .require(length(fit$native_se)==1L && is.finite(fit$native_se) && fit$native_se>0,
        "Native variance unavailable or zero","IDENTIFICATION_FAILURE")
      .require(length(fit$native_df)==1L && !is.na(fit$native_df) && fit$native_df>0,
        "Native reference degrees of freedom unavailable","UNSUPPORTED")
      fit$estimate/fit$native_se
    })
    list(ri_beta=coefficient,ri_t_native=studentized)
  }
  obs <- pair(p,native="ri_t_native" %in% methods)[methods]
  active <- vapply(obs,function(x)x$status=="PASS",logical(1))
  values <- setNames(lapply(methods,function(x)rep(NA_real_,nrow(draws$matrix))),methods)
  failures <- setNames(lapply(methods,function(x)rep("",nrow(draws$matrix))),methods)
  evaluated <- if(any(active)) .ri_jobs(function(i)
    pair(.reassign(p,draws$matrix[i,]),native=isTRUE(active["ri_t_native"])),nrow(draws$matrix),jobs) else list()
  if(any(active)) for(i in seq_len(nrow(draws$matrix))) {
    got <- evaluated[[i]]
    for(m in methods[active]) {
      if(got[[m]]$status=="PASS") values[[m]][i] <- got[[m]]$value else
        failures[[m]][i] <- got[[m]]$reason
    }
  }
  out <- obs
  for(m in methods[active]) {
    v <- values[[m]]; ok <- is.finite(v); o <- obs[[m]]$value
    hits <- ifelse(ok,abs(v)>=abs(o)-64*.Machine$double.eps*pmax(1,abs(v),abs(o)),NA)
    value <- list(p=if(all(ok))(1+sum(hits))/(length(v)+1) else NA_real_,
      statistic=o,statistics=v,hit_indicators=hits,hits=sum(hits,na.rm=TRUE),
      draws=length(v),valid_draws=sum(ok),invalid_draws=sum(!ok),failures=failures[[m]],
      status=if(all(ok))"PASS" else "IDENTIFICATION_FAILURE")
    out[[m]] <- list(status="PASS",value=value,reason="")
  }
  # Shared work is charged once to coefficient RI; the total remains measured.
  for(m in methods) out[[m]]$elapsed <- 0
  out[[methods[1L]]]$elapsed <- unname(proc.time()[[3L]]-start)
  out
}
