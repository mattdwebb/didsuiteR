# Only native dynamic estimators are exposed. Scalar ATTs are not event studies.
.event_rows <- function(id,f,p) {
  if(id=="cdh") {
    ev <- f$events
    ev$n_treated_clusters <- vapply(ev$event_time,function(h)
      length(unique(f$support$group[f$support$horizon==h+1])),integer(1))
    ev$native_df <- Inf
  } else if(id=="stacked") {
    ev <- f$event_study
    ev$n_treated_clusters <- vapply(ev$event_time,function(h)
      length(unique(f$stack$c[f$stack$e==h & f$stack$z==1])),integer(1))
    ev$native_df <- f$native_df
  } else {
    sorted <- p$data[order(p$data[[p$unit]],p$data[[p$time]]),,drop=FALSE]
    ev <- do.call(rbind,lapply(f$horizons,function(h) {
      rows <- h$sample_rows+1L
      treated <- if(length(rows)) rows[sorted$.didsuite_g[rows]>0 & sorted[[p$time]][rows]==sorted$.didsuite_g[rows]] else integer()
      data.frame(event_time=h$horizon,estimate=if(is.null(h$estimate))NA_real_ else h$estimate,
        native_se=if(is.null(h$native_se))NA_real_ else h$native_se,
        native_df=if(is.null(h$native_df)||is.na(h$native_df))Inf else h$native_df,
        n_treated_clusters=if(h$horizon==-1)NA_integer_ else length(unique(sorted[[p$cluster]][treated])))
    }))
  }
  ev[c("event_time","estimate","native_se","native_df","n_treated_clusters")]
}
.event_evaluate <- function(id,p,options,adapter,native=TRUE) {
  if(id=="lpdid") {
    .require(p$mode=="panel" && !is.null(p$unit),"LP-DiD event output requires genuine panel units","UNSUPPORTED")
    window <- p$event_window
    .require(length(window)==2L && all(is.finite(window)) && all(window==floor(window)) &&
      window[1]<=window[2] && window[2]>=0,"LP-DiD requires an ordered event window including post periods","UNSUPPORTED")
    # A pooled scalar may be undefined even when individual horizons are valid.
    return(do.call(rbind,lapply(seq(window[1],window[2]),function(h) {
      blank <- data.frame(event_time=h,estimate=if(h==-1)0 else NA_real_,native_se=NA_real_,
        native_df=NA_real_,n_treated_clusters=if(h==-1)NA_integer_ else 0L)
      if(h==-1) return(blank)
      one <- p;one$event_window <- if(h>=0)c(h,h) else c(h,0)
      result <- .attempt(.event_rows(id,adapter(one,options,native),one))
      if(result$status=="UNSUPPORTED") .require(FALSE,result$reason,"UNSUPPORTED")
      if(result$status!="PASS") return(blank)
      ev <- result$value[result$value$event_time==h,,drop=FALSE]
      if(nrow(ev))ev else blank
    })))
  }
  ev <- .event_rows(id,adapter(p,options,native),p)
  if(id=="cdh") {
    effects <- if(is.null(options$effects)) if(is.null(p$event_window))1L else p$event_window[2]+1L else options$effects
    grid <- seq_len(effects)-1L
    ev <- ev[match(grid,ev$event_time),,drop=FALSE]
    ev$event_time <- grid
    ev$n_treated_clusters[is.na(ev$n_treated_clusters)] <- 0L
  }
  ev
}
.add_events <- function(x,p,options,adapters,level) {
  events <- status <- deletions <- list()
  for(id in x$summary$estimator) {
    if(!id %in% c("cdh","stacked","lpdid")) {
      status[[id]] <- data.frame(model=id,estimator=id,status="UNSUPPORTED",reason="No certified dynamic output for this adapter")
      next
    }
    pp <- p; op <- options[[id]]; if(is.null(op)) op <- list()
    if("event_window" %in% names(op)) {pp$event_window <- op$event_window;op$event_window <- NULL}
    if("control_group" %in% names(op)) {pp$control_group <- op$control_group;op$control_group <- NULL}
    adapter <- if(id %in% names(adapters)) adapters[[id]] else .adapter(id)
    if(id=="cdh" && !id %in% names(adapters)) {
      bound <- .bind_cdh(pp); pp <- bound$prepared; adapter <- bound$adapter
    } else if(!id %in% names(adapters) && id!="lpdid") {
      bound <- .bind_prepared_backend(id,pp)
      if(!is.null(bound)){pp <- bound$prepared;adapter <- bound$adapter}
    }
    full <- .attempt(.event_evaluate(id,pp,op,adapter,TRUE))
    if(full$status!="PASS") {
      status[[id]] <- data.frame(model=id,estimator=id,status=full$status,reason=full$reason);next
    }
    ev <- full$value
    ids <- .ids(pp$data[[pp$cluster]]); G <- length(ids)
    del <- matrix(NA_real_,G,nrow(ev),dimnames=list(ids,as.character(ev$event_time)))
    for(i in seq_along(ids)) {
      reduced <- pp; reduced$data <- pp$data[as.character(pp$data[[pp$cluster]])!=ids[i],,drop=FALSE]
      reduced$cluster_deletion <- TRUE
      reduced$.inference_internal <- TRUE
      reduced$.deleted_clusters <- ids[i]
      if(!is.null(pp$.cdh_owner)) reduced$.active_cdh_ids <- ids[-i]
      d <- .attempt(.event_evaluate(id,reduced,op,adapter,FALSE))
      if(d$status=="PASS") del[i,] <- d$value$estimate[match(ev$event_time,d$value$event_time)]
    }
    ev$jackknife_se <- vapply(seq_len(nrow(ev)),function(j) {
      if(G<2L || !is.finite(ev$estimate[j]) || !all(is.finite(del[,j]))) return(NA_real_)
      se <- sqrt((G-1)/G*sum((del[,j]-mean(del[,j]))^2))
      floor <- 64*.Machine$double.eps*max(1,abs(ev$estimate[j]),abs(del[,j]))
      if(is.finite(se) && se>floor)se else NA_real_
    },numeric(1))
    ev$native_se[!is.finite(ev$native_se) | ev$native_se<=0] <- NA_real_
    ev$jackknife_df <- G-1L
    ev$native_ll <- ev$estimate-stats::qt((1+level)/2,ev$native_df)*ev$native_se
    ev$native_ul <- ev$estimate+stats::qt((1+level)/2,ev$native_df)*ev$native_se
    ev$jackknife_ll <- ev$estimate-stats::qt((1+level)/2,ev$jackknife_df)*ev$jackknife_se
    ev$jackknife_ul <- ev$estimate+stats::qt((1+level)/2,ev$jackknife_df)*ev$jackknife_se
    reference <- id %in% c("stacked","lpdid") & ev$event_time==-1
    ev$status <- ifelse(reference,3L,ifelse(!is.finite(ev$estimate),1L,
      ifelse(!is.finite(ev$native_se)|!is.finite(ev$jackknife_se),2L,0L)))
    ev$native_ll[reference] <- ev$native_ul[reference] <- NA_real_
    ev$jackknife_ll[reference] <- ev$jackknife_ul[reference] <- NA_real_
    ev$model <- ev$estimator <- id; ev$confidence_level <- level
    events[[id]] <- ev; deletions[[id]] <- del
    status[[id]] <- data.frame(model=id,estimator=id,status=if(all(ev$status %in% c(0L,3L)))"PASS"else"PARTIAL",
      reason="Pointwise intervals; every input cluster deletion retained; unavailable horizons remain explicit")
  }
  x$events <- if(length(events))do.call(rbind,events) else data.frame()
  x$event_deletions <- deletions; x$event_status <- do.call(rbind,status);x
}
plot_events <- function(x,model=NULL,ci_method=c("native","jackknife"),file=NULL,...) {
  .require(inherits(x,"didsuite_result") && !is.null(x$events) && nrow(x$events)>0,
    "Request event_study=TRUE for a supported dynamic estimator first")
  ci_method <- match.arg(ci_method)
  if(is.null(model)) {
    .require(length(unique(x$events$model))==1L,"Select one model for the event-study plot")
    model <- unique(x$events$model)
  }
  ev <- x$events[x$events$model==model,,drop=FALSE]
  .require(nrow(ev)>0,"Unknown event-study model")
  if(!is.null(file)) {
    if(grepl("[.]pdf$",file,ignore.case=TRUE)) grDevices::pdf(file,width=8,height=5) else
      grDevices::png(file,width=1200,height=750,res=150)
    on.exit(grDevices::dev.off(),add=TRUE)
  }
  lo <- ev[[paste0(ci_method,"_ll")]]; hi <- ev[[paste0(ci_method,"_ul")]]
  ylim <- range(c(lo,hi,ev$estimate,0),finite=TRUE)
  if(diff(ylim)==0) ylim <- ylim+c(-1,1)
  ylim <- ylim+c(-.12,.18)*diff(ylim)
  graphics::plot(ev$event_time,ev$estimate,xlab="Periods relative to adoption",ylab="Estimated treatment effect",
    ylim=ylim,type="b",pch=19,col="#225588",...)
  ok <- is.finite(lo)&is.finite(hi)
  graphics::segments(ev$event_time[ok],lo[ok],ev$event_time[ok],hi[ok],col="#225588")
  graphics::abline(h=0,lty=2,col="gray50")
  graphics::text(ev$event_time,rep(ylim[2],nrow(ev)),labels=paste0("n=",ifelse(is.na(ev$n_treated_clusters),"N/A",ev$n_treated_clusters)),pos=1,cex=.8)
  graphics::mtext(paste0(model,": ",100*ev$confidence_level[1],"% pointwise ",ci_method,
    " CIs; n = contributing treated clusters"),side=3,line=.4,cex=.8)
  invisible(ev)
}
