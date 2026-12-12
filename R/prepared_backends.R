.bind_prepared_backend <- function(id,p) {
  if(id %in% c("twfe","did2s","bjs","flex"))return(.bind_linear_backend(id,p))
  if(id=="csdid")return(.bind_csdid_backend(p))
  if(!id %in% c("undid","didint","lpdid","stacked"))return(NULL)
  package <- .catalog()$package[match(id,.catalog()$estimator)]
  if(!requireNamespace(package,quietly=TRUE))return(NULL)
  api <- paste0(c("prepare_","evaluate_"),id)
  if(!all(api %in% getNamespaceExports(package)))return(NULL)
  prepare <- getExportedValue(package,api[1L]);evaluate <- getExportedValue(package,api[2L])
  owner <- new.env(parent=emptyenv());p$.prepared_owner <- owner
  original <- p;cache <- NULL;fresh <- .adapter(id)
  adapter <- function(pp,options,native=FALSE) {
    if(!identical(pp$.prepared_owner,owner))return(fresh(pp,options,native))
    pp$.backend_fun <- function(...) {
      args <- list(...)
      if(is.null(cache)) {
        args$inference <- NULL
        cache <<- do.call(prepare,args)
      }
      ids <- if(id %in% c("undid","didint"))cache$z$states else
        if(id=="lpdid")sort(unique(cache$data$.c))else sort(unique(cache$data$c))
      assignment <- unname(pp$cohorts[as.character(ids)])
      if(id=="stacked")assignment[assignment==0] <- Inf
      omit <- pp$.deleted_clusters
      if(isTRUE(pp$cluster_deletion) && is.null(omit))
        omit <- setdiff(original$ids,.ids(pp$data[[pp$cluster]]))
      call <- list(prepared=cache,assignment=assignment,omit=omit)
      if(id=="lpdid") {
        call$native <- native || !isTRUE(pp$.inference_internal)
        call$horizons <- !isTRUE(pp$.inference_internal)
      }
      if(id=="stacked") {
        call$native <- native;call$details <- !isTRUE(pp$.inference_internal)
      }
      do.call(evaluate,call)
    }
    fresh(pp,options,native)
  }
  list(prepared=p,adapter=adapter)
}

.bind_csdid_backend <- function(p) {
  package <- "fastrcsdid"
  if(!requireNamespace(package,quietly=TRUE) ||
    !"fit_csdid_moments_point" %in% getNamespaceExports(package))return(NULL)
  owner <- new.env(parent=emptyenv());p$.prepared_owner <- owner
  original <- getExportedValue(package,"fast_csdid");cache <- NULL;fresh <- .adapter("csdid")
  adapter <- function(pp,options,native=FALSE) {
    if(!identical(pp$.prepared_owner,owner))return(fresh(pp,options,native))
    pp$.backend_fun <- function(...) {
      args <- list(...)
      if(is.null(cache)) {full <- do.call(original,args);cache <<- full$moments;return(full)}
      if(isTRUE(pp$cluster_deletion))return(do.call(original,args))
      moments <- cache
      a <- unname(pp$cohorts[as.character(moments$regions)])
      normalized <- ifelse(a==0,Inf,a)
      moments$assignment_raw <- a;moments$assignment <- normalized
      if(!is.null(moments$regression_data))moments$regression_data$assignment <- normalized[moments$regression_data$region_index]
      if(!is.null(moments$influence_data))moments$influence_data$assignment <- normalized[moments$influence_data$region_index]
      evaluate <- getExportedValue(package,if(native||!isTRUE(pp$.inference_internal))
        "fit_csdid_moments"else"fit_csdid_moments_point")
      do.call(evaluate,c(list(moments=moments),args[c("control_group","aggregation","inference","est_method","ps_fit")]))
    }
    fresh(pp,options,native)
  }
  list(prepared=p,adapter=adapter)
}

.linear_inputs <- function(id,p) {
  package <- .catalog()$package[match(id,.catalog()$estimator)]
  if(!requireNamespace(package,quietly=TRUE)||as.character(utils::packageVersion(package))!="0.1.0")return(NULL)
  ns <- asNamespace(package)
  if(!exists(".prepare",ns,inherits=FALSE)||!exists(".fit",ns,inherits=FALSE))return(NULL)
  prepare <- get(".prepare",ns);evaluate <- get(".fit",ns)
  if(!identical(names(formals(evaluate)),c("p","a","omit","native")))return(NULL)
  columns <- unique(c(p$outcome,p$time,p$cluster,".didsuite_g",p$covariates,p$weights,p$unit))
  key <- list(data=p$data[columns],outcome=p$outcome,time=p$time,cluster=p$cluster,
    covariates=p$covariates,weights=p$weights,unit=p$unit,mode=p$mode,
    prepare_formals=formals(prepare),prepare_body=body(prepare))
  shared <- p$.shared_linear
  entries <- if(is.null(shared))list()else shared$entries
  found <- which(vapply(entries,function(entry)identical(entry$key,key),logical(1)))
  if(length(found))frozen <- entries[[found[1L]]]$data else {
    frozen <- prepare(p$data,p$outcome,p$time,p$cluster,NULL,".didsuite_g",p$covariates,p$weights,p$unit,p$mode)
    if(!is.null(shared))shared$entries <- c(entries,list(list(key=key,data=frozen)))
  }
  list(data=frozen,evaluate=evaluate)
}
.bind_linear_backend <- function(id,p) {
  package <- .catalog()$package[match(id,.catalog()$estimator)]
  if(!requireNamespace(package,quietly=TRUE)||as.character(utils::packageVersion(package))!="0.1.0")return(NULL)
  # A persistent mutable FLEX design can change numerical rank decisions near
  # collinearity. Keep fresh preparation there until that route is certified.
  if(id=="flex")return(NULL)
  owner <- new.env(parent=emptyenv());p$.prepared_owner <- owner
  original <- p;compiled <- NULL;fresh <- .adapter(id)
  adapter <- function(pp,options,native=FALSE) {
    if(!identical(pp$.prepared_owner,owner)||!isTRUE(pp$.inference_internal))return(fresh(pp,options,native))
    if(is.null(compiled))compiled <<- .linear_inputs(id,original)
    if(is.null(compiled)) {
      pp$.prepared_owner <- NULL
      pp <- .reassign(pp,unname(pp$cohorts[pp$ids]))
      return(fresh(pp,options,native))
    }
    pp$.backend_fun <- function(...) {
      z <- compiled$data;a <- unname(pp$cohorts[as.character(z$ids)])
      omit <- if(is.null(pp$.deleted_clusters))NULL else match(pp$.deleted_clusters,as.character(z$ids))
      f <- compiled$evaluate(z,a,omit=omit,native=native)
      if(native).require(is.finite(f$se)&&f$se>0,"NUMERICAL_FAILURE: zero native variance","NUMERICAL_FAILURE")
      G <- length(z$ids)-length(omit)
      list(estimate=f$estimate,native_se=if(native)f$se else NA_real_,
        native_df=if(id %in% c("twfe","flex"))G-1 else Inf,
        target_label=if(id=="twfe")"TWFE coefficient"else if(id=="flex")"Historical state-group FLEX ATT"else"Treated-observation weighted ATT")
    }
    fresh(pp,options,native)
  }
  list(prepared=p,adapter=adapter)
}
