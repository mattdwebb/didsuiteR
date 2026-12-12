# Named specifications retain the existing single-estimator numerical path.
.specification_hash <- function(key) digest::digest(key,algo="sha256")
.run_specifications <- function(base) {
  specs <- base$specifications; base$specifications <- NULL
  .require(is.list(specs) && length(specs)>0L && !is.null(names(specs)) &&
    all(nzchar(names(specs))) && !anyDuplicated(names(specs)),
    "Specifications must be a nonempty uniquely named list")
  allowed <- c("estimator","covariates","options","sample","weights")
  rows <- prepared <- arguments <- signatures <- structures <- buckets <- groups <- list()
  representatives <- character()
  for (name in names(specs)) {
    s <- specs[[name]]
    .require(is.list(s) && !is.null(names(s)) && !anyDuplicated(names(s)) &&
      all(names(s) %in% allowed),"Unknown or duplicate specification field")
    .require(is.character(s$estimator) && length(s$estimator)==1L,
      "Each specification needs one estimator")
    id <- .estimator_names(s$estimator)
    .require(id %in% .catalog()$estimator,"Unknown specification estimator")
    args <- base; args$estimators <- id
    if(!is.null(base$ri_checkpoint)) args$ri_checkpoint <- file.path(base$ri_checkpoint,
      paste0("spec-",digest::digest(charToRaw(name),algo="sha256",serialize=FALSE)))
    if (!is.null(s$covariates)) args$covariates <- s$covariates
    if (!is.null(s$weights)) args$weights <- s$weights
    options <- if (is.null(s$options)) base$estimator_options[[id]] else s$options
    if (is.null(options)) options <- list()
    args$estimator_options <- setNames(list(options),id)
    args$adapters <- base$adapters[intersect(names(base$adapters),id)]
    select <- if (is.null(s$sample)) rep(TRUE,nrow(base$data)) else s$sample
    .require(is.logical(select) && length(select)==nrow(base$data) && !anyNA(select),
      "Specification sample must be a nonmissing logical selector of input-row length")
    cols <- unique(c(args$outcome,args$time,args$cluster,args$assignment_unit,args$unit,
      args$gvar,args$treatment,args$covariates,args$weights))
    .require(all(cols %in% names(base$data)),"Specification column missing")
    select <- select & stats::complete.cases(base$data[cols])
    for (col in cols) if (is.numeric(base$data[[col]])) select <- select & is.finite(base$data[[col]])
    rows[[name]] <- which(select)
    args$data <- base$data[select,,drop=FALSE]
    p <- .prepare(args$data,args$outcome,args$time,args$cluster,args$assignment_unit,
      args$unit,args$gvar,args$treatment,args$covariates,args$weights,args$data_mode)
    prepared[[name]] <- p; arguments[[name]] <- args
    structures[[name]] <- list(estimator=id,rows=rows[[name]],ids=p$ids,cohorts=p$cohorts,
      assignment=as.character(p$data[[p$assignment_unit]]),cluster=as.character(p$data[[p$cluster]]),
      time=p$data[[p$time]])
    key <- .specification_hash(structures[[name]]); signatures[[name]] <- key
    candidates <- buckets[[key]]
    matched <- candidates[vapply(candidates,function(i)
      identical(structures[[name]],structures[[representatives[i]]]),logical(1))]
    if(length(matched)) groups[[name]] <- matched[1L] else {
      groups[[name]] <- length(representatives)+1L
      representatives <- c(representatives,name)
      buckets[[key]] <- c(candidates,groups[[name]])
    }
  }
  methods <- .methods(base$inference); hasri <- any(methods %in% c("ri_beta","ri_t_native"))
  supplied <- base$assignments
  if (hasri && !is.null(supplied) && is.matrix(supplied)) .require(
    length(unique(unlist(groups)))==1L,
    "A shared supplied matrix requires identical analysis samples and assignment histories; supply a named list otherwise")
  if (hasri && is.list(supplied) && !is.matrix(supplied)) .require(
    setequal(names(supplied),names(specs)),"Supplied assignment list must name every specification")
  cache <- list(); results <- list(); comparison <- list()
  for (name in names(specs)) {
    args <- arguments[[name]]; p <- prepared[[name]]; key <- signatures[[name]]; group <- groups[[name]]
    collision <- length(buckets[[key]])>1L
    group_label <- if(collision)paste0(key,"#",match(group,buckets[[key]]))else key
    if (hasri) {
      if (!is.null(supplied)) draws <- if (is.matrix(supplied)) supplied else supplied[[name]]
      else {
        if (length(cache)<group || is.null(cache[[group]])) {
          # Preserve ordinary streams. A colliding bucket uses a secondary
          # stream hash, but only full-structure equality authorizes reuse.
          stream_key <- if(collision)digest::digest(structures[[name]],algo="sha512")else key
          stream <- as.integer((as.double(base$seed)+strtoi(substr(stream_key,1L,7L),16L)) %% 2147483646)
          cache[[group]] <- assignment_set(p$cohorts,p$ids,reps=base$reps,seed=stream,exact=base$exact)$matrix
        }
        draws <- cache[[group]]
      }
      args$assignments <- draws
    }
    result <- do.call(did_suite,args)
    result$summary$model <- name
    result$summary$estimator_variant <- .variant(args$estimators,args$estimator_options[[args$estimators]])
    result$input$analysis_rows <- rows[[name]]
    result$input$analysis_signature <- key
    result$input$analysis_group <- group_label
    for(part in names(result$diagnostics)) if(nrow(result$diagnostics[[part]])) result$diagnostics[[part]]$model <- name
    if(!is.null(result$events) && nrow(result$events)) result$events$model <- name
    if(!is.null(result$event_status)) result$event_status$model <- name
    results[[name]] <- result
    first <- names(specs)[1L]; ref <- prepared[[first]]
    same <- identical(rows[[name]],rows[[first]]) && identical(p$ids,ref$ids) && identical(p$cohorts,ref$cohorts)
    shareable <- identical(group,groups[[first]])
    comparison[[name]] <- data.frame(model=name,nobs=nrow(p$data),
      nclusters=length(unique(p$data[[p$cluster]])),n_treated_clusters=sum(p$cohorts>0),
      n_control_clusters=sum(p$cohorts==0),cohorts=paste(sort(unique(p$cohorts[p$cohorts>0])),collapse=","),
      periods=paste(sort(unique(p$data[[p$time]])),collapse=","),
      rows_excluded=nrow(base$data)-nrow(p$data),same_analysis_as_first=same,
      row_overlap_with_first=length(intersect(rows[[name]],rows[[first]])),
      assignment_group=group_label,ri_shared=FALSE,
      ri_sharing_reason=if(!hasri)"RI not requested" else if(shareable)"identical estimator family, analysis rows and assignment histories" else
        "estimator family or analysis rows/cluster/cohort/time histories differ; independent reference assignments",
      internal_support_note="Analysis sample only; inspect each estimator's support diagnostics",stringsAsFactors=FALSE)
  }
  if (hasri) for (name in names(results)) comparison[[name]]$ri_shared <- any(vapply(setdiff(names(results),name),
    function(other) identical(groups[[name]],groups[[other]]) &&
      identical(results[[name]]$assignments$matrix,results[[other]]$assignments$matrix),logical(1)))
  details <- lapply(results,function(x)x$details[[1]])
  structure(list(summary=do.call(rbind,lapply(results,`[[`,"summary")),details=details,
    event_study=lapply(results,`[[`,"event_study"),assignments=lapply(results,`[[`,"assignments"),
    specifications=results,sample_comparison=do.call(rbind,comparison),
    events=do.call(rbind,lapply(results,`[[`,"events")),event_status=do.call(rbind,lapply(results,`[[`,"event_status")),
    event_deletions=lapply(results,function(x) if(length(x$event_deletions)) x$event_deletions[[1L]] else NULL),
    diagnostics=lapply(c("summary","methods","deletions"),function(part)
      do.call(rbind,lapply(results,function(x)x$diagnostics[[part]]))) |> setNames(c("summary","methods","deletions")),
    input=list(methods=methods,analysis_rows=rows),certification="LOCAL_VALIDATED_SCOPE"),class="didsuite_result")
}
.variant <- function(id,options) {
  if (id=="csdid") {
    method <- if(is.null(options$method))"dr" else options$method
    label <- switch(method,reg="RA",ra="RA",dr="DRIPW",dripw="DRIPW",toupper(method))
    paste0("CSDID-",label)
  } else
    if(id=="didint" && !is.null(options$ccc)) paste0("DID-INT-",options$ccc) else toupper(id)
}
