# The audited 0.1.0 linear backends already provide exact physical-deletion
# evaluation of prepared observation arrays. Use that same numerical routine;
# retain the harness's all-cluster failure and support diagnostics. Future
# backend versions and user-supplied adapters use fresh-data estimation.
.linear_deletions <- function(id,p) {
  if(!id %in% c("twfe","did2s","bjs","flex")) return(NULL)
  pkg <- .catalog()$package[match(id,.catalog()$estimator)]
  if(!requireNamespace(pkg,quietly=TRUE) ||
     as.character(utils::packageVersion(pkg))!="0.1.0") return(NULL)
  ns <- asNamespace(pkg)
  if(!exists(".prepare",envir=ns,inherits=FALSE) ||
     !exists(".fit",envir=ns,inherits=FALSE)) return(NULL)
  prepare <- get(".prepare",envir=ns); estimate <- get(".fit",envir=ns)
  if(!identical(names(formals(estimate)),c("p","a","omit","native"))) return(NULL)
  frozen <- prepare(p$data,p$outcome,p$time,p$cluster,NULL,".didsuite_g",
    p$covariates,p$weights,p$unit,p$mode)
  function(cluster,deleted) {
    omitted <- match(cluster,as.character(frozen$ids))
    .require(!is.na(omitted),"Unknown prepared deletion","INVALID_INPUT")
    list(estimate=estimate(frozen,frozen$a,omit=omitted,native=FALSE)$estimate)
  }
}

.prepared_deletions <- function(id,p,options,observed,adapter) {
  if(id!="csdid") return(.linear_deletions(id,p))
  .csdid_deletions(p,options,observed,adapter)
}

# The supported backend computes all exact deletion nuisance updates together.
# The suite still checks full-sample identification before reaching this path,
# and applies its own surviving-support and all-G inference rules afterwards.
.csdid_deletions <- function(p,options,observed,adapter) {
  if(!requireNamespace("fastrcsdid",quietly=TRUE) ||
     as.character(utils::packageVersion("fastrcsdid"))!="1.0.1") return(NULL)
  method <- if(is.null(options$method))"dr"else options$method
  if(method=="dripw")method <- "dr"
  weighting <- if(is.null(options$aggregation_weights))"cohort"else options$aggregation_weights
  if(!method %in% c("reg","dr") || weighting!="cohort" || observed$control_group!="never" ||
     is.null(observed$raw$moments)) return(NULL)
  batch <- .attempt(fastrcsdid::fit_csdid_moments(observed$raw$moments,
    est_method=method,control_group="never",aggregation=c("simple","dynamic"),
    inference="jackknife",jackknife_method="refit",jackknife_support="changing",
    ps_fit=if(is.null(options$ps_fit))"warm_start"else options$ps_fit))
  if(batch$status!="PASS") return(NULL)
  fit <- batch$value; jk <- fit$jackknife
  if(is.null(jk$aggregate) || !"simple" %in% colnames(jk$aggregate) || is.null(jk$att)) return(NULL)
  function(cluster,deleted) {
    i <- match(cluster,as.character(fit$moments$regions))
    if(is.na(i) || !is.finite(jk$aggregate[i,"simple"])) return(adapter(deleted,options,FALSE))
    list(estimate=unname(jk$aggregate[i,"simple"]),
      support=names(fit$att_gt)[is.finite(jk$att[i,])])
  }
}
