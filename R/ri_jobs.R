# Deterministic assignment jobs. Checkpoints contain primitive JSON records and
# a raw manifest used only for byte comparison, never R object deserialization.
.ri_encode <- function(x) {
  if(is.null(x)) return(list(type="null"))
  if(is.list(x)) return(list(type="list",names=names(x),value=lapply(x,.ri_encode)))
  if(is.numeric(x)) return(list(type="number",names=names(x),hex=paste(sprintf("%02x",
    as.integer(writeBin(as.double(x),raw(),size=8L,endian="big"))),collapse="")))
  if(is.character(x)) return(list(type="character",names=names(x),value=as.list(x)))
  .abort("Unsupported RI checkpoint value type","INVALID_INPUT")
}
.ri_decode <- function(x) {
  .require(is.list(x) && is.character(x$type) && length(x$type)==1L,"Invalid RI checkpoint record")
  if(x$type=="null") return(NULL)
  if(x$type=="list") value <- lapply(x$value,.ri_decode) else if(x$type=="character")
    value <- vapply(x$value,function(s)if(is.null(s))NA_character_ else as.character(s),character(1)) else if(x$type=="number") {
      .require(is.character(x$hex) && length(x$hex)==1L && nchar(x$hex)%%16L==0L &&
        !grepl("[^0-9a-f]",x$hex),"Invalid RI checkpoint numeric encoding")
      positions <- if(nchar(x$hex))seq.int(1L,nchar(x$hex),2L)else integer()
      bytes <- as.raw(strtoi(substring(x$hex,positions,positions+1L),16L))
      value <- readBin(bytes,"double",n=length(bytes)/8L,size=8L,endian="big")
    } else .abort("Unknown RI checkpoint record type","INVALID_INPUT")
  if(!is.null(x$names)) names(value) <- unlist(x$names,use.names=FALSE)
  value
}
.ri_json <- function(x) as.character(jsonlite::toJSON(x,auto_unbox=TRUE,null="null",na="null",digits=NA))
.ri_atomic <- function(path,bytes) {
  temp <- tempfile(".pending-",tmpdir=dirname(path))
  on.exit(if(file.exists(temp))unlink(temp),add=TRUE)
  connection <- file(temp,"wb")
  tryCatch(writeBin(bytes,connection),finally=close(connection))
  .require(!file.exists(path) && file.rename(temp,path),"Cannot atomically save RI checkpoint","INVALID_INPUT")
}
.ri_software <- function(package) {
  packages <- unique(c("didsuiteR",package))
  setNames(lapply(packages,function(pkg) {
    location <- find.package(pkg)
    files <- list.files(file.path(location,"R"),pattern="[.](rdb|rdx)$",full.names=TRUE)
    list(version=as.character(utils::packageVersion(pkg)),
      code=setNames(vapply(files,function(path)digest::digest(
        readBin(path,"raw",n=file.info(path)$size),algo="sha256",serialize=FALSE),character(1)),basename(files)))
  }),packages)
}
.ri_job_context <- function(p,id,options,draws,methods,null,workers,checkpoint,resume,progress) {
  package <- .catalog()$package[match(id,.catalog()$estimator)]
  manifest <- list(schema=1L,estimator=id,data=p$data,cohorts=p$cohorts,ids=p$ids,
    outcome=p$outcome,time=p$time,cluster=p$cluster,assignment_unit=p$assignment_unit,
    unit=p$unit,covariates=p$covariates,weights=p$weights,data_mode=p$mode,
    target_mode=p$target_mode,sample_mode=p$sample_mode,event_window=p$event_window,
    control_group=p$control_group,options=options,methods=sort(methods),null=null,
    assignments=draws$matrix,software=.ri_software(package),R=as.character(getRversion()),
    rng="Mersenne-Twister/Inversion/Rejection",worker_threads=1L,block_size=25L)
  bytes <- serialize(manifest,NULL,version=2L)
  list(workers=as.integer(workers),checkpoint=if(is.null(checkpoint))NULL else file.path(checkpoint,id),
    resume=resume,progress=progress,label=id,manifest=bytes,
    fingerprint=digest::digest(bytes,algo="sha256",serialize=FALSE),block_size=25L)
}
.ri_jobs <- function(evaluate,n,context=NULL) {
  if(is.null(context)) return(lapply(seq_len(n),evaluate))
  had_seed <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if(had_seed) old_seed <- get(".Random.seed",.GlobalEnv)
  old_kind <- RNGkind()
  on.exit({do.call(RNGkind,as.list(old_kind));if(had_seed)assign(".Random.seed",old_seed,.GlobalEnv)else
    if(exists(".Random.seed",.GlobalEnv,inherits=FALSE))rm(".Random.seed",envir=.GlobalEnv)},add=TRUE)
  directory <- context$checkpoint
  if(!is.null(directory)) {
    dir.create(directory,recursive=TRUE,showWarnings=FALSE)
    lock <- file.path(directory,"writer.lock")
    .require(dir.create(lock,showWarnings=FALSE),
      "RI checkpoint already has a writer lock; after confirming no job is running, remove its writer.lock directory before resuming",
      "INVALID_INPUT")
    on.exit(unlink(lock,recursive=TRUE),add=TRUE)
    writeLines(paste("process",Sys.getpid(),"started",format(Sys.time(),tz="UTC",usetz=TRUE)),file.path(lock,"owner.txt"))
    generations <- list.dirs(directory,recursive=FALSE,full.names=TRUE)
    generations <- sort(generations[grepl("^generation-[0-9]{9}$",basename(generations))])
    if(context$resume && length(generations)) directory <- utils::tail(generations,1L) else {
      next_id <- if(length(generations))as.integer(sub("generation-","",basename(utils::tail(generations,1L))))+1L else 1L
      directory <- file.path(directory,sprintf("generation-%09d",next_id))
      .require(dir.create(directory),"Cannot create a fresh RI checkpoint generation")
    }
    manifest_file <- file.path(directory,"manifest.bin")
    if(file.exists(manifest_file) && context$resume) {
      existing <- readBin(manifest_file,"raw",n=file.info(manifest_file)$size)
      .require(identical(existing,context$manifest),
        "RI checkpoint does not match the exact sample, assignments, configuration, or software","INVALID_INPUT")
    } else .ri_atomic(manifest_file,context$manifest)
  }
  blocks <- split(seq_len(n),ceiling(seq_len(n)/context$block_size))
  answers <- vector("list",n);pending <- list();resumed <- 0L
  for(indices in blocks) {
    path <- if(is.null(directory))NULL else file.path(directory,sprintf("block-%09d-%09d.json",min(indices),max(indices)))
    if(!is.null(path) && file.exists(path) && context$resume) {
      record <- jsonlite::fromJSON(path,simplifyVector=FALSE)
      .require(identical(record$fingerprint,context$fingerprint) &&
        identical(as.integer(unlist(record$indices)),as.integer(indices)),"Invalid RI checkpoint block")
      payload <- .ri_json(record$results)
      .require(identical(record$checksum,digest::digest(charToRaw(payload),algo="sha256",serialize=FALSE)),
        "RI checkpoint checksum mismatch")
      restored <- lapply(record$results,.ri_decode)
      .require(length(restored)==length(indices),"Incomplete RI checkpoint block")
      answers[indices] <- restored;resumed <- resumed+length(indices)
    } else pending[[length(pending)+1L]] <- list(indices=indices,path=path)
  }
  if(context$progress) message("RI ",context$label,": ",resumed,"/",n," complete (",resumed," resumed)")
  worker <- local({fn <- evaluate;fingerprint <- context$fingerprint
    function(i) {
      seed <- strtoi(substr(digest::digest(paste(fingerprint,i,sep=":"),algo="sha256"),1L,7L),16L)
      set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
      fn(i)
    }
  })
  cluster <- NULL
  if(context$workers>1L && length(pending)) {
    thread_vars <- c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS")
    previous <- Sys.getenv(thread_vars,unset=NA_character_)
    on.exit(for(i in seq_along(thread_vars))if(is.na(previous[i]))Sys.unsetenv(thread_vars[i])else
      do.call(Sys.setenv,setNames(list(previous[i]),thread_vars[i])),add=TRUE)
    Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    cluster <- parallel::makePSOCKcluster(min(context$workers,n,context$block_size))
    on.exit(parallel::stopCluster(cluster),add=TRUE)
    parallel::clusterCall(cluster,function(paths).libPaths(paths),.libPaths())
    .didsuite_ri_job <- worker
    parallel::clusterExport(cluster,".didsuite_ri_job",envir=environment())
  }
  completed <- resumed
  for(block in pending) {
    values <- if(is.null(cluster))lapply(block$indices,worker) else
      parallel::parLapply(cluster,block$indices,function(i).didsuite_ri_job(i))
    answers[block$indices] <- values
    if(!is.null(block$path)) {
      encoded <- lapply(values,.ri_encode);payload <- .ri_json(encoded)
      record <- list(schema=1L,fingerprint=context$fingerprint,indices=as.list(block$indices),
        results=encoded,checksum=digest::digest(charToRaw(payload),algo="sha256",serialize=FALSE))
      .ri_atomic(block$path,charToRaw(.ri_json(record)))
    }
    completed <- completed+length(block$indices)
    if(context$progress)message("RI ",context$label,": ",completed,"/",n," complete (",resumed," resumed)")
  }
  answers
}
