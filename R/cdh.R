# Native CDH dynamic DiD for the binary absorbing-treatment specification in CDH.md.
# Cell masses are observation counts (or sums of observation weights).
.cdh_core <- function(y,x,w,first,effects=1L,only_never=FALSE) {
  G <- nrow(y); TT <- ncol(y); K <- dim(x)[3]
  theta <- numeric(K); theta_score <- matrix(0,G,K)
  if(K) {
    xx <- matrix(0,K,K); xy <- numeric(K)
    centered <- array(0,c(G,TT-1L,K))
    for(t in 2:TT) {
      c <- which(first>t)
      if(!length(c)) next
      dx <- matrix(x[c,t,],length(c),K)-matrix(x[c,t-1L,],length(c),K)
      z <- sweep(dx,2,colSums(dx*w[c,t])/sum(w[c,t]))
      centered[c,t-1L,] <- z
      xx <- xx+crossprod(z,z*w[c,t])
      xy <- xy+as.vector(crossprod(z,w[c,t]*(y[c,t]-y[c,t-1L])))
    }
    .require(qr(xx)$rank==K,"CDH control first-difference regression is rank deficient","IDENTIFICATION_FAILURE")
    inv <- solve(xx); theta <- as.vector(inv %*% xy)
    for(t in 2:TT) {
      c <- which(first>t); n <- length(c)
      if(!n) next
      dx <- matrix(x[c,t,],n,K)-matrix(x[c,t-1L,],n,K)
      dy <- y[c,t]-y[c,t-1L]
      adj <- dy-as.vector(dx %*% theta)
      res <- if(n>=2L) adj-weighted.mean(adj,w[c,t]) else dy
      factor <- if(n>=2L) sqrt(n/(n-1)) else 1
      theta_score[c,] <- theta_score[c,,drop=FALSE]+matrix(centered[c,t-1L,],n,K)*(w[c,t]*res*factor)
    }
    theta_score <- theta_score %*% inv
    theta_score[first<3L,] <- 0
    theta_score <- sweep(theta_score,2,theta/G)
  }
  events <- list(); scores <- list(); support <- list()
  for(h in seq_len(effects)) {
    aa <- matrix(0,G,TT); center <- aa; dof <- matrix(1,G,TT); delta <- aa
    dxlong <- array(0,c(G,TT,K)); mass <- 0
    if(h<TT) for(t in (h+1L):TT) {
      s <- which(first==t-h+1L); c <- which(first>t & (!only_never | first>TT))
      ns <- length(s); nc <- length(c)
      if(!ns || !nc) next
      sw <- sum(w[s,t]); cw <- sum(w[c,t]); mass <- mass+sw
      aa[s,t] <- w[s,t]; aa[c,t] <- -sw*w[c,t]/cw
      delta[,t] <- y[,t]-y[,t-h]
      if(K) {
        dx <- matrix(x[,t,],G,K)-matrix(x[,t-h,],G,K)
        dxlong[,t,] <- dx
        delta[,t] <- delta[,t]-as.vector(dx%*%theta)
      }
      for(ix in list(s,c)) {
        pool <- if(length(ix)>=2L) ix else c(s,c)
        center[ix,t] <- weighted.mean(delta[pool,t],w[pool,t])
        dof[ix,t] <- sqrt(length(pool)/(length(pool)-1))
      }
      for(g in s) support[[length(support)+1L]] <- c(g,t,h)
    }
    if(mass==0) next
    aa <- aa/mass
    est <- sum(aa*delta)
    score <- rowSums(aa*dof*(delta-center))
    if(K) {
      m <- vapply(seq_len(K),function(k)sum(aa*dxlong[,,k]),numeric(1))
      score <- score-as.vector(theta_score%*%m)
    }
    events[[length(events)+1L]] <- data.frame(event_time=h-1L,estimate=est,mass=mass,native_se=sqrt(sum(score^2)))
    scores[[length(scores)+1L]] <- score
  }
  .require(length(events)>0,"CDH has no estimable switcher/control comparison","IDENTIFICATION_FAILURE")
  events <- do.call(rbind,events)
  a <- events$mass/sum(events$mass)
  score <- as.vector(do.call(cbind,scores)%*%a)
  list(estimate=sum(a*events$estimate),native_se=sqrt(sum(score^2)),events=events,
       support=do.call(rbind,support),nuisance_coefficients=theta)
}

.cdh_adapter <- function(p,options,native=FALSE) {
  .check_options(options,c("effects","jackknife_support"))
  .require(identical(p$cluster,p$assignment_unit),"CDH requires assignment_unit == cluster","UNSUPPORTED")
  .require(p$sample_mode=="native","CDH common-support intersection unsupported","UNSUPPORTED")
  effects <- if(is.null(options$effects)) 1L else options$effects
  if(!is.null(p$event_window)) {
    .require(is.null(options$effects) && length(p$event_window)==2L && p$event_window[1]==0,
      "CDH accepts a post window (0,H), or effects, but not both","UNSUPPORTED")
    effects <- p$event_window[2]+1L
  }
  .require(is.numeric(effects) && length(effects)==1L && is.finite(effects) && effects>=1 && effects==floor(effects),
    "CDH effects must be a positive integer")
  control <- if(p$control_group=="native") "not_yet" else p$control_group
  .require(control %in% c("never","not_yet"),"CDH control_group must be never or not_yet","UNSUPPORTED")
  policy <- if(is.null(options$jackknife_support)) "changing" else options$jackknife_support
  .require(policy %in% c("changing","fixed"),"jackknife_support must be changing or fixed")
  d <- p$data; ids <- .ids(d[[p$assignment_unit]]); times <- sort(unique(d[[p$time]]))
  .require(length(times)>=2L && max(abs(diff(times)-diff(times)[1]))<1e-10,"CDH requires equally spaced periods","UNSUPPORTED")
  G <- length(ids); TT <- length(times); K <- length(p$covariates)
  y <- w <- matrix(0,G,TT); x <- array(0,c(G,TT,K)); first <- rep(TT+1L,G)
  for(i in seq_len(G)) {
    block <- d[as.character(d[[p$assignment_unit]])==ids[i],,drop=FALSE]
    g <- block$.didsuite_g[1L]
    if(g>0) first[i] <- match(g,times)
    for(t in seq_len(TT)) {
      b <- block[block[[p$time]]==times[t],,drop=FALSE]
      .require(nrow(b)>0,"CDH requires every group-period cell","UNSUPPORTED")
      ww <- if(is.null(p$weights)) rep(1,nrow(b)) else b[[p$weights]]
      w[i,t] <- sum(ww); y[i,t] <- weighted.mean(b[[p$outcome]],ww)
      if(K) x[i,t,] <- colSums(as.matrix(b[p$covariates])*ww)/sum(ww)
    }
  }
  f <- .cdh_core(y,x,w,first,as.integer(effects),control=="never")
  f$support <- data.frame(group=ids[f$support[,1]],time=times[f$support[,2]],horizon=f$support[,3])
  f$target_label <- "CDH average total effect (binary absorbing treatment)"
  f$native_df <- Inf; f$native_method <- "CDH dynamic group-level analytic normal"
  f$jackknife_support <- policy; f$control_group <- control
  f$weighting_scheme <- "treated group-period mass across supported horizons"
  f$covariate_mode <- "untreated first differences with period effects"
  f$event_window_used <- p$event_window; f$target_compatible <- FALSE
  f
}
