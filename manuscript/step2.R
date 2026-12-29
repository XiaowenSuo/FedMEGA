# Binary PQL / AI-REML, xi = I only. All arithmetic is double precision.
# Step 2 sums are plaintext; this module is a single-process site simulator.
fm_sum <- function(x) Reduce(`+`, x)
fm_solve <- function(A, b) {
  R <- tryCatch(chol(A), error=function(e) stop("Weighted design is not positive definite; harmonize/remove dependent covariates."))
  backsolve(R, forwardsolve(t(R), b))
}

# No N x N matrices. Client-local D, Y, r never need to be uploaded.
fm_step2_kernel_R <- function(X, Y, W, tau) {
  D <- lapply(W, function(w) 1 / pmax(tau[2] + tau[1]/w, 1e-4))
  H <- fm_sum(Map(function(x,d) crossprod(x,d*x), X,D))
  b <- fm_sum(Map(function(x,d,y) crossprod(x,d*y), X,D,Y))
  alpha <- drop(fm_solve(H,b))
  r <- Map(function(x,d,y) d*(y-drop(x %*% alpha)), X,D,Y)
  K <- fm_sum(Map(function(x,d) crossprod(x,d^2*x), X,D))
  trace <- sum(unlist(D)) - sum(diag(fm_solve(H,K)))
  ss <- sum(vapply(r, function(z) sum(z*z), numeric(1)))
  t <- fm_sum(Map(function(x,d,z) crossprod(x,d*z), X,D,r))
  # Correct AI: r' P r (both AI and score omit the common factor 1/2).
  a <- fm_solve(H,t)
  # Stable local quadratic form, instead of subtracting close scalar sums.
  AI <- sum(unlist(Map(function(x,d,z) {
    e <- z-drop(x %*% a)
    sum(d*e*e)
  }, X,D,r)))
  eta <- Map(function(y,w,z) y-tau[1]*z/w, Y,W,r)
  list(alpha=alpha, eta=eta, D=D, PY=r, trace=trace,
       YPAPY=ss, score=ss-trace, AI=AI)
}

fm_load_cpp <- function() {
  if (!requireNamespace("Rcpp", quietly=TRUE) || !requireNamespace("RcppArmadillo", quietly=TRUE))
    stop("backend='cpp' requires Rcpp and RcppArmadillo.")
  if (!identical(get0(".fm_cpp_loaded_root", envir=.GlobalEnv), .fm_release_root) ||
      !all(vapply(c("fm_step2_cpp", "fm_step3_design_cpp", "fm_step3_cross_cpp",
                    "fm_step3_quadratic_cpp", "fm_step3_score_cpp"),
                  exists, logical(1), envir=.GlobalEnv, inherits=FALSE))) {
    cpp <- file.path(.fm_release_root, "Rcpp", "fedmega_binary.cpp")
    if (!file.exists(cpp)) stop("C++ kernel source not found: ", cpp)
    # Compile text in Rcpp's temporary build directory. Older Windows Rcpp
    # versions mishandle source paths containing non-ASCII characters.
    Rcpp::sourceCpp(code=paste(readLines(cpp,warn=FALSE),collapse="\n"),
                    env=.GlobalEnv, rebuild=FALSE, showOutput=FALSE, verbose=FALSE)
    assign(".fm_cpp_loaded_root", .fm_release_root, envir=.GlobalEnv)
  }
  invisible(TRUE)
}
fm_step2_kernel_cpp <- function(X,Y,W,tau) {
  fm_load_cpp()
  z <- fm_step2_cpp(X,Y,W,tau)
  # Armadillo vectors can arrive as n x 1 matrices. Match the R kernel's
  # vector contract so later row weighting uses R's intended recycling.
  z$alpha <- as.numeric(z$alpha)
  for (key in c("eta","D","PY")) z[[key]] <- lapply(z[[key]],as.numeric)
  z
}

# Historical compatibility name; it deliberately points to the R reference
# kernel and does not silently enable a compiled backend.
fm_step2_kernel <- fm_step2_kernel_R

fm_working <- function(y, eta, offset) {
  mu <- lapply(eta, plogis)
  W <- lapply(mu, function(p) p*(1-p))
  if (any(!is.finite(unlist(W))) || any(unlist(W)<=0))
    stop("Degenerate logistic weights. No silent probability clipping is applied.")
  Y <- Map(function(y,e,o,p,w) e-o+(y-p)/w, y,eta,offset,mu,W)
  list(mu=mu,W=W,Y=Y)
}

# Same Newton initialization as the archive: probability bounds and ridge.
fm_logistic_initial <- function(X,y,maxiter=500L,tol=1e-6) {
  a <- rep(0,ncol(X[[1]]))
  for (i in seq_len(maxiter)) {
    probs <- lapply(X,function(x) pmin(pmax(plogis(drop(x %*% a)),1e-8),1-1e-8))
    H <- fm_sum(Map(function(x,p) crossprod(x,x*(p*(1-p))),X,probs))
    g <- fm_sum(Map(function(x,p,y) crossprod(x,p-y),X,probs,y))
    next_a <- a-drop(solve(H+diag(1e-6,length(a)),g))
    if (max(abs(next_a-a))<tol) return(next_a)
    a <- next_a
  }
  warning("Logistic initialization did not converge."); a
}
fm_fit_binary_null <- function(X, y, alpha0=NULL, tau_init=0.1,
                               maxiter=100L, tol=1e-6, offset=NULL,
                               backend=c("R","cpp"), kernel=NULL,inner_tol=1e-6) {
  backend <- match.arg(backend)
  if (is.null(kernel)) kernel <- if (backend=="cpp") fm_step2_kernel_cpp else fm_step2_kernel_R
  if (!is.list(X) || !is.list(y) || length(X)!=length(y) || length(X)<2)
    stop("Supply aligned site lists X and y.")
  X <- lapply(X,as.matrix); y <- lapply(y,as.numeric)
  ns <- vapply(X,nrow,integer(1)); p <- ncol(X[[1]])
  if (any(ns<1) || any(vapply(X,ncol,integer(1))!=p) ||
      any(lengths(y)!=ns) || any(!is.finite(unlist(X))) ||
      any(!unlist(y) %in% c(0,1))) stop("Invalid binary phenotype/design inputs.")
  if (length(maxiter)!=1 || !is.finite(maxiter) || maxiter<1 || maxiter!=floor(maxiter) ||
      length(tol)!=1 || !is.finite(tol) || tol<=0 || tol>=1 ||
      length(tau_init)!=1 || !is.finite(tau_init) || tau_init<0) stop("Invalid fitting controls.")
  if (is.null(offset)) offset <- lapply(ns,function(n) rep(0,n))
  if (!is.list(offset) || !identical(as.integer(lengths(offset)),as.integer(ns)) ||
      any(!is.finite(unlist(offset)))) stop("Invalid offsets.")
  if (is.null(alpha0)) alpha0 <- fm_logistic_initial(X,y,tol=1e-10)
  if (length(alpha0)!=p || any(!is.finite(alpha0))) stop("Invalid initial coefficients.")
  eta <- lapply(X,function(x) drop(x %*% alpha0))
  stopifnot(is.finite(inner_tol),inner_tol>0,inner_tol<1)
  fixed <- function(t){
    e <- eta
    for(k in seq_len(maxiter)){
      w <- fm_working(y,e,offset)
      z <- kernel(X,w$Y,w$W,c(1,t))
      next_e <- Map(`+`,z$eta,offset)
      delta <- max(abs(unlist(next_e,use.names=FALSE)-unlist(e,use.names=FALSE)))
      if(delta<min(inner_tol,1e-9)){
        stopifnot(is.finite(z$score))
        return(list(z=z,w=w,k=k))
      }
      e <- next_e
    }
    stop("Inner iteration limit")
  }
  fit <- fixed(0)
  score0 <- fit$z$score
  t <- 0
  history <- list()
  record <- function(method) data.frame(iteration=length(history),tau=t,
    score=fit$z$score,AI=fit$z$AI,inner=fit$k,method=method)
  history[[1]] <- record("boundary")
  if(score0>0){
    lo <- 0; hi <- Inf
    t <- if(tau_init>0)tau_init else .1
    method <- "initial"
    for(i in seq_len(maxiter)){
      fit <- fixed(t)
      s <- fit$z$score; ai <- fit$z$AI
      history[[i+1]] <- record(method)
      if(abs(s)<min(tol,1e-7))break
      if(i==maxiter)stop("Outer iteration limit")
      if(s>0)lo <- t else hi <- t
      cand <- if(is.finite(ai)&&ai>0)t+s/ai else NA_real_
      if(is.finite(cand)&&cand>lo&&cand<hi&&cand<=2*t){
        t <- cand; method <- "AI"
      }else if(is.finite(hi)){
        t <- (lo+hi)/2; method <- "bisect"
      }else{
        t <- 2*t; method <- "expand"
      }
    }
  }
  list(theta=c(1,t),coefficients=fit$z$alpha,site_X=X,site_y=y,
    site_mu=fit$w$mu,site_residuals=Map(`-`,y,fit$w$mu),site_W=fit$w$W,
    site_D=fit$z$D,converged=TRUE,score0=score0,final_score=fit$z$score,
    history=do.call(rbind,history),inner_iterations=fit$k,method="AI_guard_identity_v1")
}
