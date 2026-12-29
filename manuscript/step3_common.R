# Shared statistics for plaintext and masked variants. Genotypes must be
# harmonized and imputed before entry, with identical dosage allele and IDs.
fm_step3 <- function(null,geno,snp=NULL,n_calibration=30L,seed=2025,
                     block_size=2048L,q_tol=1e-10,aggregate,backend=c("R","cpp")) {
  backend <- match.arg(backend)
  if (backend == "cpp") fm_load_cpp()
  design <- if (backend == "cpp") fm_step3_design_cpp else function(x,w) crossprod(x,w*x)
  cross <- if (backend == "cpp") fm_step3_cross_cpp else function(x,w,g) crossprod(x,w*g)
  quadratic <- if (backend == "cpp") function(x,w,g,a) as.numeric(fm_step3_quadratic_cpp(x,w,g,a)) else function(x,w,g,a) {
    u <- g-x %*% a
    colSums(u*(w*u))
  }
  score <- if (backend == "cpp") function(g,r) as.numeric(fm_step3_score_cpp(g,r)) else function(g,r) drop(crossprod(g,r))
  X <- null$site_X; W <- null$site_W; D <- null$site_D
  rho <- null$site_residuals
  if (is.null(names(X))) names(X) <- paste0("site",seq_along(X))
  roster <- names(X)
  if (anyDuplicated(roster) || !all(grepl("^[A-Za-z0-9_]+$",roster))) stop("Invalid site names.")
  if (!is.list(geno) || !identical(names(geno),roster)) stop("Genotype sites must match null-fit site order and names.")
  if (length(W)!=length(X) || length(D)!=length(X) || length(rho)!=length(X)) stop("Incomplete null model.")
  M <- ncol(geno[[1]])
  if (is.null(M) || M<1 || any(vapply(geno,ncol,integer(1))!=M) ||
      any(vapply(geno,nrow,integer(1))!=vapply(X,nrow,integer(1)))) stop("Inconsistent genotype dimensions.")
  for (j in seq_along(X)) {
    if (length(W[[j]])!=nrow(X[[j]]) || length(D[[j]])!=nrow(X[[j]]) ||
        length(rho[[j]])!=nrow(X[[j]]) || any(!is.finite(X[[j]])) ||
        any(!is.finite(c(W[[j]],D[[j]],rho[[j]]))) ||
        any(W[[j]]<=0) || any(D[[j]]<=0)) stop("Invalid local null quantities.")
  }
  ids <- lapply(geno,colnames)
  if (!all(vapply(ids,identical,logical(1),ids[[1]]))) stop("SNP IDs/order differ across sites.")
  if (is.null(snp)) snp <- ids[[1]]
  if (is.null(snp)) snp <- as.character(seq_len(M))
  if (length(snp)!=M || anyNA(snp) || anyDuplicated(snp)) stop("Invalid SNP identifiers.")
  if (!is.null(ids[[1]]) && !identical(as.character(snp),as.character(ids[[1]])))
    stop("Explicit SNP IDs must match genotype column IDs.")
  if (length(block_size)!=1 || !is.finite(block_size) || block_size<1 || block_size!=floor(block_size) ||
      length(n_calibration)!=1 || !is.finite(n_calibration) || n_calibration<1 || n_calibration!=floor(n_calibration) ||
      length(q_tol)!=1 || !is.finite(q_tol) || q_tol<0) stop("Invalid Step 3 controls.")
  # Encoding changes propagate through projection solves; this is only a
  # lower bound for a meaningful variance cutoff, not a total error bound.
  quant_bound <- attr(aggregate,"per_aggregate_rounding_bound")
  if (!is.null(quant_bound) && q_tol<10*quant_bound)
    stop("q_tol must be at least 10 times the aggregate rounding bound in masked mode.")
  sum_at <- function(values,recipient,tag) {
    names(values) <- roster
    aggregate(values,recipient,tag)
  }
  client <- paste0("client_",roster[1])
  factor_for <- function(weights,tag) {
    H <- sum_at(Map(design,X,weights),client,tag)
    tryCatch(chol(H),error=function(e) stop("Weighted design/encoded design not positive definite: ",tag))
  }
  RW <- factor_for(W,"A_W"); RD <- factor_for(D,"A_D")
  local_quadratic <- function(g,weights,R,tag) {
    h <- sum_at(Map(cross,X,weights,g),client,paste0(tag,"/h"))
    a <- backsolve(R,forwardsolve(t(R),h))
    # Projection coefficients are shared only within the client group.
    Map(function(x,w,g) quadratic(x,w,g,a),X,weights,g)
  }
  block <- function(idx) {
    g <- lapply(geno,function(x) as.matrix(x[,idx,drop=FALSE]))
    # Check each matrix independently. unlist(g) constructs names for every
    # genotype entry when site/variant dimnames are present; this can dominate
    # GWAS runtime and allocates a needless combined genotype vector.
    if (any(vapply(g,function(z) any(!is.finite(z)),logical(1))))
      stop("Missing/nonfinite genotype: run agreed imputation before Step 3.")
    g
  }
  # Preserve caller RNG state while using the historical selection algorithm.
  has_rng <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if (has_rng) saved_rng <- get(".Random.seed",.GlobalEnv)
  on.exit(if(has_rng) assign(".Random.seed",saved_rng,.GlobalEnv) else
    if(exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv),add=TRUE)
  set.seed(seed)
  calibration <- sample(seq_len(M),min(n_calibration,M),replace=FALSE)
  g <- block(calibration)
  qc <- sum_at(local_quadratic(g,W,RW,"cal/W"),"coordinator","cal/q")
  vc <- sum_at(local_quadratic(g,D,RD,"cal/D"),"coordinator","cal/v")
  valid <- is.finite(qc)&is.finite(vc)&qc>q_tol&vc>q_tol
  ratios <- vc[valid]/qc[valid]
  if (!length(ratios) || any(!is.finite(ratios))) stop("No usable calibration variance ratios.")
  if (sum(valid)<length(calibration)) warning("Invalid calibration variants excluded; see calibration table.")
  s <- mean(ratios)
  T <- q <- numeric(M)
  for (first in seq.int(1L,M,by=block_size)) {
    idx <- seq.int(first,min(M,first+block_size-1L)); g <- block(idx)
    tag <- paste0("block/",first)
    T[idx] <- sum_at(Map(score,g,rho),"coordinator",paste0(tag,"/T"))
    q[idx] <- sum_at(local_quadratic(g,W,RW,paste0(tag,"/W")),"coordinator",paste0(tag,"/q"))
  }
  variance <- s*q
  ok <- is.finite(T)&is.finite(q)&q>q_tol&is.finite(variance)&variance>0
  pval <- rep(NA_real_,M)
  pval[ok] <- pchisq(T[ok]^2/variance[ok],df=1,lower.tail=FALSE)
  out <- data.frame(SNP=snp,T=T,var=variance,pval=pval,
                    status=ifelse(ok,"OK","INVALID_VARIANCE"))
  attr(out,"varRatio_null") <- s
  attr(out,"calibration") <- data.frame(index=calibration,SNP=snp[calibration],q=qc,v=vc,used=valid)
  attr(out,"q_tol") <- q_tol
  attr(out,"compute_backend") <- backend
  out
}
