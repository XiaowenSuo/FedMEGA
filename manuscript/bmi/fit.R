source("aggregation.R")
fm_sum <- function(values) Reduce("+", values)
fit <- function(sites, masked, block=getOption("bench.block",256L), cpp=FALSE) {
  stopifnot(block>=1, length(sites)>=2)
  agg <- if(masked) fm_masked_aggregator(names(sites)) else fm_plain_aggregator()
  total <- function(tag,fun) agg(lapply(sites,fun),"coordinator",tag)
  p <- ncol(sites[[1]]$x)
  m <- ncol(sites[[1]]$g)
  n <- sum(vapply(sites,function(d)nrow(d$x),integer(1)))
  df <- n-p-1
  stopifnot(df>0,m>0)
  for(d in sites) stopifnot(nrow(d$x)==length(d$y),nrow(d$g)==length(d$y),
    ncol(d$x)==p,ncol(d$g)==m,all(is.finite(d$x)),all(is.finite(d$y)),
    all(d$x[,1]==1))
  A <- total("xx",function(d)crossprod(d$x))
  if(rcond(A)<1e-10) stop("Ill-conditioned design")
  b <- solve(A,total("xy",function(d)crossprod(d$x,d$y)))
  sites <- lapply(sites,function(d){
    d$r <- d$y-drop(d$x%*%b)
    d$w <- rep(1,length(d$y))
    d
  })
  rss <- as.numeric(total("rss",function(d)sum(d$r^2)))
  if(rss<=1e-7) stop("Degenerate phenotype")
  xr <- total("xr",function(d)crossprod(d$x,d$r))
  ans <- lapply(seq(1L,m,by=block),function(i){
    j <- i:min(m,i+block-1L)
    if((i-1)%%(block*10)==0) cat("Starting SNP block",i,"of",m,format(Sys.time()),"\n")
    blocks <- lapply(sites,function(d){
      g <- as.matrix(d$g[,j,drop=FALSE])
      if(getOption("bench.fast",FALSE)) return(checked_matrix(g))
      storage.mode(g) <- "double"
      if(!all(g %in% 0:2)) stop("Missing or invalid genotype in block ",i)
      g
    })
    part <- function(mode,a=matrix(0,1,1)) {
      values <- lapply(names(sites),function(id){
        d <- sites[[id]]
        g <- blocks[[id]]
        if(cpp) return(fm_parallel_local(d$x,d$w,g,a,d$r,mode))
        switch(mode+1L,crossprod(d$x,g),rbind(colSums((g-d$x%*%a)^2)),crossprod(d$r,g))
      })
      agg(setNames(values,names(sites)),"coordinator",paste("block",i,mode,sep="/"))
    }
    a <- solve(A,part(0L))
    q <- as.numeric(part(1L,a))
    u <- as.numeric(part(2L)-crossprod(xr,a))
    if(any(q<=1e-7)) stop("Non-estimable SNP at selected column ",j[which.min(q)])
    beta <- u/q
    sse <- rss-u*beta
    if(any(sse<=1e-7)) stop("Degenerate full-model residual variance")
    se <- sqrt(sse/(df*q))
    t <- beta/se
    lp <- log(2)+pt(-abs(t),df,log.p=TRUE)
    data.frame(beta,se,t,P=exp(lp),logP=-lp/log(10))
  })
  do.call(rbind,ans)
}
