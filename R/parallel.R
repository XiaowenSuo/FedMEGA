# Optional parallel kernels for binary and quantitative scans.
fm_enable_step3_parallel <- function(threads=16L) {
  if(length(threads)!=1L||is.na(threads)||threads<1||threads!=as.integer(threads)) stop("Invalid threads")
  if(!requireNamespace("RcppParallel",quietly=TRUE)) stop("Install RcppParallel")
  fm_load_cpp()
  env <- new.env(parent=globalenv())
  Rcpp::sourceCpp(code=paste(readLines(file.path(.fm_release_root,"src/step3_parallel.cpp")),collapse="\n"),env=env)
  RcppParallel::setThreadOptions(numThreads=as.integer(threads))
  empty <- matrix(numeric(),0,0)
  assign("fm_step3_cross_cpp",function(x,w,g) env$fm_parallel_local(x,w,g,empty,numeric(),0L),.GlobalEnv)
  assign("fm_step3_quadratic_cpp",function(x,w,g,a) as.numeric(env$fm_parallel_local(x,w,g,a,numeric(),1L)),.GlobalEnv)
  assign("fm_step3_score_cpp",function(g,r) as.numeric(env$fm_parallel_local(empty,numeric(),g,empty,r,2L)),.GlobalEnv)
  invisible(threads)
}

fm_enable_cpp <- function(threads=8L){
 fm_enable_step3_parallel(threads)
 assign("fm_parallel_local",environment(fm_step3_cross_cpp)$env$fm_parallel_local,.GlobalEnv)
}
