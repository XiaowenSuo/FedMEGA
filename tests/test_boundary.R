source("R/load.R")
.fm_release_root <- normalizePath(".")
set.seed(123)
X <- lapply(c(200,300,400),function(n)cbind(1,rnorm(n)))
y <- lapply(X,function(x)rbinom(nrow(x),1,plogis(x[,2])))
for(v in c(-.01,0,.003,.12)){
 fake <- function(X,Y,W,tau){
  z <- fm_step2_kernel_R(X,Y,W,tau)
  z$score <- v-tau[2]; z$AI <- .25
  z
 }
 a <- fm_fit_binary_null(X,y,kernel=fake,tau_init=.5)
 stopifnot(abs(a$theta[2]-max(0,v))<1e-7)
}
fits <- sapply(c(.01,.1,.5),function(t)fm_fit_binary_null(X,y,tau_init=t)$theta[2])
print(fits)
stopifnot(diff(range(fits))<1e-7)
cat("PASS synthetic\n")
