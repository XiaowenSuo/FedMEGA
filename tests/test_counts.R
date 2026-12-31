source("R/load.R")
set.seed(14)
S=c("N","M","S")
p=7L;m=73L;B=32L;k=30L
X=setNames(lapply(S,function(s)cbind(1,matrix(rnorm(150*(p-1)),150))),S)
G=lapply(X,function(x)matrix(rbinom(nrow(x)*m,2,.4),nrow(x)))
y=lapply(X,function(x)rbinom(nrow(x),1,.5))
a=fm_fit_binary_null(X,y,backend="R")
logdata=list()
counter=function(roster){
 fn=fm_masked_aggregator(roster)
 function(values,recipient,tag){
  logdata[[length(logdata)+1]] <<- data.frame(recipient,tag,n=length(values[[1]]))
  fn(values,recipient,tag)
 }
}
f=fm_step3(a,G,n_calibration=k,block_size=B,q_tol=1e-6,aggregate=counter(S))
z=do.call(rbind,logdata)
stopifnot(nrow(z)==6+3*ceiling(m/B),sum(z$n)==2*p*p+2*k*(p+1)+m*(p+2))
print(z)
logdata=list()
env=new.env()
sys.source("R/continuous.R", envir=env)
env$fm_masked_aggregator=counter
d=setNames(lapply(S,function(s)list(x=X[[s]],g=G[[s]],y=rnorm(150))),S)
f=env$fm_fit_quantitative(d,TRUE,B)
z=do.call(rbind,logdata)
print(z)
stopifnot(nrow(z)==4+3*ceiling(m/B),sum(z$n)==(p+1)^2+m*(p+2))
cat("PASS both paths\n")
