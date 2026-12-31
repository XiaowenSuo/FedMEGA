source("R/load.R")
sites <- c("N","M","S")
use_cpp <- "--cpp" %in% commandArgs(TRUE)
if (use_cpp) fm_enable_cpp()
backend <- if (use_cpp) "cpp" else "R"
set.seed(145)
X <- setNames(lapply(c(140, 160, 180), function(n)
  cbind(intercept=1, sex=rbinom(n,1,.5), pc=rnorm(n))), sites)
G <- lapply(X, function(x) matrix(rbinom(nrow(x)*73,2,.3), nrow(x),
  dimnames=list(NULL,paste0("variant_",1:73))))
Y <- lapply(sites,function(s) rbinom(nrow(X[[s]]),1,
  plogis(-1 + .2*X[[s]][,"pc"] + .4*G[[s]][,1])))
names(Y) <- sites
model <- fm_fit_binary_null(X,Y,backend=backend)
stopifnot(model$converged)
masked <- fm_step3_masked(model,G,backend=backend,block_size=32L)
plain <- fm_step3(model,G,aggregate=fm_plain_aggregator(),q_tol=1e-6,block_size=32L)
stopifnot(all(masked$status=="OK"),all(plain$status=="OK"),
          max(abs(masked$pval-plain$pval)) < 1e-6)
cat("Binary tau",model$theta[2],"and maximum absolute P difference",
    max(abs(masked$pval-plain$pval)),"\n")
print(head(masked,3))
clients <- setNames(lapply(sites,function(s) list(x=X[[s]],g=G[[s]],
  y=.3*G[[s]][,1] + X[[s]][,"pc"] + rnorm(nrow(X[[s]])))), sites)
quant <- fm_fit_quantitative(clients,TRUE,block=32L,cpp=use_cpp)
x <- do.call(rbind,X)
g <- do.call(rbind,G)
y <- unlist(lapply(clients,"[[","y"),use.names=FALSE)
ref <- t(vapply(seq_len(ncol(g)),function(j)
  unname(summary(lm(y ~ x + g[,j] - 1))$coefficients[ncol(x)+1,]), numeric(4)))
err <- max(abs(as.matrix(quant[,c("beta","se","t","P")])-ref))
stopifnot(err < 1e-6)
cat("Quantitative maximum absolute difference vs pooled lm", err,"\n")
print(head(quant,3))
cat("PASS synthetic analyses using",backend,"\n")
