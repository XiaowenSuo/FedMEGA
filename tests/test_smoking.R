source("applications/smoking.R")
source("applications/compare_smoking.R")
set.seed(531)
base <- tempfile()
out <- tempfile()
dest <- tempfile()
for (p in c(base,out,dest)) dir.create(p)
save_tab <- function(x,name,h=FALSE)
  write.table(x,file.path(base,name),quote=FALSE,row.names=FALSE,col.names=h)
m <- 66L
b <- data.frame(CHR=1,SNP=paste0("test",seq_len(m)),CM=0,POS=seq_len(m),A1="A",A2="C")
for (s in c("N","M","S")) {
  id <- paste0(s,seq_len(250))
  sex <- rbinom(250,1,.5)
  age <- runif(250)
  d <- data.frame(FID=id,IID=id,sex,age,agesex=age*sex,age2=age^2,
                  sexage2=sex*age^2,phe=rbinom(250,1,.4))
  d[paste0("V",1:10)] <- matrix(rnorm(2500),250)
  save_tab(d,paste0("input",s,"2.txt"),TRUE)
  save_tab(data.frame(id,id,0,0,0,0),paste0("all",s,".fam"))
  save_tab(b,paste0("all",s,".bim"))
}
reader <- function(path) matrix(rbinom(250*m,2,.35),250)
run_smoking(base,out,reader,n=750,m=m)
f <- readRDS(file.path(out,"association_masked.rds"))
g <- data.frame(b,N=750,T=f$T,SE_T=sqrt(f$var),P=f$pval,P_noSPA=f$pval,CONVERGE=1)
g[1,"A1"] <- "C"
g[1,"A2"] <- "A"
g[1,"T"] <- -g[1,"T"]
save_tab(g[m:1,],"gctabinary.fastGWA",TRUE)
compare(out,base,dest,M=m,N=750,nflip=1L)
a <- read.delim(file.path(dest,"agreement.tsv"))
stopifnot(a$flipped==1, abs(1-a$r_Z_aligned)<1e-10)
cat("PASS synthetic smoking scan and allele alignment\n")
