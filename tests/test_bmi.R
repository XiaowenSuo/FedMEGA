source("applications/bmi.R")
set.seed(66)
root <- tempfile()
dir.create(root)
put <- function(x,f,h=FALSE)write.table(x,file.path(root,f),quote=FALSE,row.names=FALSE,col.names=h)
n <- 600;m <- 300
id <- sprintf("%05d",1:n)
sex <- rbinom(n,1,.5)
age <- runif(n,40,70)
pc <- matrix(rnorm(n*10)/300,n)
g <- matrix(rbinom(n*m,2,.3),n)
d <- data.frame(FID=id,IID=id,sex,age,agesex=age*sex,age2=age^2,sexage2=age^2*sex,pc,phe=25+sex+g[,1]+rnorm(n))
names(d)[8:17] <- paste0("V",1:10)
put(d[,c(1,2,18)],"phe_bmi.txt")
put(d[,-c(3,18)],"cov_bmi.txt")
put(data.frame(id,id,sex=ifelse(sex==1,"Female","Male"))[n:1,],"sex.txt")
stopifnot(all(sex_column(as.character(sex+1),sex)==(sex==sex[1])))
for(v in list(c("A","B","B","A"),c("A","B","B",NA),c("A","B","B","-9"),c("A","B","B","C"))){
  stopifnot(inherits(try(sex_column(v,c(1,0,0,0)),silent=TRUE),"try-error"))
}
b <- data.frame(CHR=1,SNP=paste0("rs",1:m),CM=0,POS=1:m,A1="A",A2="T")
for(i in 1:3){
  k <- c("N","M","S")[i]
  j <- (1:200)+(i-1)*200
  put(b,paste0("all",k,".bim"))
  put(d[j,1:2],paste0("all",k,".fam"))
  put(d[j,1:3],paste0("input",k,"2.txt"),TRUE)
  local <- d[rev(j),]
  flip <- seq_len(c(34,18,16)[i])
  local$sex[flip] <- 1-local$sex[flip]
  local$sex <- 2-local$sex
  put(local,paste0("input",k,"_bmi.txt"),TRUE)
}
z <- data.frame(b,N=n,BETA=rnorm(m),SE=runif(m),P=runif(m))
z[1:25,"A1"] <- "T";z[1:25,"A2"] <- "A"
put(z[m:1,],"gctaquan.fastGWA",TRUE)
reader <- function(path)g[(1:200)+200*(match(substr(basename(path),4,4),c("N","M","S"))-1),]
run_bmi(root,root,reader,FALSE)
run_bmi(root,root,reader,FALSE,TRUE)
stopifnot(nrow(readRDS(file.path(root,"results.rds")))==m)
ref <- coef(lm(phe~.+snp,data=data.frame(d[,-(1:2)],snp=g[,1])))["snp"]
stopifnot(abs(ref-readRDS(file.path(root,"results.rds"))$beta[1])<1e-7)
wrong <- sex
wrong[1] <- 1-wrong[1]
put(data.frame(id,id,wrong),"sex.txt")
stopifnot(inherits(try(run_bmi(root,root,reader,FALSE),silent=TRUE),"try-error"))
put(data.frame(id,id,sex),"sex.txt")
d$phe[3] <- 30
put(d[,c(1,2,18)],"phe_bmi.txt")
stopifnot(inherits(try(run_bmi(root,root,reader,FALSE),silent=TRUE),"try-error"))
cat("Test passed\n")
