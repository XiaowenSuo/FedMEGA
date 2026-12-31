# Run from the checkout root. Use the original prepared, scaled covariates.
source("R/load.R")

run_smoking <- function(base, out, reader, cpp=FALSE, n=97007L, m=296769L) {
  stopifnot(dir.exists(base), dir.exists(out),
            !length(list.files(out, all.files=TRUE, no..=TRUE)))
  ids <- c("N", "M", "S")
  covariates <- c("sex", "age", "agesex", "age2", "sexage2", paste0("V",1:10))
  clients <- lapply(ids, function(site) {
    pre <- file.path(base, paste0("all", site))
    read_input <- function(path, header=FALSE)
      read.table(path, header=header, colClasses="character", comment.char="",
                 check.names=FALSE, stringsAsFactors=FALSE)
    dat <- read_input(file.path(base, paste0("input",site,"2.txt")), TRUE)
    fam <- read_input(paste0(pre, ".fam"))
    bim <- read_input(paste0(pre, ".bim"))
    stopifnot(ncol(fam)==6L, ncol(bim)==6L, nrow(bim)==m,
              !anyNA(bim), !anyDuplicated(bim[[2]]),
              all(c("FID","IID",covariates,"phe") %in% names(dat)),
              !anyNA(dat[c("FID","IID")]), identical(dat$FID,fam[[1]]),
              identical(dat$IID,fam[[2]]))
    X <- cbind(Intercept=1, sapply(dat[covariates], as.numeric))
    y <- as.numeric(dat$phe)
    g <- reader(paste0(pre, ".bed"))
    stopifnot(all(is.finite(X)), all(y %in% 0:1), nrow(g)==length(y), ncol(g)==m)
    colnames(g) <- bim[[2]]
    list(X=X, y=y, g=g, bim=bim, id=paste(dat$FID,dat$IID,sep="\r"))
  })
  names(clients) <- ids
  pick <- function(name) lapply(clients, "[[", name)
  key <- unlist(pick("id"), use.names=FALSE)
  stopifnot(length(key)==n, !anyDuplicated(key),
            all(vapply(pick("bim"), identical, logical(1), clients[[1]]$bim)))
  backend <- if (cpp) "cpp" else "R"
  if (cpp) fm_enable_cpp(8L)
  model <- fm_fit_binary_null(pick("X"), pick("y"), backend=backend)
  stopifnot(model$converged)
  result <- fm_step3_masked(model, pick("g"), backend=backend, block_size=512L,
                            n_calibration=30L, seed=2025, q_tol=1e-6)
  stopifnot(all(result$status=="OK"), all(is.finite(result$pval)))
  saveRDS(result, file.path(out, "association_masked.rds"))
  write.table(model$history, file.path(out,"iterations.tsv"), sep="\t", row.names=FALSE)
  writeLines("Completed smoking scan", file.path(out,"COMPLETED"))
}
if (sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  stopifnot(length(args)==2L, requireNamespace("BEDMatrix"))
  run_smoking(args[1], args[2], BEDMatrix::BEDMatrix, cpp=TRUE)
}
