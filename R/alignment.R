# Shared adapter for the old simulation file layout and real binary traits.
# Source R/load.R first. This remains a single-process site simulation.
fm_read_aligned_binary <- function(pheno_files,bed_files,phenotype,covariates,
                                   sample_id_col=NULL,family_id_col=NULL,
                                   assume_fam_order=FALSE,snp_file=NULL,
                                   bed_reader=function(p) BEDMatrix::BEDMatrix(p)) {
  sites <- names(pheno_files)
  if(is.null(sites) || !identical(names(bed_files),sites)) stop("Named site orders must match.")
  X <- y <- geno <- setNames(vector("list",length(sites)),sites)
  ref <- NULL
  read_table <- function(p,header) read.table(p,header=header,stringsAsFactors=FALSE,
    colClasses="character",check.names=FALSE,comment.char="",quote="")
  for(j in seq_along(sites)) {
    prefix <- sub("\\.bed$","",bed_files[j],ignore.case=TRUE)
    fam <- read_table(paste0(prefix,".fam"),FALSE)
    bim <- read_table(paste0(prefix,".bim"),FALSE)
    dat <- read_table(pheno_files[j],TRUE)
    if(ncol(fam)!=6 || ncol(bim)!=6) stop("FAM/BIM must have six columns.")
    required <- c(phenotype,covariates,sample_id_col,family_id_col)
    if(!all(required %in% names(dat))) stop("Missing phenotype/covariate/ID columns at ",sites[j])
    if(is.null(sample_id_col)) {
      if(!is.null(family_id_col)) stop("family_id_col requires sample_id_col.")
      if(!isTRUE(assume_fam_order)) stop("Specify sample_id_col, or explicitly set assume_fam_order=TRUE after verifying row order.")
      if(nrow(dat)!=nrow(fam)) stop("Phenotype/FAM sample counts differ.")
    } else {
      key <- function(fid,iid) paste(fid,iid,sep="\r")
      a <- if(is.null(family_id_col)) dat[[sample_id_col]] else key(dat[[family_id_col]],dat[[sample_id_col]])
      b <- if(is.null(family_id_col)) fam[[2]] else key(fam[[1]],fam[[2]])
      if(anyNA(a)||anyNA(b)||anyDuplicated(a)||anyDuplicated(b)) stop("Missing/duplicate sample IDs; use FID+IID if needed.")
      k <- match(b,a)
      if(anyNA(k)||length(a)!=length(b)) stop("Phenotype and FAM sample sets differ; reconcile them before fitting.")
      dat <- dat[k,,drop=FALSE]
    }
    nums <- lapply(dat[,c(phenotype,covariates),drop=FALSE],function(v) suppressWarnings(as.numeric(v)))
    if(any(!is.finite(unlist(nums)))) stop("Missing/non-numeric phenotype or covariates; prepare numeric covariates before running.")
    y[[j]] <- nums[[1]]
    if(any(!y[[j]] %in% c(0,1))) stop("Binary phenotype must be explicitly coded 0/1 (not PLINK 1/2).")
    X[[j]] <- cbind(Intercept=rep(1,nrow(dat)),as.matrix(as.data.frame(nums[-1])))
    # Check ID, chromosome, position and ordered alleles. Do not silently flip.
    meta <- bim[,c(1,2,4,5,6),drop=FALSE]
    if(anyNA(meta)||anyDuplicated(bim[[2]])) stop("Missing/duplicate BIM variant metadata.")
    if(is.null(ref)) ref <- meta else if(!identical(meta,ref)) stop("BIM SNP order/position/alleles differ; harmonize before running.")
    geno[[j]] <- bed_reader(bed_files[j])
    if(nrow(geno[[j]])!=nrow(fam)||ncol(geno[[j]])!=nrow(bim)) stop("BED dimensions do not match FAM/BIM.")
    # BEDMatrix's generated column labels can include alleles; BIM IDs are
    # assigned only after validating the ordered metadata across sites.
    colnames(geno[[j]]) <- bim[[2]]
  }
  if(!is.null(snp_file)) {
    ids <- read_table(snp_file,FALSE)
    if(ncol(ids)!=1 || !identical(ids[[1]],ref[[2]])) stop("snp_file must exactly match BIM IDs/order; arbitrary relabeling is not allowed.")
  }
  list(X=X,y=y,geno=geno)
}
