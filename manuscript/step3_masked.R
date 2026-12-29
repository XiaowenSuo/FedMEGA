fm_step3_masked <- function(null,geno,snp=NULL,n_calibration=30L,seed=2025,
                            block_size=2048L,q_tol=1e-6,scale=1e8,backend=c("R","cpp")) {
  backend <- match.arg(backend)
  if (is.null(names(null$site_X))) stop("Masked mode requires named sites.")
  aggregator <- fm_masked_aggregator(names(null$site_X),scale)
  out <- fm_step3(null,geno,snp,n_calibration,seed,block_size,q_tol,aggregate=aggregator,backend=backend)
  attr(out,"aggregation") <- "pairwise_masked_same_process_simulation"
  attr(out,"encoding_scale") <- scale
  attr(out,"per_aggregate_rounding_bound") <- attr(aggregator,"per_aggregate_rounding_bound")
  out
}
