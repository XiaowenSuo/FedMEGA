source("simulations/binary/run.R")
stopifnot(nrow(result)==200L, all(result$pval>=0 & result$pval<=1))
first <- panel
source("simulations/continuous/run.R")
stopifnot(identical(first,panel), nrow(result)==200L, all(result$P>=0 & result$P<=1))
cat("PASS both synthetic alternatives\n")
