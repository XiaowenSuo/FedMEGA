for (f in c("demo.R","test.R","test_boundary.R","test_counts.R","bmi/test.R")) {
  cat("Running",f,"\n")
  rc <- system2(file.path(R.home("bin"),"Rscript"),
                c("--vanilla","-e",shQuote(sprintf("setwd('%s');source('%s')",dirname(f),basename(f)))))
  if (rc != 0) stop("Failed: ",f)
}
cat("PASS all checks\n")
