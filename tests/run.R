# Run each test in its own R session to isolate options, RNG and globals.
tests <- c("examples/demo.R", sort(list.files("tests", "^test_.*[.]R$", full.names=TRUE)))
for (test in tests) {
  message("Running ", test)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", test))
  if (status != 0) stop("Failed: ", test)
}
cat("PASS", length(tests), "checks\n")
