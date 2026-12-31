# Source from the repository root in a fresh R session.
.fm_release_root <- normalizePath(".")
if (!file.exists("R/binary_null.R")) stop("Run from the FedMEGA repository root.")
for (.module in c("binary_null", "aggregation", "binary_score", "binary_masked",
                  "alignment", "continuous", "parallel")) {
  source(file.path("R", paste0(.module, ".R")))
}
rm(.module)
