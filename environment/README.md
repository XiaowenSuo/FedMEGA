# Software environment

The portable examples use base R and the openssl R package. The local R tests ran on Windows with R 4.1.0 and openssl 2.0.6. The versions below describe the separate Linux global-null experiment recorded by sessionInfo(). They are a reference for replication, not a dependency lockfile.

| Component | Recorded version | Role |
| --- | --- | --- |
| Ubuntu | 20.04.6 LTS | Analysis host |
| R | 4.4.3 | Runtime |
| openssl | 2.6.0 | Mask generation |
| BEDMatrix | 2.0.4 | PLINK input |
| Rcpp | 1.1.2 | Compiled code interface |
| RcppArmadillo | 15.8.0-1 | Binary null-model kernel |
| RcppParallel | 6.2.1 | Parallel SNP kernels |

## Optional compiled backend

Install an R-compatible C++ compiler and build tools. On Linux, source installation can also require development headers for OpenSSL, BLAS and LAPACK. On Windows use the Rtools release matching your R installation.

~~~sh
Rscript --vanilla -e "install.packages(c('openssl','BEDMatrix','Rcpp','RcppArmadillo','RcppParallel'), repos='https://cloud.r-project.org')"
Rscript --vanilla examples/demo.R --cpp
~~~

This installs available package versions from CRAN. Record package versions and sessionInfo() for each run. Source files compile in a temporary directory. Use independent cache directories for concurrent BMI processes. The compiled path is optional for the synthetic examples and required by the study-scale launchers.

GCTA is an external comparator. The application scripts consume existing summary statistics. They do not download or execute GCTA.
