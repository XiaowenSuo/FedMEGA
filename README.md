# FedMEGA

**Federated genome-wide association testing for binary and quantitative traits**

[Reproduction guide](docs/reproduction.md) · [Methods](docs/methods.md) · [Environment](environment/README.md) · [Citation](CITATION.cff) · [Release history](CHANGELOG.md)

FedMEGA combines site-level cross-products to estimate one covariate adjustment across cohorts. This repository accompanies *FedMEGA for federated association testing of binary and quantitative traits*. It includes a logistic mixed working model for binary traits, a least-squares analysis for quantitative traits and numerical checks of masked aggregation.

## How many sites can participate?

**The core functions accept a configurable number of sites (J ≥ 2).** The main simulations and UK Biobank analyses used three emulated sites (N, M and S) on one host. Those names and file layouts belong to the study scripts. For a different site count, pass one named entry per site to the core functions, as in the [site-count test](tests/test_site_count.R).

Choose the roster before each aggregation session. All listed sites must contribute throughout that session. Changing membership requires a fresh session. The [numerical check](docs/reproduction.md#site-count-check) covers 2, 3, 4, 5, 10 and 20 sites with equal and unequal sample sizes.

## Quick start

Run the following commands with Git and R installed. The example creates its own genotypes and outcomes. No UK Biobank files, GCTA installation or C++ compiler are needed for the R tests.

~~~sh
git clone --branch main --depth 1 https://github.com/XiaowenSuo/FedMEGA.git
cd FedMEGA
Rscript --vanilla -e "install.packages('openssl', repos='https://cloud.r-project.org')"
Rscript --vanilla examples/demo.R
Rscript --vanilla tests/run.R
~~~

If you downloaded the source archive, open a terminal in the extracted repository root and start at the R commands. Skip installation if the R package **openssl** is available.

The [example](examples/demo.R) generates 480 participants at three sites and tests 73 variants. It compares binary P values against the plaintext calculation and quantitative estimates, standard errors, t statistics and P values against pooled R linear regression. Both maximum absolute differences must be below 0.000001. The test suite ends with **PASS 8 checks**.

## Find an analysis

| Question | Implementation | Inputs |
| --- | --- | --- |
| How does the binary variance update handle zero? | [Null fit](R/binary_null.R) · [Boundary tests](tests/test_boundary.R) | Synthetic |
| How are the masked sums used? | [Aggregation](R/aggregation.R) · [Contribution counts](tests/test_counts.R) | Synthetic |
| How do I run a scan with causal variants? | [Binary](simulations/binary/run.R) · [Quantitative](simulations/continuous/run.R) | Synthetic examples |
| How was global-null calibration measured? | [Scan](simulations/global_null/run.R) · [Report](simulations/global_null/report.R) | [Small synthetic test](tests/test_global_null.R) or authorized panels |
| How were UK Biobank results compared? | [Smoking](applications/smoking.R) · [GCTA comparison](applications/compare_smoking.R) · [BMI](applications/bmi.R) | Authorized files |

Read the [reproduction guide](docs/reproduction.md) for commands, input schemas, expected outputs and the limits of each experiment. Shared R functions are loaded by [R/load.R](R/load.R). Optional compiled kernels live in [src](src).

## Scope and data access

The implementation executes all site roles on one host. The host can inspect participant inputs, mask keys and plaintext binary null-model sums. The identity working relationship matrix does not model off-diagonal kinship. The [methods note](docs/methods.md) describes what these choices imply.

Access to participant-level data requires [UK Biobank approval](https://www.ukbiobank.ac.uk/). The repository excludes participant records and study-specific GCTA results. Keep data and outputs outside the checkout.

## Citation and license

Cite the software version used for your analysis via [CITATION.cff](CITATION.cff). This repository is licensed under [GPL-3.0-only](LICENSE).
