# FedMEGA

**Federated genome-wide association testing for binary and quantitative traits**

[Analysis guide](manuscript/README.md) · [Synthetic example](manuscript/demo.R) · [Release notes](CHANGELOG.md) · [License](LICENSE)

FedMEGA estimates a common covariate adjustment from site-level cross-products. The manuscript implementation emulates three sites in one process. It uses an identity working relationship matrix and masks selected sums during association testing.

## Run the synthetic example

Install R and the R package **openssl**. In a terminal at the repository root, run

~~~sh
cd manuscript
Rscript --vanilla demo.R
Rscript --vanilla check.R
~~~

The example generates 480 synthetic participants and 73 variants. It compares masked binary P values with plaintext calculations and quantitative results with pooled linear regression. The full check ends with **PASS all checks**. No UK Biobank data or compiler is needed for these R checks.

## Manuscript code

| Analysis | Start here |
| --- | --- |
| Binary logistic mixed working model | [Safeguarded variance update](manuscript/step2.R) and [association test](manuscript/step3_common.R) |
| Quantitative traits | [Least squares with a shared projection](manuscript/fit.R) and [BMI workflow](manuscript/bmi/ukb.R) |
| Pairwise masking | [Aggregation](manuscript/aggregation.R) and [contribution counts](manuscript/test_counts.R) |
| Global-null calibration | [Generate phenotypes and scan](manuscript/null.R) and [summarize results](manuscript/report.R) |
| Optional C++ acceleration | [Kernels](manuscript/Rcpp) and [installation notes](manuscript/README.md#optional-compiled-path) |

The host has access to inputs, mask keys and plaintext binary null-model sums. This implementation evaluates statistical and numerical behavior on one host. It does not provide isolation between institutions or model off-diagonal kinship. With one quantitative observation per participant and identity covariance, only the total variance is identifiable.

## Data and previous versions

Participant-level genotypes and phenotypes are excluded. Access requires [UK Biobank approval](https://www.ukbiobank.ac.uk/). See the [input contract](manuscript/README.md#input-contract) for authorized data.

The original [code](code), [scripts](scripts) and [environment](environment) directories preserve earlier FedBMM and FedLMM analyses. Use the **manuscript** directory for the v1.0.0 analysis and tests.
