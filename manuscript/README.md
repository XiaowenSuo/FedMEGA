# FedMEGA association analysis

Run all commands in this directory in a fresh R session. The R example creates three synthetic sites with 480 participants and 73 variants in total. It needs no external data, network service or C++ compiler.

~~~sh
Rscript --vanilla -e "install.packages('openssl', repos='https://cloud.r-project.org')"
Rscript --vanilla demo.R
Rscript --vanilla check.R
~~~

Skip installation if openssl is already available. On Linux, building openssl from source may require OpenSSL development headers. The synthetic R checks ran with R 4.1.0. A successful check ends with **PASS all checks**. Expect small floating-point differences across BLAS implementations. Phenotype seeds are fixed. Mask keys are generated afresh.

## What the examples check

| Entry point | Purpose |
| --- | --- |
| demo.R | Compare masked binary P values with the plaintext score calculation and quantitative estimates, standard errors, t statistics and P values with pooled lm. Both maximum absolute errors must be below 1e-6. |
| test.R | Exercise null phenotype generation, repeatable seeds and report generation on small synthetic matrices. The panel names in this smoke test are labels only. |
| test_boundary.R | Check the zero boundary and agreement from three initial variance values. |
| test_counts.R | Count masked calls and scalar contributions in each trait path. |
| bmi/test.R | Test alignment and inconsistent inputs using an artificial cohort in a temporary directory. |

## Statistical scope

The binary path fits a penalized quasi-likelihood logistic mixed working model with covariance tau times the identity. The safeguarded update in [step2.R](step2.R) checks the score at zero and brackets an interior root when needed. A positive fitted tau alone does not establish heritability. [step3_common.R](step3_common.R) uses a shared weighted genotype projection. The masked wrapper uses 30 calibration markers and seed 2025 by default. Inspect status and use the upper chi-square tail on the log scale for very small probabilities.

For one quantitative observation per participant, the identity covariance leaves only the total residual variance identifiable. [fit.R](fit.R) computes covariate-adjusted least squares with a variant-specific residual variance. The logP column reports minus log10 P. The [BMI implementation](bmi/fit.R) includes separate validation and computational options for the empirical analysis.

## Input contract

Use [demo.R](demo.R) as a template. Source null.R from this directory to load the analysis functions. Supply identically ordered named lists of design matrices, outcome vectors and genotype matrices. Use a full-rank common design with an intercept first. Match sample order within each site. Align variant IDs, positions, allele coding and column order across sites before scanning. Use complete 0/1/2 genotypes, binary outcomes coded 0/1 and finite quantitative outcomes. Keep at least 30 eligible calibration variants. The in-memory example assumes disjoint sample sets.

For authorized PLINK inputs, [alignment.R](alignment.R) provides fm_read_aligned_binary. Provide named vectors of phenotype and BED paths and explicitly name the phenotype, covariate, IID and FID columns. Each BED needs corresponding FAM and BIM files. The BMI script has study-specific filenames and coding requirements, illustrated by its test fixture. Work in a private data directory outside the checkout. Never publish participant records, derived genotypes, fitted objects containing site data, or local input manifests.

## Optional compiled path

Install a compatible C++ toolchain plus Rcpp, RcppArmadillo and RcppParallel. BEDMatrix is needed for PLINK analysis. Run the following to exercise the compiled kernels on synthetic data.

~~~sh
Rscript --vanilla demo.R --cpp
~~~

The recorded Linux global-null environment used R 4.4.3, Rcpp 1.1.2, RcppArmadillo 15.8.0-1, RcppParallel 6.2.1, BEDMatrix 2.0.4 and openssl 2.6.0. The local release checks covered the R backend. The compiled example requires separate verification on a configured machine.

## Global-null experiment

[null.R](null.R) implements phenotype generation and scans. [report.R](report.R) calculates rejection rates, replicate-based Monte Carlo standard errors, exact binomial intervals for any-hit proportions and pointwise QQ envelopes. The paper used 100 draws per panel and trait. The small test does not reproduce study estimates.

For an authorized reproduction, create a fresh private output directory with runs and report subdirectories. Put the absolute path to the panel manifest directory on line one of source.txt in the output directory. Its two input subdirectories are 6k5w_h2_03_run_001 and 15w20w_h2_03_run_001. Each contains inputs.tsv with columns site, input and bed and three rows (N, M, S). Use absolute paths. The source phenotype tables require FID, IID, Gender, PC1 through PC5 and pheno. Their original phenotype is discarded. Panels have 6000 by 50000 and 15000 by 200000 genotypes. Use a new output directory for each design because workers resume existing files.

~~~sh
# Set OUT to the prepared absolute output directory before running.
set -eu
: "${OUT:?Set OUT to a private output directory}"
for lane in 1 2 3 4
do
  Rscript --vanilla null.R "$OUT" "$lane"
done
Rscript --vanilla report.R "$OUT"
~~~

The example runs lanes sequentially. Each lane uses eight SNP threads. Report files include replicates.tsv, calibration.tsv, type1.tsv, qq.tsv and null_QQ.pdf. Do not compare this sequential wall time to a concurrent benchmark.

## Information flow and availability

[aggregation.R](aggregation.R) emulates pairwise masking of selected fixed-point sums with a fixed roster. Binary null-model sums remain plaintext. The host can inspect inputs and keys. This is a single-process research implementation without institutional isolation, dropout recovery or a guarantee against disclosure from released statistics. An identity working matrix does not adjust for off-diagonal kinship.

This directory contains analysis kernels, numerical tests and a null experiment driver. UK Biobank data, GCTA outputs and local cluster launchers are excluded. Recreating the complete study requires authorized inputs and the original study preprocessing. The repository license applies.
