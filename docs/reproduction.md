# Reproducing the analyses

Run commands from the repository root using a fresh R session. See the [environment guide](../environment/README.md) for dependencies. The public tests and examples generate data locally. The study-scale commands require approved access to prepared files.

## 1. Public checks

~~~sh
Rscript --vanilla examples/demo.R
Rscript --vanilla simulations/binary/run.R
Rscript --vanilla simulations/continuous/run.R
Rscript --vanilla tests/run.R
~~~

The [shared generator](../simulations/synthetic.R) creates 900 independent synthetic participants, 200 markers and 20 causal variants. It projects the genetic score off the covariates, scales it to variance 0.3, adds the covariate score and Gaussian noise, and thresholds the liability for the binary trait. The scripts print discoveries and power at 0.05 divided by the number of markers. These examples illustrate the model with independent simulated genotypes. They cannot regenerate the study-specific linkage patterns or the full power tables.

| Check | Expected behavior |
| --- | --- |
| [Demo](../examples/demo.R) | Masked binary versus plaintext and quantitative versus pooled estimates agree within 1e-6 |
| [Boundary](../tests/test_boundary.R) | Nonpositive boundary scores and three starting values give the expected solutions |
| [Counting](../tests/test_counts.R) | Masked call counts and scalar totals match the formulas for both traits |
| [Global null](../tests/test_global_null.R) | Three draws per group yield 28 threshold summaries |
| [Alternatives](../tests/test_simulations.R) | Both scans use the same synthetic causal panel |
| [Smoking](../tests/test_smoking.R) | Reordered summary records and one allele reversal align correctly |
| [BMI](../tests/test_bmi.R) | Synthetic pilot and full scans agree with checks and reject inconsistent inputs |

The suite uses temporary directories. The numerical tests check implementations against their stated references. The simulated GCTA-format records test the comparison code only.

### Site-count check

From the repository root, run the following command on the main branch. This standalone check was added after the v1.1.0 release and uses its unchanged R kernels.

~~~sh
Rscript --vanilla tests/test_site_count.R
~~~

An optional output filename saves the twelve rows as a tab-separated table. The test uses one synthetic dataset with 6,000 participants and 128 markers. The same rows, outcomes and covariates are partitioned across 2, 3, 4, 5, 10 and 20 sites. The equal design assigns equal numbers of participants. The unequal design uses weights 1 through J with rounded cumulative boundaries.

For each trait, the reference is the equal three-site partition. The test compares each masked scan with that reference and requires absolute differences below 1e-6 for the binary working variance and both sets of P values. The reference row compares with itself. The study scripts retain their original three-site input layouts. To change J, follow the named-list construction in [the test](../tests/test_site_count.R). These are single-host numerical checks, not measurements of network scalability or dropout recovery.

## 2. Shared input contract

Source [R/load.R](../R/load.R) to load the functions. Follow [examples/demo.R](../examples/demo.R) for a complete in-memory run. Supply disjoint sites in the same named order for every input. Within a site, match rows by participant. Use a full-rank design with an intercept first, finite covariates and a binary 0/1 or quantitative response. Align genotypes by chromosome, position, identifier and ordered alleles. Use complete 0/1/2 dosages and at least 30 usable markers for binary calibration. Check the binary status column before interpreting a scan.

For [PLINK alignment](../R/alignment.R), supply named vectors of phenotype and BED paths with matching FAM and BIM files. Use whitespace-separated unquoted phenotype headers, including FID and IID. Store all restricted inputs and results outside the repository. Do not share model objects containing individual data.

## 3. Global-null experiment

The manuscript used 100 draws per trait per panel and no causal effects. Each panel reuses genotypes and covariates. The binary model generates Bernoulli outcomes with mean probability 0.30. The quantitative model adds independent noise of variance 0.90. This experiment evaluates FedMEGA alone.

Create two subdirectories under a private panel directory named **6k5w_h2_03_run_001** and **15w20w_h2_03_run_001**. Each needs an inputs.tsv manifest with columns **site**, **input**, **bed** and rows N, M and S. Use absolute file paths. Input tables require FID, IID, Gender, PC1 through PC5 and pheno. The original phenotype is discarded after validation. The expected panels are 6,000 × 50,000 and 15,000 × 200,000.

Set PANELS to that directory and OUT to a new, private output path. Run in Bash with the compiled dependencies installed.

~~~bash
set -eu
: "${PANELS:?Choose the panel directory}" "${OUT:?Choose a new output path}"
mkdir -m 700 "$OUT"
mkdir "$OUT/runs" "$OUT/report"
printf '%s\n' "$PANELS" > "$OUT/source.txt"
for lane in 1 2 3 4
do
  Rscript --vanilla simulations/global_null/run.R "$OUT" "$lane"
done
Rscript --vanilla simulations/global_null/report.R "$OUT"
~~~

To resume unchanged inputs, rerun the loop and reporting command. Each lane skips existing completed files and uses eight SNP threads. The commands above run lanes sequentially. The report contains replicates.tsv, calibration.tsv, type1.tsv, qq.tsv and null_QQ.pdf. For Table 7 and Tables S6–S7, distinguish per-marker rejection rates from the fraction of scans with at least one hit. Figure S8 uses pointwise empirical quantiles across replicates.

## 4. UK Biobank analyses

Set BASE to the directory of authorized, preprocessed inputs. For sites N, M and S, provide allN.bed, allM.bed and allS.bed with matching FAM and BIM files. The prepared design uses sex, age, agesex, age2, sexage2 and V1 through V10. The scripts expect the study's original coding and scaling.

**Smoking status.** Provide inputN2.txt, inputM2.txt and inputS2.txt with FID, IID, the design columns and binary phe. Rows must follow FAM order. The comparison reads the existing gctabinary.fastGWA file, matches alleles and checks 97,007 participants, 296,769 variants and 801 reversals. Create separate empty directories for SMOKE and COMPARE.

~~~sh
Rscript --vanilla applications/smoking.R "$BASE" "$SMOKE"
Rscript --vanilla applications/compare_smoking.R "$SMOKE" "$BASE" "$COMPARE"
~~~

The scan saves association_masked.rds and iterations.tsv. Comparison outputs include agreement.tsv, discoveries.tsv and a PDF. The archived GCTA summary permits output comparison only. Original central inputs could not be independently verified.

**Body mass index.** Provide inputN_bmi.txt, inputM_bmi.txt and inputS_bmi.txt with the same headers and quantitative phe. Also supply the smoking input files for sex coding, phe_bmi.txt, cov_bmi.txt, sex.txt and gctaquan.fastGWA. Central files begin with FID and IID. The script verifies the study-specific 34, 18 and 16 discordant main effects. Use new, separate empty directories for PILOT and FULL and a writable CACHE.

~~~sh
Rscript --vanilla applications/bmi.R "$BASE" "$PILOT" "$CACHE" pilot
Rscript --vanilla applications/bmi.R "$BASE" "$FULL" "$CACHE" full
~~~

Review the pilot alignment and pooled comparison before running the full analysis. The full output includes results.rds, agreement.tsv, discoveries.tsv and sex_alignment.tsv. A failed study-specific check requires investigation of the input preparation.

## 5. Version history

The [v1.0.0 archive](https://github.com/XiaowenSuo/FedMEGA/tree/v1.0.0) contains the earlier manuscript directory layout. The [legacy implementation](https://github.com/XiaowenSuo/FedMEGA/tree/legacy) predates the safeguarded estimator. Avoid mixing files across these versions.
