# Release history

## v1.1.0

- Organize the paper code by analysis, with shared R functions and C++ kernels.
- Consolidate duplicate aggregation and genotype-processing files. Preserve BMI-specific validation and block settings.
- Add small synthetic binary and quantitative simulations, the smoking analysis and an allele-alignment test.
- Document the study inputs, numerical tolerances, software versions and data access requirements. Add software citation metadata.
- Run all examples from the repository root. The former manuscript/demo.R entry point is now examples/demo.R. The former manuscript/check.R entry point is now tests/run.R.

The earlier FedBMM and FedLMM code is preserved on the [legacy branch](https://github.com/XiaowenSuo/FedMEGA/tree/legacy). The [v1.0.0 snapshot](https://github.com/XiaowenSuo/FedMEGA/tree/v1.0.0) remains available for exact historical paths.

## v1.0.0

Initial manuscript release with the safeguarded binary fit, quantitative analysis, masked aggregation, BMI application and global-null experiment.
