# FedMEGA v1.0.0

The manuscript implementation is in [manuscript](https://github.com/XiaowenSuo/FedMEGA/tree/v1.0.0/manuscript). Download the source archive, enter that directory and run the following with R and the openssl package.

~~~sh
Rscript --vanilla demo.R
Rscript --vanilla check.R
~~~

- Binary association testing with a safeguarded variance update and masked score aggregation
- Quantitative association testing with pooled least-squares reference checks
- Synthetic examples, boundary tests, aggregation counts and BMI input checks
- Global-null simulation and reporting scripts, plus optional C++ kernels

All five R checks passed locally using R 4.1.0. The optional C++ example was not verified in this release environment. The three sites share one host and use an identity working relationship matrix. Full study reproduction requires authorized inputs and preprocessing. No participant data are included.
