# Proposed supplementary algorithms (deferred)

Priority is completing the Python statsmodels translation. These are separate
extensions, not missing translations, as of the 0.14.6 baseline. Recheck upstream
availability and the implemented inventory before beginning a new project.

| Priority within extensions | Candidate | Rationale and reference |
|---|---|---|
| Medium | Frequency-weighted GLM marginal effects and delta-method covariance | Upstream `GLMResults.get_margeff` explicitly does not support observation weights as of 0.14.6 and the reviewed development docs; define weighted overall/mean/median evaluation, separate precision from target-population weights, and verify integer-frequency row replication. See [upstream documentation](https://www.statsmodels.org/dev/generated/statsmodels.genmod.generalized_linear_model.GLMResults.get_margeff.html). |
| High | Auto-distance covariance and correlation; multivariate serial-independence tests; kernel lag weighting and valid bootstrap | R [dCovTS](https://cran.r-project.org/package=dCovTS); Zhou (2012), *Measuring nonlinear dependence in time-series, a distance correlation approach*. Reuse `dist_dependence` and whole-row permutation under IID; implement published calibration separately. |
| High | Higher-order joint-lag serial independence, beyond pairwise tests | Extend v0.344.0 to jointly stacked lags; distinguish pairwise independence from joint independence. |
| High | Bai–Perron partial structural changes, supF tests, break-date confidence intervals | Bai and Perron (2003), *Computation and analysis of multiple structural change models*. Existing pure-break solver is v0.325.0. |
| Medium | Dependence-aware MDD/partial MDC inference and formal rank testing | Shao and Zhang (2014); Lee and Shao (2018); Park, Shao and Yao (2015). Bootstrap rank stability is not a formal rank test. |
| Medium | VMDDM rank inference and CUC specification tests | Lee and Shao (2020); complement v0.335.0–v0.337.0. |
| Medium | Multivariate spectral tests: joint-lag conditioning, bandwidth selection and model-refitted inference | Escanciano and Velasco (2006); extend v0.343.0, calibrating any data-driven selection. |
| Medium | Hong's original asymptotic generalized spectral test and automatic lag/bandwidth weighting | Hong (1999), DOI 10.1080/01621459.1999.10473874. The finite-lag Gaussian/permutation test already exists; do not conflate the two. |
| Medium | Joint ARMA and fractional-integration estimation, exact stationary ARFIMA forecasting | Extend v0.323.0's conditional Whittle fit and zero-presample forecast. See R `fracdiff` and `arfima`. |
| Low | Exact finite-sample maximum-modulus inference and automatic variance-ratio horizon selection | Chow and Denning (1993); Kim (2006). Current asymptotic and bootstrap tests already available. |
| Low | More scalable high-dimensional integrated conditional-mean tests and MDD | Approximation/acceleration of existing methods; prefer verified error bounds. |

Avoid counting any of this work as translated upstream coverage. See
[implemented extensions](IMPLEMENTED_EXTENSIONS.md) for previously completed work.
