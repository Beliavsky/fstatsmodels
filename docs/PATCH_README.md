# Incremental v0.212.0 → v0.213.0 patch

Apply this patch over the **complete v0.212.0** FPM project by extracting
the ZIP into the same parent directory. Preserve the `fstatsmodels-main/`
root and allow replacement of the three modified files.

Adds `src/elastic_net.f90`, a reference generator, 36-case fixture,
`test/test_elastic_net.f90`, `example/elastic_net_example.f90`,
`tools/verify_elastic_net_gfortran.py`,
`tools/check_regression_0_213_0.py` and documentation.

Updates the public exports in `src/statsmodels.f90`, version information
in `fpm.toml` and the `README.md`. Does not remove or replace any of the
existing statsmodels algorithm implementations.

See `CONTINUATION_0.213.0.md` and `BUILD_VERIFICATION_0.213.0.md`.

```bash
fpm build
fpm test --target test_elastic_net
fpm run --example elastic_net_example
```

The Linux GNU Fortran checks passed. Native Windows FPM execution was not
available for verification.
