# Applying the v0.209.0 incremental patch

Use the patch archive **only** on an unmodified v0.208.0 source tree.
The ZIP members retain the `fstatsmodels-main/` root directory. Extract the
patch into the **parent directory** of your existing `fstatsmodels-main/`
and allow its changed files to overwrite the earlier copies.

The full v0.209.0 archive can be extracted separately instead.

After patching, use the project-root directory and run:

```bash
fpm build
fpm test --target test_treatment_effects
fpm run --example treatment_effects_example
```

Fortran verification without FPM is also provided in
`tools/verify_treatment_effects_gfortran.py`.
