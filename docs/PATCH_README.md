# Incremental v0.183.0 → v0.184.0 patch

Apply over the published **complete v0.183.0** archive.
Contains only new and modified files under their original names and paths.

- Add `src/empirical_distribution.f90` in both variants.
- Export the new routines and result types from the umbrella `statsmodels` module.
- Update both FPM package versions to 0.184.0.
- Add the Python reference generator, 660-case reference fixture,
  new Fortran test, standalone example, build verifier and documentation.
- Preserve existing discrete count distribution and all other algorithms.

See `CONTINUATION_0.184.0.md` and `BUILD_VERIFICATION_0.184.0.md`.
Test: `python tools/verify_empirical_distribution_gfortran.py --all`.
Native `fpm build` was not available in the verification environment.
