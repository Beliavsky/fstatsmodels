# v0.201.0 verification (2026-11-23)

The v0.200.0 package was extended with an independently implemented
Apache-2.0-attributed projected-process sparse Gaussian-process module,
DTC and FITC methods, and the corresponding test, example, reference
generator, fixtures, and documentation.

## Compiler and checks

- GNU Fortran with `-std=f2018 -ffree-line-length-none
  -Werror=implicit-interface -fcheck=all -fbacktrace -O0`.
- All **157** library modules are in the dependency-checked compilation
  graph, including the new `statsmodels_gp_projected` module and the changed
  umbrella module `statsmodels`.
- **427** tests/examples compile or have unchanged cached compiler objects;
  new test/example sources were freshly compiled. Unchanged existing objects
  were verified in the prior complete build and reused here. This is *not*
  a claim of a second fully clean rebuild of every legacy program.
- New sparse GP verifier: **5,837** independent NumPy comparisons across
  **126** reference scenarios. Maximum scaled error **6.3926e-11**.
- Large-data check: both DTC and FITC fitted and predicted for **1,200**
  training observations with only **12** inducing points.
- Regression tests: **5,719** ProcessMLE comparisons, **5** ProcessMLE
  optimization references, **2,024** exact-GP comparisons all passed.
- `gp_projected_example` was separately compiled, linked to the full library
  and executed with the following values:

```
FITC log likelihood:   -5.8251868
FITC predictive means:   -0.793217   0.022986   0.825800
FITC latent variances:    0.035214   0.150951   0.169351
FITC noisy variances:    0.055214   0.170951   0.189351
Exact log likelihood:   -4.7782459
```

Run from the repository root:

```
python tools/generate_gp_projected_reference.py
python tools/verify_process_regression_gfortran.py
python tools/verify_process_regression_gfortran.py --all
fpm build
fpm test
fpm run --example gp_projected_example
```

Python and NumPy are required only to regenerate the reference fixtures.
The fixtures are included so all tests work without Python. The `--all`
compiler checker reuses unchanged previously compiled objects from its
selected build directory for incremental verification.

## Environment limitations

`fpm` is not installed in the verification environment; native Windows
`fpm build` and `fpm test` remain untested here. The linker emitted a
warning for a preexisting `count_restricted.o` requesting an executable
stack; this is unrelated to the new sparse-GP module. FITC and DTC
are mathematical approximations, not substitutes for exact-GP uncertainty
calculations when the inducing set does not adequately cover the data.
