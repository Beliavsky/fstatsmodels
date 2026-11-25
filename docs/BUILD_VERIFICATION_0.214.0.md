# v0.214.0 — GNU Fortran compilation and numerical checks

The new module `src/zero_inflated_generalized_poisson.f90`, public umbrella
exports, test `test/test_zigp.f90`, and example `example/zigp_example.f90`
compile using GNU Fortran on Linux with:

```
-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=all -fbacktrace -O0
```

`python tools/verify_zigp_gfortran.py --all` (using cached unchanged
pre-existing source objects and rebuilding modified modules) reports:

```
PASS ZIGP: 18 datasets, 108879 numerical comparisons,
           maximum scaled discrepancy 2.405E-07
PASS v0.214.0: 170 library source units and 453 test/example sources compile
```

The new test and example linked and ran against the assembled library.
The ZIGP-2 example fitted a model and produced finite mixture means and
probabilities. Invalid arguments, inserted intercept handling, and the
constant-inflation default are also tested.

The prior-release regression suites passed against this updated library:
nonlinear LS, truncated generalized Poisson, generalized Poisson, treatment
effects, SUR, GLS, MNLogit, beta regression, exact and projected Gaussian
processes, Student-t regression, truncated Poisson, truncated NB and
elastic-net regression.

**Verification limits:** The compilation check reuses unchanged compiled
objects from the previous v0.213.0 verification rather than claiming every
source unit was freshly compiled for v0.214.0. The historical runtime test
suite is not exhausted by `--all`, which compiles the old tests but runs the
new test and example. Native Windows `fpm build` and `fpm test` have not been
executed because `fpm` is not installed in this environment.
