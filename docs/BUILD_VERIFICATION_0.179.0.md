# Build verification v0.179.0

Python reference: statsmodels **0.14.6**, NumPy/SciPy.
Fortran compiler: GNU Fortran **14.2.0** with
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface
-fcheck=bounds -O0`.

| Check | Portable | BLAS/LAPACK |
|---|---:|---:|
| Library sources compiled/reused | 135/135 | 136/136 |
| New and dependent modules rebuilt | 2 | 2 |
| Example/test sources compiled/reused | 379/379 | 379/379 |
| New Python KernelReg reference cases | 210/210 | 210/210 |
| Fixed-bandwidth leave-one-out comparisons | 70/70 | 70/70 |
| New numerical, interface and invalid-input checks | 6,808 passed | 6,808 passed |
| Maximum scaled reference discrepancy | 2.8577e-12 | 2.8577e-12 |
| New test and example | PASS | PASS |
| Recovered delta-method datasets/checks | 240 / 13,525 passed | 240 / 13,525 passed |
| Retained statistical tests/examples | PASS | PASS |

The verifier compiled the two new/modified modules against previously verified
object files, linked and executed the new kernel regression test and example, the
recovered delta-method test/example, and retained
regression and diagnostic suites (28 executed programs in all), and compiled
or reused all 379 test/example
sources in each variant. External variant used `-llapack -lblas`.

Reproduce in either FPM package:

```bash
python tools/generate_kernel_regression_reference.py
python tools/verify_kernel_regression_gfortran.py --all
```

Native Windows FPM was unavailable; `fpm build` has not been run here. This
verification does not guarantee a Windows compiler build.

The complete source release repairs the previously missing
`delta_method.f90` source files referenced by the v0.178.0
umbrella modules. The original v0.178.0 documentation remains unchanged.
