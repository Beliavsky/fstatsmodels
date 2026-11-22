# v0.199.0 build and numerical verification

- Base archive: complete v0.198.0 release.
- New module: `src/ros.f90`, imported/exported by `src/statsmodels.f90`.
- Toolchain: GNU Fortran 14.2.0, `-std=f2018`,
  `-Werror=implicit-interface`, `-fcheck=all`, `-O0`.
- New and modified modules rebuilt; previously verified v0.198.0 objects reused
  for unchanged modules. All modules are resolved in dependency order.
- Portable: **153/153** library modules compiled/reused.
- BLAS/LAPACK: **154/154** library modules compiled/reused.
- **419/419** example/test source files compiled or reused in *each* variant.
- **420/420** Python statsmodels 0.14.6 reference data sets passed per variant.
- **78,948** Fortran reference and validation comparisons passed per variant.
- Largest scaled discrepancy: **2.22e-15** per variant.
- Both variants passed 11 retained/new runtime programs (ROS reference test,
  ROS example, innovations estimator, innovations MLE, Hannan–Rissanen,
  MICE, Bayesian MI, OLS, discretized count distributions,
  descriptive statistics, Poisson-rate example).
- Existing source objects emitted linker executable-stack warnings; no
  new runtime or compilation failures were observed.

Reproduce from either package root:

```bash
python tools/verify_ros_gfortran.py --all
```

For incremental compilation against the verified v0.198.0 cache:

```bash
python tools/verify_ros_gfortran.py --all --cache /path/to/v0.198.0-build
```

Native Windows `fpm build` was unavailable and was not run.
