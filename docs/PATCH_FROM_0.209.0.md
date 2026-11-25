# Updating from v0.209.0 to v0.210.0

The accompanying `fstatsmodels_fortran_0.210.0_patch_from_0.209.0.zip`
contains only new or modified paths, relative to the `fstatsmodels-main/`
project tree. Extract the patch **over a clean v0.209.0 copy**, preserving
its folder structure. Alternatively extract the full v0.210.0 ZIP.

The patch adds the GP-1/GP-2 regression source, test and example, Python
reference generators and fixtures (including negative-dispersion checks),
plus updated metadata, public umbrella exports and documentation.

No prior source modules were deleted. To verify the updated package:

```bash
fpm build
fpm test --target test_generalized_poisson
fpm run --example generalized_poisson_example
```

The independent GNU Fortran build verifier is
`python tools/verify_generalized_poisson_gfortran.py --all`.
