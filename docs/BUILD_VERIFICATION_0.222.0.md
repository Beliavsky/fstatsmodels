# Build verification — fstatsmodels v0.222.0

Environment: GNU Fortran (Linux), strict source compilation in Fortran 2018
mode. Native Windows FPM execution has not been performed.

The numerical reference generator uses Python statsmodels 0.14.6.

## Focused result

- `test/test_glm_influence.f90`: 72/72 deterministic Python reference cases
- 100,296 numerical comparisons passed; maximum scaled error 9.3089e−09
- Six families, both observed and expected curvature, offsets and exposures
- `example/glm_influence_example.f90`: executable example
- New source compiles with `-O3 -march=native -Wall -Wextra`

## Full build

- `python tools/verify_glm_influence_gfortran.py --all --jobs 8`:
  **PASS: 178 library units and 469 test/example sources compile**.
- `python tools/verify_glm_influence_regressions.py`:
  **PASS: all 12 selected earlier-release runtime suites**, including AR moment
  estimators, Burg AR, kernel regression, conditional KDE, fixed-alpha NB GLM,
  power-variance GLMs, SUR, MNLogit, Student-t regression, generalized Poisson,
  and elastic-net regression.
- The GLM influence test was rerun with additional invalid-input checks after
  the all-source compilation, and passed again.
- The standalone source compiles with
  `gfortran -std=f2018 -O3 -march=native -Wall -Wextra -Werror=implicit-interface`
  without compiler warnings.
- The GNU linker emits an **executable-stack warning for an existing**
  `count_restricted.o` object during linking of whole-library tests. The
  warning is not caused by the new GLM influence module and does not fail
  the tests; it is not addressed in this algorithm-focused release.

### Reproduction

```bash
python tools/generate_glm_influence_reference.py
python tools/verify_glm_influence_gfortran.py --all --jobs 8
python tools/verify_glm_influence_regressions.py
```

The full clean compilation and focused numerical tests were performed with
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=all -O0`.
The reference oracle is Python statsmodels 0.14.6, and the generated test
fixture contains 72 deterministic datasets.

## Scope of verification

The full project compiles all library and test/example sources, but the
complete historical runtime suite is not executed. Previously implemented
algorithms are checked by selected regression tests. Results do not establish
native Windows FPM compatibility or portability beyond the exercised compiler.
