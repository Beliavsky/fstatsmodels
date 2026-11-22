# Statsmodels-to-Fortran v0.166.0 — lag matrices and deterministic trends

## New algorithms and module

This release introduces `src/tsatools.f90`, covering four
NumPy-oriented utilities from `statsmodels.tsa.tsatools`: `lagmat`, `lagmat2ds`,
`add_trend`, and `detrend`. They are reexported by `statsmodels_tsa` and the
umbrella `statsmodels` module in both the original and portable FPM variants.
No new third-party dependencies have been added.

### `lagmat(x, maxlag, trim, original, leads, status)`

Accepts a 1-D or 2-D real(real64) input, with observations along rows and
variables along columns. Generates an array of observations at lags
`1:maxlag`, or lags `0:maxlag` when `original='in'`. The options are:

- `trim`: `forward` (default), `backward`, `both`, or `none`. Padding is zero.
- `original`: `ex` (default, omit lag zero), `in` (include lag zero), or `sep`
  (lag zero returned in the optional allocatable `leads(:,:)` output).
- `status`: optional integer, zero for success and one for invalid inputs.

`lagmat_result(x, maxlag, trim, original)` returns a `lagmat_results` object
containing allocatable `lags`, `leads`, `status`, and `message`. Both APIs
support vector and matrix inputs; the output is always rank two.

### `lagmat2ds(x, maxlag0, maxlagex, dropex, trim, status)`

Groups lagged columns by variable, not by lag, following Python statsmodels.
The first variable contributes lags `0:maxlag0`; remaining variables
contribute lags `dropex:maxlagex`. `maxlagex` defaults to `maxlag0` and
`dropex` defaults to zero. The largest requested lag determines the temporal
trimming for every variable. Vector and matrix inputs are supported.

### `add_trend(x, trend, prepend, has_constant, status)`

Adds deterministic terms for `trend='n'/'c'/'t'/'ct'/'ctt'`, using time values
1 through n. The optional `prepend` controls whether new terms appear before
or after the data. The `has_constant='skip'/'raise'/'add'` policy matches the
NumPy path in statsmodels: a nonzero constant column can suppress the added
intercept, trigger an error, or be ignored. Vector and matrix input both
produce two-dimensional output.

### `detrend(x, order, axis, status)`

Removes a polynomial of degree `order` (default 1), using the residual of a
least-squares projection. Rank-two inputs support Python axis 0 (fit along
rows, default) and axis 1 (fit along columns); rank-one inputs return a
vector. Internally, a scaled polynomial basis and reorthogonalized QR avoid
forming ill-conditioned normal equations. For order >= sample length-1, the
projection spans all observations and the returned residual is zero.

## Verification

`tools/generate_tsatools_reference.py` creates `test/fixtures/tsatools_reference.dat`
using Python statsmodels 0.14.6 and NumPy 2.3.5. The Fortran test covers:

| Kind | Cases |
|---|---:|
| `lagmat` (different original and trim options) | 420 |
| `lagmat2ds` (different lag ranges and dropped exogenous lags) | 410 |
| `add_trend` (constant policies and term order) | 400 |
| `detrend` (degrees 0-4, both axes) | 420 |
| **Total** | **1,650** |

Both package variants pass **315,933 numerical/shape/status/interface checks**
with a maximum scaled discrepancy of **2.5008e-11**, where the scaling is
`abs(actual-reference)/(1+abs(reference))`. Additional invalid-argument
cases cover excessive/negative lags, invalid trim/original options, a
constant column with `has_constant='raise'`, negative trend order, and
invalid detrending axis.

The complete strict GNU Fortran build compiled **126/126 modules** in the
portable variant and **127/127** in the original variant, with flags
`-std=f2018 -ffree-line-length-none -Werror=implicit-interface -fcheck=bounds -O0`.
Both new interfaces link through `statsmodels` and pass their example,
previous FFT/filtertools suites, and 20 retained time-series/diagnostics
regression suites. The original variant links `-llapack -lblas`.

From either FPM root:

```sh
python tools/generate_tsatools_reference.py
python tools/verify_tsatools_gfortran.py
```

The Fortran test and example can be found in `test/test_tsatools.f90` and
`example/tsatools_example.f90`. The generator and fixture are shipped in
both project variants.

## Scope and limitations

The new APIs implement numerical `real(real64)` arrays, not pandas
DataFrame/Series indexing and column labels. `lagmat` currently accepts an
integer maximum lag, matching statsmodels 0.14.6; statsmodels 0.15.1 additionally
accepts explicitly selected lag arrays, which may be implemented later.
Negative lags, empty inputs, and excessive maximum lags are rejected with
status 1. Very high polynomial orders should be used with care, as in other
polynomial regression methods. These packages are compiled with GNU Fortran
on Linux; native Windows FPM builds remain **untested**.

## Recommended next algorithm additions

Implement the remaining `statsmodels.tsa.tsatools.add_lag` function and the
statsmodels 0.15 explicit-lag-list option of `lagmat`, followed by further
statistical algorithms in other subpackages. Prioritize distinct algorithms
over refining existing estimators' infrastructure.
