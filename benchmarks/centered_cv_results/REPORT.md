# Synthetic centered-solver and aggregation investigation

## Recommendation

**Not ready for production integration.** The centered solver and exact aggregation
agree in the tested scenarios, and the centered solver improves the problematic
systems examined here. However, Gaussian underflow still produces missing fits,
the alternate log-scaled calculation has different failure cases, and results
remain conditional on the tested data, platform, and tolerance. Integration or
any change to the numerical failure policy requires separate approval.

All data were generated synthetically. No production code, statistical defaults,
research data, or previous results were changed.

## Implementation and decisions

The separate C prototype caches Gaussian weights once per target, then uses two
passes for centered weighted moments. Its cache is O(n) for child inputs or O(G)
for grouped inputs; it allocates no quadratic matrix. Anchored differences and
`long double` accumulators reduce cancellation. On this Windows Rtools build,
`long double` has 16 bytes of storage and a 64-bit mantissa; other platforms
may behave differently.

The main experiments use the original direct Gaussian calculation. The
separately approved log-scaled mode is diagnostic only. Both retain observation
weights, fold exclusion, slope bandwidth scaling, the original CV loss divided
by the original n, the existing interval [0.0005, 1.5], and default `optimise()`
settings. Grouped scores use `(G * grouped_score + A) / n`. The prototype
returns missing for no positive training weights, all numerical kernel weights
zero, computed zero variance, or non-finite coefficients. Status codes 1--4
distinguish these cases. No regularization, fallback, support exclusion, kernel
truncation, or bandwidth restriction was added.

Agreement means absolute error <= 1e-5 + 1e-5 times the absolute reference,
with matching missing/non-finite patterns. This is the previously approved
criterion, not evidence of exact floating-point equality.

## Full CV and fitted curves

Twelve previous synthetic scenarios were rerun, including skewed exposure,
sparse support, unbalanced folds, zero weights, unequal clusters, and no
compression. Across the four pairings, 1,368 comparisons covered selected
bandwidths, held-out intercepts and slopes, and corrected objectives at six
fixed bandwidths plus each implementation's selected bandwidth. Full search
traces, warnings, group-level coefficients, and curves are saved separately.

| Comparison | Passed comparisons | Interpretation |
|---|---:|---|
| A original child vs B original group | 327/342 | 15 discrepancies |
| C centered child vs D centered group | 342/342 | Primary aggregation comparison |
| A original child vs C centered child | 312/342 | Different numerical behavior/failure policy |
| B original group vs D centered group | 312/342 | Different numerical behavior/failure policy |

C vs D also passed all 48 final-curve comparisons (intercepts and slopes, with
independently selected bandwidths and with a common centered-child bandwidth).
The largest sampled C/D absolute differences were 3.57e-10 for held-out
intercepts, 2.17e-9 for slopes, 7.22e-16 for corrected objectives, and 1.11e-8
for selected bandwidths. These maxima come from different comparisons.

In the skewed scenario the selected bandwidths were:

| Implementation | Bandwidth | Objective at selected bandwidth |
|---|---:|---:|
| A original child | 0.032054342828933956 | 0.0684295954 |
| B original group | 0.032223539739439491 | 0.0684429728 |
| C centered child | 0.032062089835765452 | 0.0684940097 |
| D centered group | 0.032062089835765452 | 0.0684940097 |

These are not interchangeable accuracy scores: the original objectives are
numerically unstable at nearby bandwidths. At independently selected
bandwidths, the skewed A/B final curves differed by at most 0.001251 in
intercept and 0.02560 in slope on the 100-point grid. At the same bandwidth,
all four skewed final curves passed the criterion; selected-bandwidth
differences therefore matter separately from fixed-bandwidth curve differences.
The [curve plot](skew_curves.svg) includes the true synthetic response.

## Local numerical accuracy and exposure support

The 33 sampled discrepant exposure/fold/bandwidth systems include the prior
problematic scenarios. On these systems, both C and D passed the approved
intercept and slope criterion against the child-level MPFR mathematical
reference in 33/33 cases. A passed 7/33 intercept and 2/33 slope comparisons;
B passed 6/33 and 1/33. Weighted QR passed both coefficients in 8/33
child-level and 33/33 grouped systems; QR is an additional comparison, not
assumed correct. All 33 reference pairs agreed between 384 and 2048 bits and
between 1024 and 2048 bits under the approved criterion.

For example, at exposure 0.77549043793085504, fold 3, and bandwidth
0.032054342828933956, MPFR gave approximately intercept -0.495381 and slope
-1.904215. A gave -0.511617 and -1.743363; B gave -0.490778 and -1.949814;
C and D agreed with MPFR at the displayed precision. Weighted exposure
variance was 1.13e-16 and the estimated normal-matrix reciprocal condition
number was 6.4e-16. Child ESS was 10.22, but cluster and distinct-exposure
ESS were both approximately 1, despite 64 exposure levels having nonzero
numerical weights. The target was 0.101 exposure units from the local weighted
mean. Thus a mathematically finite and numerically accurate line can still
depend overwhelmingly on one geographic exposure level. These support
diagnostics are descriptive and were not used to filter fits.

The [local diagnostics](local_diagnostics.csv) preserve child, cluster, and
exposure ESS, variance, numerical support, target-to-mean distance, condition,
QR and MPFR results. The [higher-precision recheck](local_mpfr_precision_recheck.csv)
checks the 33 references against 2048 bits.

## Objective shape and underflow

On the reproduced 81-point skewed grid, A and B had 29 and 30 non-finite
objectives; C and D had none. The finite-neighbor grid-minimum counts were
18 and 14 for A/B versus one each for C/D. This is strong evidence that the
centered calculation removes the artificial irregularities **on this grid**.
On the 261-point broader grid, A/B had 87 non-finite points each and C/D had
55 each. C/D had one finite-neighbor grid minimum, but missing portions and
finite grid resolution prevent a conclusion about global unimodality.
Original A/B also selected different bandwidths, illustrating optimizer
sensitivity. The [objective and missingness plots](skew_objectives_and_missing.svg)
show the grid locations and selected bandwidths.

At bandwidth 0.0005 in the skewed child data, direct C had 56 observations
with all numerical training weights zero and 25 with zero numerical exposure
variance. Log scaling reduced these to zero and 49 respectively; neither
produced a finite full CV objective. At bandwidth 0.005, both modes had 15
missing child predictions due to zero numerical variance. These are counts of
children, not independent clusters. In selected examples, training data had
64 distinct positively weighted exposures mathematically, even when only
zero or one exposure had nonzero **numerical** kernel weight.

An extreme-weight synthetic test shows the tradeoff: direct kernel evaluation
can underflow before multiplication by a large weight, while log scaling
recovers a finite MPFR-consistent line. Conversely, with a different extreme
weight ratio the direct calculation agrees with MPFR while rescaling loses
the smaller weights and returns missing. Log scaling is therefore not a
generally validated remedy.

**Reference precision matters:** for three extreme-underflow examples,
256- and 384-bit references did not agree. The
[precision ladder](underflow_mpfr_precision_ladder.csv) increased precision
through 8192 bits; one example required 1024 bits before its results stabilized
under the approved criterion (the checks at 2048, 4096, and 8192 bits also
agreed). In
[underflow examples](additional_underflow_examples.csv), the 384-bit values
with `mpfr_precision_pass=FALSE` are provisional and superseded by the ladder.
In [status counts](additional_underflow_status_counts.csv), grouped `score`
is the raw grouped-input-normalized value, **not** the corrected original-n
objective.

## Preliminary synthetic timing

All results below are conditional on passing the existing aggregation
comparisons for the tested smooth synthetic inputs. They do not establish
general equivalence or production readiness. Each child search was timed once;
grouped search values average 10 runs, and candidate timings average 3--50
runs. Preprocessing averages 100 runs. Timings are seconds, on a shared Windows
machine; large differences between the original and batched runs indicate
substantial load and clock-resolution variability. Do not interpret the
apparent solver-speed ratios as reliable.

| n | clusters / G | prep | A eval / search | B eval / search+prep | C eval / search | D eval / search+prep | CV evaluations |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 318 | 40 / 40 | 0.0002 | 0.025 / 0.31 | 0.0004 / 0.0082 | 0.024 / 0.28 | 0.0006 / 0.0062 | 13 |
| 622 | 80 / 80 | 0.0005 | 0.088 / 1.06 | 0.0012 / 0.0195 | 0.083 / 1.02 | 0.0020 / 0.0175 | 13 |
| 1,255 | 160 / 160 | 0.0004 | 0.370 / 5.72 | 0.0060 / 0.1014 | 0.323 / 5.59 | 0.0058 / 0.1064 | 18 |
| 2,589 | 320 / 320 | 0.0010 | 1.397 / 21.49 | 0.0204 / 0.2010 | 0.390 / 5.98 | 0.0062 / 0.0980 | 16 |

Aggregation is compared within the same solver (A/B and C/D); solver changes
are compared within the same representation (A/C and B/D). At n=2,589,
the separately timed earlier run reported 5.95/0.10 seconds for A/B and
7.39/0.38 seconds for C/D, illustrating why precise speedup claims would be
misleading. Benchmark preflight checked held-out coefficients and objectives
at the fixed and selected bandwidths, and selected bandwidths themselves.
See both [initial](preliminary_benchmark.csv) and
[batched](preliminary_benchmark_batched.csv) machine-readable results.

At n=2,589, the R child-data object occupied 83,792 bytes and the grouped
object 41,152 bytes. The centered C cache alone was 20,712 bytes for child
inputs and 2,560 bytes for grouped inputs. These are object/cache sizes, not
measured peak memory: R copies, output arrays, DLLs, and other allocations are
additional. The grouping object retains an O(n) mapping.

## Reproducing and files

Requirements: Windows R 4.5.3 with the installed `locpol.with.lolocv` package,
Rtools45, and `Rmpfr`/`gmp`. This run used GCC 14.2.0, locpol 0.8.0,
Rmpfr 1.1.3, and gmp 0.7.5.1. Use a fresh output directory: scripts refuse to
overwrite results. From the repository root in PowerShell:

```powershell
$bench = Join-Path (Get-Location) 'locpol_with_lolocv\benchmarks'
$env:PATH = 'C:\rtools45\x86_64-w64-mingw32.static.posix\bin;C:\rtools45\usr\bin;' + $env:PATH
$env:R_LIBS = '<library containing Rmpfr and gmp>'
$env:LLKR_CENTERED_RESULTS_DIR = Join-Path $bench 'centered_cv_reproduction'
$r = 'C:\Program Files\R\R-4.5.3\bin\Rscript.exe'
& $r --vanilla (Join-Path $bench 'test_centered_policy.R')
& $r --vanilla (Join-Path $bench 'test_centered_extremes.R')
& $r --vanilla (Join-Path $bench 'centered_full_cv.R')
& $r --vanilla (Join-Path $bench 'centered_diagnostics.R')
& $r --vanilla (Join-Path $bench 'centered_mpfr_recheck.R')
& $r --vanilla (Join-Path $bench 'centered_additional_diagnostics.R')
& $r --vanilla (Join-Path $bench 'centered_precision_ladder.R')
& $r --vanilla (Join-Path $bench 'plot_centered_missing.R')
& $r --vanilla (Join-Path $bench 'centered_benchmark.R')
& $r --vanilla (Join-Path $bench 'centered_benchmark_batched.R')
```

Stop if any command fails; the commands must be run sequentially. The
prototype and helper scripts are `centered_cv_prototype.c` and
`centered_cv_helpers.R` in the benchmarks directory. The scripts above are the
complete new synthetic tests, diagnostic, plotting, and timing scripts.
Detailed results include `cv_summary.csv`, `search_trace.csv`,
`heldout_group_coefficients.csv`, `curves.csv`, `skew_objectives.csv`,
`full_cv_results.rds`, focused policy tests, and extreme-weight tests.
The `additional_` curve and grid files are the completed versions; the
similarly named files without that prefix were left by an interrupted
diagnostic run and are preserved rather than deleted.

The full comparison was rerun in a separate fresh directory; its five CSV
tables and RDS results were identical to the first run. All 19 previously
identified local systems were confirmed present at their exact bandwidths.
