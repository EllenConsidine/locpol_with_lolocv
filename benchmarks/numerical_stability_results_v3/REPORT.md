# Synthetic LLKR numerical-stability investigation

## Status

The user approved isolated tests using synthetic data, a task-private Rmpfr
installation, and preliminary benchmarks only for previously passing
scenarios. No DHS data or derived research outputs were accessed. No
production code, statistical defaults, conditioning thresholds, missing-fit
policies, or agreement tolerances were changed. No solver fallback was added.

The tests identify avoidable floating-point error in both the existing
child-level and aggregated normal-equation calculations. They also reveal
severe lack of *effective* local exposure support in these examples. The
prototypes are diagnostic, not validated production selectors; they do not
reproduce the existing C solver's warning and failure policy.

## Method

The original synthetic datasets from the failed equivalence tests were
regenerated. The five scenarios containing failures produced eight distinct
`(exposure, fold, bandwidth)` systems with coefficient mismatches and 11
additional systems where both original and aggregated C fits were missing.
Each identified system and its target row, fold, bandwidth, weights-based
support measures and solver results are in
[`local_systems.csv`](local_systems.csv). The 17-digit bandwidth and exposure
columns preserve reproducibility beyond the usual 15-digit CSV formatting.

The independent reference uses Rmpfr 1.1.3 and gmp 0.7.5.1 at 256-bit
precision. It computes Gaussian weights and centered weighted moments from the
original binary-double inputs; the Gaussian normalization constant cancels.
An independent 384-bit repeat agreed after conversion to double for all 19
systems. An additional MPFR calculation using double-evaluated kernel weights
also agreed with the 256-bit reference to the stated tolerance. Exact
arithmetic applied to already rounded aggregate inputs is reported separately.
These checks do not prove accuracy for every possible input.

The comparison includes the existing C solver on child and grouped inputs;
two-pass centered moments; two online covariance updates; and LAPACK weighted
QR, each on both representations. The online variants are the standard
update and a pair-merge formulation. All retain the weighted local-linear
objective and fold exclusion. No solver uses regularization or a local-constant
substitution. Zero variance is reported as noncomputable, without inventing a
new condition-number threshold; QR errors are recorded rather than hidden.
Basic exact-linear and singular-design synthetic checks passed. These checks
are not a replacement for a complete solver validation.

The prior equivalence run found 15 failures out of 478 comparisons. This
investigation did **not** relax its criterion:
`abs(candidate-reference) <= 1e-5 + 1e-5*abs(reference)`.

## Coefficients and local support

For the eight coefficient-mismatch systems, the number of systems agreeing
with the MPFR child-level reference was:

| Method | Intercepts | Slopes |
|---|---:|---:|
| Existing C, child-level | 4/8 | 2/8 |
| Existing C, aggregated | 3/8 | 1/8 |
| Two-pass centered, child-level | 8/8 | 8/8 |
| Two-pass centered, aggregated | 8/8 | 8/8 |
| Standard online, child-level | 5/8 | 3/8 |
| Standard online, aggregated | 4/8 | 3/8 |
| Pair-merge online, child-level | 6/8 | 5/8 |
| Pair-merge online, aggregated | 8/8 | 8/8 |
| Weighted QR, child-level | 5/8 | 5/8 |
| Weighted QR, aggregated | 8/8 | 8/8 |

For example, at the skewed case's original selected bandwidth
`0.032054342828933956`, target exposure `0.77549043793085504`, fold 3:

| Method | Intercept | Slope |
|---|---:|---:|
| MPFR child-level | -0.495381 | -1.904215 |
| Existing C, child-level | -0.511617 | -1.743363 |
| Existing C, aggregated | -0.490778 | -1.949814 |
| Two-pass centered, child-level | -0.495381 | -1.904215 |
| Two-pass centered, aggregated | -0.495381 | -1.904215 |
| Weighted QR, child-level | -0.495565 | -1.902387 |

The measured reciprocal condition numbers of the original weighted normal
matrices for the eight mismatch systems ranged from approximately `6.4e-16`
to `1.0e-10`; their weighted exposure variances ranged from approximately
`6.0e-19` to `1.5e-13`. In the skewed system the child-level weight ESS was
about 10.2, but the **exposure-level** ESS was approximately 1: repeated
children at one exposure do not provide independent exposure support.

The CSV includes the number of distinct exposures with nonzero
double-precision weights, as well as a descriptive count whose exposure-level
weight share is at least `1e-12`. The latter is a **reporting convention, not a
solver threshold**. It was one or two for each mismatch system. The Gaussian
kernel remains mathematically positive, so exact arithmetic may technically
give full rank even when the data provide almost no effective second exposure.
Numerical stabilization can improve the calculation; it cannot manufacture
meaningful local information.

For the 11 additional missing-fit systems, both C representations returned
missing predictions. MPFR produced finite mathematical fits, but effective
exposure support was again approximately one. The centered child-level
prototype matched MPFR for 10/11 of those systems, and the centered grouped
prototype for 11/11; other prototypes sometimes differed enormously or returned
non-finite results. This does **not** justify replacing missing C predictions
with finite values or changing the failure policy.

## CV objectives and final curves

The skewed example re-selected bandwidths `0.032054342828933956` and
`0.032223539739439491` for the original and aggregated objectives,
respectively. Both searches emitted warnings for missing objectives; original
and aggregated produced 16 and 8 warnings respectively, including optimizer
warnings.

An 81-point grid around those bandwidths is in
[`objective_near_selected.csv`](objective_near_selected.csv) and
[`objective_near_selected.svg`](objective_near_selected.svg). The original
objective was missing at 29 grid points and the aggregated objective at 30.
At approximately `0.0320056767089922` the original was finite and the
aggregated objective was missing. Where both were finite, their largest
absolute score difference was approximately `1.28e-4`. Thus even
missing-prediction patterns can differ outside the prior fixed test grid.

The earlier diagnostic CSV stored bandwidths with fewer digits; re-reading
them can slightly perturb these ill-conditioned fits. The current script
recomputes the actual optimizer values and records them to 17 digits.

[`fitted_curves.svg`](fitted_curves.svg) and
[`fitted_curves.csv`](fitted_curves.csv) show final curves and the true
synthetic `sin(2*pi*x)` curve. The largest difference between the original
curve at its selected bandwidth and the grouped curve at its selected
bandwidth was `0.0012512`. At an identical bandwidth their maximum difference
on this grid was at most `1.7e-13`: here the final-curve difference is driven
by the bandwidth selection, not a demonstrated same-bandwidth fit discrepancy.
Neither curve is a high-precision reference for the entire CV search.

## Preliminary aggregation-only timings

These are **conditional, synthetic-only** timings of the existing C solver,
not of the centered, online or QR prototypes. Each scenario had passed all
the previous scenario-specific equivalence checks and was checked again before
timing. Medians are from five alternating-order repetitions. The aggregated
full search includes preprocessing; for compressed cases 20 searches were
batched to improve the Windows timer resolution. Theoretical pair ratios are
not measured speedups.

| Scenario | n | G | n/G | Theoretical `(n/G)^2` | Original search | Aggregated search | Measured ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| Smooth | 622 | 80 | 7.78 | 60.5 | 0.28 s | 0.0055 s | 50.9x |
| Discrete | 652 | 37 | 17.62 | 310.5 | 0.36 s | 0.0015 s | 240x |
| Nearly flat | 612 | 80 | 7.65 | 58.5 | 0.30 s | 0.0055 s | 54.5x |
| No compression | 622 | 622 | 1 | 1 | 0.59 s | 0.59 s | 1.0x |

The smooth preflight emitted 48 conditioning warnings at the small fixed test
bandwidth, with matching missing patterns; its timed searches emitted none.
Some single-evaluation and preprocessing timings were below clock resolution.
The grouped-object sizes in the CSV are not peak-memory measurements. These
short runs on a shared machine are indicative only, and the results say
nothing about equivalence in the failing cases or performance at n=300,000.
An earlier exploratory timing run suffered zero-resolution search timings and
is retained separately; the batched measurements above supersede it.

Machine-readable summaries and individual repetitions:
[`preliminary_benchmarks_v3.csv`](../numerical_stability_results_v2/preliminary_benchmarks_v3.csv)
and [`preliminary_timing_samples.csv`](../numerical_stability_results_v2/preliminary_timing_samples.csv).

## Recommendations requiring approval

1. Investigate the two-pass centered method further on well-conditioned,
   nearly singular, zero-weight, and extreme-scale synthetic designs; quantify
   both numerical accuracy and its inability to resolve genuinely weak
   exposure support.
2. Before evaluating it as a CV replacement, explicitly agree on how existing
   singular/ill-conditioned warnings and missing predictions must be preserved.
   The current diagnostic prototypes do not preserve that policy.
3. If an approved solver-and-failure policy passes the full synthetic suite,
   benchmark solver changes separately from exact aggregation on progressively
   larger inputs. Review real-data plans and production integration separately.

## Reproduction

Requires R, the installed `locpol.with.lolocv`, an R C toolchain, Rmpfr and gmp.
The present run used R 4.5.3 with a user-approved task-private R library.
Choose a new results directory; scripts will not overwrite earlier results.

```powershell
$env:PATH = 'C:\rtools45\x86_64-w64-mingw32.static.posix\bin;C:\rtools45\usr\bin;' + $env:PATH
$env:R_LIBS = 'C:\path\to\private-R-library-with-Rmpfr-and-gmp'
$env:LLKR_STABILITY_RESULTS_DIR = 'C:\path\to\new\empty-results-directory'
& 'C:\Program Files\R\R-4.5.3\bin\Rscript.exe' --vanilla locpol_with_lolocv\benchmarks\numerical_stability.R
& 'C:\Program Files\R\R-4.5.3\bin\Rscript.exe' --vanilla locpol_with_lolocv\benchmarks\preliminary_aggregation_benchmark.R
```

Scripts: [`numerical_stability.R`](../numerical_stability.R) and
[`preliminary_aggregation_benchmark.R`](../preliminary_aggregation_benchmark.R),
which use the prior synthetic helpers and aggregation prototype. New results
are this directory and the adjacent `numerical_stability_results` and
`numerical_stability_results_v2` directories; no previous results were
overwritten.
