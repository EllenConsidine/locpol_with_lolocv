# Synthetic validation toward integration

## Status and decisions

The existing centered C solver remains the candidate: direct Gaussian
evaluation, anchored differences, long-double accumulators, and fit status
codes 1--4 are unchanged. No production code, defaults, or research datasets
were changed or accessed. The user approved this synthetic-only plan and an
eight-minute local benchmarking budget. Alpine scripts were prepared, **not
submitted or run on Alpine**.

The [integration plan](INTEGRATION_PLAN.md) proposes independent opt-in solver
and aggregation switches, legacy defaults, an ABI compatibility adapter, and
diagnostic propagation. It requires separate approval before implementation.

Fit statuses are: 0 success; 1 no positive training weights; 2 all numerical
Gaussian weights zero; 3 computed weighted exposure variance zero; and 4 a
non-finite intermediate, coefficient, or prediction. A separate determinant
status reports representability failure; it is not a statistical support
threshold.

## Validation results

- On the local Windows Rtools platform, the portable CV suite passed **1,873
  comparisons**, including centered child/group objectives, coefficients,
  statuses, optimizer outputs and final curves. All 66 child/group comparisons
  with 33 saved 2048-bit MPFR systems passed. The approved tolerance remained
  `1e-5 + 1e-5*abs(reference)`, with matching missing patterns.
- The final-fit prototype passed **832 comparisons** over 12 synthetic
  scenarios, original and two synthetic bootstrap-weight patterns, and two
  bandwidths. Checks include exact-exposure aggregation, intercepts, slopes,
  determinant, `sqrt(det)/(original_n*h)`, original child residuals, pipeline
  interpolation, and the weighted residual-squares identity. Independent
  well-conditioned normal-matrix determinant checks also passed.
- Against the installed legacy package at bandwidth 0.2, **24/24**
  determinant and determinant-derived `xDen` comparisons passed, with 100 finite
  grid points per scenario. This does not require the centered solver to
  reproduce legacy numerical failures elsewhere.
- The final-fit C extension calls the unchanged candidate solver and
  separately computes `sum(v) * sum(v*(u-mean(u))^2)`. A separate determinant
  status flags determinant overflow/underflow; it does not change fit status.
  An extreme determinant-overflow test and all four requested fit-failure
  statuses passed.

The synthetic bootstrap tests vary cluster or observation weights. They are
**not** an end-to-end spatial bootstrap validation. The general package's
local variance estimator and confidence intervals were not validated;
matching determinant-derived `xDen` does not validate a separate density
estimator.

Results: [portable comparison](local_portable_recheck/cross_platform_validation.csv),
[optimizer traces](local_portable_recheck/optimizer_trace_current.csv),
[final-fit checks](local_recheck/final_fit_validation.csv), and
[legacy determinant checks](local_recheck/legacy_determinant_validation.csv).
Optimizer-trace status counts are child counts for C and group counts for D;
group counts are not counts of independent observations.

## Platform and saved references

The local build used Windows, R 4.5.3, GCC 14.2.0 and base-R tooling. Double
uses 8 bytes and 53 radix-2 significand bits; long double uses 16 bytes of
storage and 64 significand bits. Their normalized ranges are respectively
`2^-1022` to `(2-2^-52)*2^1023` and `2^-16382` to
`(2-2^-63)*2^16383`; both report subnormal support. The local platform comparison
reported zero differences from the previous Windows baseline. See
[metadata](local_portable_recheck/platform_metadata.txt) and
[platform differences](local_portable_recheck/platform_differences.csv).

The portable fixture contains only generated synthetic inputs, stored as
binary R doubles, and saved outputs from the previous investigation. Prior
bandwidths, exposures and fitted coefficients retain 17-digit text; the
previously saved 2048-bit MPFR reference values have approximately 15
significant decimal digits, sufficient for the approved tolerance. Alpine
does **not** need Rmpfr or gmp. Optimizer trace and status-count files report
platform differences explicitly; different compiler representations are not
assumed equivalent.

## Staged local scale results

The synthetic continuous design has one exposure-fold group per cluster.
The discrete design has two clusters per exposure-fold group, with exposures
also repeated across folds. Both have eight children per cluster. The table
reports measured seconds; candidate times average two evaluations at h=0.2.
Full search is one run at default `optimise()` settings. `--` means not run.

| Design | G | children | clusters | aggregation | candidate | full search | evaluations |
|---|---:|---:|---:|---:|---:|---:|---:|
| continuous | 1,000 | 8,000 | 1,000 | 0.03 | 0.065 | 0.75 | 14 |
| discrete ties | 1,000 | 16,000 | 2,000 | <0.01 | 0.040 | 0.86 | 17 |
| continuous | 5,000 | 40,000 | 5,000 | 0.01 | 1.390 | 23.53 | 18 |
| discrete ties | 5,000 | 80,000 | 10,000 | 0.01 | 1.455 | 63.93 | 17 |
| continuous | 10,000 | 80,000 | 10,000 | 0.03 | 15.585 | -- | -- |
| discrete ties | 10,000 | 160,000 | 20,000 | 0.05 | 11.115 | -- | -- |
| continuous | 20,000 | 160,000 | 20,000 | 0.05 | 25.225 | -- | -- |
| discrete ties | 20,000 | 320,000 | 40,000 | 0.03 | 48.455 | -- | -- |

All measured candidate objectives were finite, with zero missing fits by
each status. All four completed searches had zero non-finite objectives and
zero optimizer warnings. These are counts at the tested bandwidths, not a
general absence of underflow. The run took 297.83 seconds within the approved
480-second budget. Full searches at 10,000 and 20,000 were skipped when their
projected time exceeded the remaining budget. Both 37,500-group cases were
skipped before an evaluation; their approximately 170-second candidate
estimate is a quadratic extrapolation from the last measurement, **not** a
measurement. Shared-machine load varied substantially, so all extrapolations
are rough. The conservative search planning estimate is 20 candidate
evaluations times a 1.5 safety factor; it is not a guarantee.

The largest recorded R-heap high-water figure was 85.4 MB, not process peak
RSS. The local process peak was not measured. On Alpine, the job scripts use
`/usr/bin/time -v` when available to capture whole-process peak RSS. See the
[measured table](local_results/scale_benchmark.csv),
[search traces](local_results/scale_search_trace.csv), and separately labeled
[estimates](local_results/scale_runtime_estimates.csv).

## Alpine execution

The scripts use the documented `acpu` partition and `cpu-normal` QoS; choose an
authorized allocation account and review time, memory, and billing before
submission. They request one CPU and 4 GB; Alpine charges can reflect memory
requested. Set a working R module if needed; no Rmpfr installation is needed.
Copy the parent benchmarks directory, including the fixture and the existing
`centered_cv_prototype.c`, `centered_cv_helpers.R`,
`aggregation_synthetic_helpers.R`, and `aggregation_prototype.R`, to Alpine.
For example:

```bash
export LLKR_REPO_DIR=/path/to/repository
export LLKR_INTEGRATION_OUTPUT=/path/to/fresh/synthetic-results
export LLKR_R_MODULE='<site R module, if required>'
sbatch --account='<authorized-account>' \
  "$LLKR_REPO_DIR/locpol_with_lolocv/benchmarks/integration_validation/alpine_validate.sbatch"
# After successful validation, submit separately:
sbatch --account='<authorized-account>' \
  "$LLKR_REPO_DIR/locpol_with_lolocv/benchmarks/integration_validation/alpine_benchmark.sbatch"
```

The first job compiles and validates; the second refuses to run unless its
portable comparison file passes. The benchmark defaults to a 1,800-second
internal budget inside a 45-minute SLURM request; override
`LLKR_BENCH_BUDGET_SECONDS` and `sbatch --time` together after reviewing
resources. `LLKR_BENCH_GROUPS`, e.g. `1000,5000,10000`, selects stages; a
1,000-group pilot is automatically added if needed. The current script also
checks the remaining budget between optimizer evaluations and writes
completed-stage results incrementally. It cannot interrupt a single running C
evaluation, and forecasts cannot guarantee completion before the SLURM wall
limit. Use a fresh output directory for each rerun; existing results are not
overwritten. Both SLURM scripts passed a local Bash syntax check, not an Alpine
execution test.

The job layout follows CU Research Computing's
[batch scripting](https://curc.readthedocs.io/en/latest/running-jobs/batch-jobs.html)
and [Alpine hardware/QoS](https://curc.readthedocs.io/en/latest/clusters/alpine/alpine-hardware.html)
documentation. Resource defaults are examples, not claims about your account.

## Remaining gates versus monitorable limitations

**Before production activation:** explicit approval of the integration and its
API/ABI and diagnostics contract; implementation and package-level tests;
successful execution of the portable suite on the intended Alpine toolchain;
and an end-to-end synthetic causal pipeline with spatial bootstrap. Confirm
runtime and memory on Alpine at the actual intended group count before a
large research run. The unsafe legacy ten/eleven-argument registration
mismatch must be resolved as proposed, not carried forward silently.

**Document and monitor:** numerical Gaussian underflow, genuinely weak
exposure support, compiler-dependent long-double precision, and shared-system
timing variability. The requested missing-fit statuses expose numerical
failures, but finite solutions are not automatically statistically reliable.
These limitations do not by themselves require new support thresholds,
regularization, or fallbacks.

## New files

- `centered_final_prototype.c`, `platform_info.c`, `common.R`: isolated C and
  portable helpers.
- `prepare_fixture.R`, `synthetic_reference_fixture.rds`: reproducible
  synthetic inputs and saved high-precision references.
- `validate_portable.R`, `compare_platform.R`, `validate_final_fit.R`,
  `validate_legacy_determinant.R`: validation scripts. The last requires the
  installed legacy package and is optional on Alpine.
- `benchmark_scale.R`, `summarize_scale_estimates.R`: staged benchmark and
  separately labeled estimates.
- `alpine_validate.sbatch`, `alpine_benchmark.sbatch`: unsubmitted job scripts.
- `REPORT.md`, `INTEGRATION_PLAN.md`: this report and the proposed plan.
- `local_results/`, `local_recheck/`, `local_portable_recheck/`: separate
  synthetic results. `local_recheck/scale_benchmark.csv` is a one-second
  budget-guard smoke test, not the realistic-scale benchmark.
