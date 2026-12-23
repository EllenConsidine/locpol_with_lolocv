# Exact aggregation investigation: stopped at equivalence gate

## Status and decisions

The user approved an isolated synthetic-data investigation and stated that
pipeline weights are positive. No production code, statistical defaults, or
research data were changed or accessed. The prototype also tests zero weights;
it explicitly rejects negative weights rather than silently changing the
original selector's handling.

**Numerical equivalence was not established.** The final test run produced
463 passes and 15 failures out of 478 comparisons under
`abs(candidate-reference) <= 1e-5 + 1e-5*abs(reference)`. Per the requested
sequencing, performance benchmarks were not run. The available benchmark
script refuses to run when the equivalence results contain failures. No
production integration is recommended before these failures are addressed and
the user approves a plan.

## Basis and implementation

The source confirms observation-weighted local polynomial normal equations,
exclusion of observations in the target fold, weighted squared-error loss
divided by the original `n`, and no other bandwidth-dependent CV terms.
The default interval is `[0.0005, 1.5]`; `optimise()` uses its default
tolerance.

For exact `(x, fold)` groups, define `W = sum(w)`, `T = sum(w*y)`,
`ybar = T/W` when `W > 0`, and `A = sum(w*(y-ybar)^2)`. For finite values
and nonnegative weights, the grouped normal equations equal the original in
exact arithmetic, and `CV = (G * grouped_CV + A) / n`. The prototype retains
zero-total-weight groups with a zero placeholder outcome; it does not omit
their predictions or change the denominator. This keeps the original
`0 * NA` propagation when a held-out fit is missing.

[`aggregation_prototype.R`](../aggregation_prototype.R) sorts the original
numeric exposures and integer-converted fold labels directly using radix
ordering, groups only exactly equal pairs, and calls the existing registered
`regCVBwEvalB`. It performs aggregation once per selection. Its extra memory is
O(n + G); actual sorting/grouping costs and peak memory were not measured.
Mathematical equality does not imply the same floating-point summation order or
the same solution for an ill-conditioned system.

Input validation rejects non-finite `x`, `y`, or weights, negative weights,
missing/invalid converted folds, and unequal lengths. Original `.C` calls
reject non-finite input by default, but the original wrapper does not validate
fold length or forbid negative weights. The prototype explicitly narrows the
supported weight domain; it is not a drop-in replacement for every input the
original wrapper accepts. Extreme finite inputs can overflow intermediate
sums and are explicitly rejected.

## Equivalence tests

[`equivalence_v4.csv`](equivalence_v4.csv) contains actual maximum absolute and
relative differences and pass/fail results. The synthetic cases use variable
cluster sizes, five assigned location folds, heterogeneous outcomes and
positive weights, plus explicit zero-weight tests. Cases include linear,
smooth, oscillatory and nearly flat signals; continuous, discrete and
right-skewed exposures; unbalanced folds; sparse support; highly unequal
cluster sizes; and no compression. They compare held-out intercepts and slopes,
corrected CV values, selected bandwidths, and final fits.

At the four fixed candidate bandwidths, all 48 corrected CV-objective
comparisons passed, as did the checks comparing the installed registered CV
evaluator with the separately compiled source evaluator. Matching missing-value
patterns were observed in all comparisons. Warning-presence checks also passed,
although grouping changes how many repeated warnings are emitted.
All 12 final-fit coefficient and determinant comparisons at the **same**
bandwidth passed. These observations do not cover all inputs or ensure
equivalence throughout the optimizer's search.

The failing cases include slopes at `h=0.005` with sparse effective support.
The largest held-out slope difference was approximately 0.558 in the unbalanced
case. The skewed-exposure case also failed at a bandwidth actually visited by
the search, as detailed below. Its different selected bandwidths led to final
curve and determinant differences. The linear synthetic search reached
`1.499941585` near the upper boundary. A selected optimum near the lower
boundary was not established by these tests and remains untested.

The first saved test output, [`equivalence.csv`](equivalence.csv), included a
test-harness error in a numeric-versus-integer comparison. The corrected
outputs [`equivalence_v2.csv`](equivalence_v2.csv),
[`equivalence_v3.csv`](equivalence_v3.csv), and
[`equivalence_v4.csv`](equivalence_v4.csv) preserve that history; v4 adds
comparisons at selected bandwidths and zero-weight sparse-group coverage.

## Investigation of the skewed case

The original search selected `0.03205434283`; the aggregated search selected
`0.03222353974`, an absolute difference of `0.0001691969`, exceeding the
agreed criterion. At the original selected bandwidth, the original and
aggregated CV scores were `0.06842959541` and `0.06851279201` respectively;
their absolute difference was `8.31966e-05`, also exceeding the criterion.

For the worst held-out intercept at that bandwidth, the difference was
`0.02084`. The estimated reciprocal condition number of its 2-by-2 local
normal matrix was approximately `6.5e-16`; the original and aggregated C
fits emitted no conditioning warning at that specific bandwidth. The
implementation uses a threshold of `1e-200` plus a factorization status check.
These results support severe sensitivity to floating-point summation order,
not a demonstrated change to the algebraic objective. They do not prove
conditioning is the sole cause.

Both searches also encountered missing objectives and `optimise()` warned that
it replaced NA/NaN with the maximum positive value. Full synthetic search
paths and diagnostics are in
[`skewed_search_trace.csv`](skewed_search_trace.csv) and
[`skewed_diagnostics.csv`](skewed_diagnostics.csv).

## C interface limitation

The source definition of `looLocPolSmoother` accepts 11 arguments, including
folds, while its registered declaration and R wrapper specify 10. The tests
therefore compile the **unchanged** `locpol.c` into an isolated temporary DLL
and call its 11-argument definition directly for held-out coefficients. The
production CV evaluator calls the function internally with all 11 arguments.
The registered wrapper was not called for prediction tests; it should be
reviewed separately before production use.

## Final fitting and downstream implications

At a fixed bandwidth and evaluation point, grouping by exact exposure alone
would preserve the weighted normal-equation sums and hence coefficients and
the determinant **in exact arithmetic**. The tests above used `(x, fold)`
groups, not exposure-only groups; a separate exposure-only test is still
needed. Numerical instability can still make equivalent sums disagree.

The application normalizes the determinant-derived `xDen` using the original
`n` and bandwidth. Original child-level pseudo-outcomes and mappings are
needed to recover individual residuals; within-group residual variation
cannot be reconstructed from group means alone. The package's generic
`locpol()` also computes residual variance and confidence-interval quantities
that require their own verification. Bootstrap weights and pseudo-outcomes
change across replicates, so group sums must be recomputed for each replicate
without losing location or child-level alignment. None of these downstream
calculations were changed.

## Possible next steps requiring user review

1. Investigate guarded reuse of the original calculation for ill-conditioned
   local systems, explicitly defining the guard and fallback before testing;
   this may require an isolated C prototype and could reduce speed gains.
2. Separately test exposure-only aggregation for final fitting and retain
   original `n`, individual residuals, and bootstrap alignment.
3. If all agreed numerical and failure-behavior checks pass, run the staged
   synthetic benchmarks and report preprocessing, candidate and end-to-end
   times, search evaluations and memory limitations.
4. Present any production integration plan for approval. Do not silently
   change the objective, conditioning threshold, warning behavior or tolerance.

## Reproduction

Requires R, an installed `locpol.with.lolocv` matching the source, and the R
C toolchain on PATH. The test scripts compile the unchanged source into an R
temporary directory. Set `LLKR_AGGREGATION_RESULTS_DIR` to a new directory;
scripts refuse to overwrite existing result files.

```powershell
$env:PATH = 'C:\rtools45\x86_64-w64-mingw32.static.posix\bin;C:\rtools45\usr\bin;' + $env:PATH
$env:LLKR_AGGREGATION_RESULTS_DIR = 'C:\path\to\new\empty-results-directory'
& 'C:\Program Files\R\R-4.5.3\bin\Rscript.exe' --vanilla locpol_with_lolocv\benchmarks\test_aggregation.R
& 'C:\Program Files\R\R-4.5.3\bin\Rscript.exe' --vanilla locpol_with_lolocv\benchmarks\diagnose_aggregation.R
```

The test command currently exits nonzero intentionally because 15 comparisons
fail. The benchmark script is present but is gated on successful tests and has
not been run. No runtime or memory reduction is claimed.

Created files: the three scripts linked above plus
[`aggregation_synthetic_helpers.R`](../aggregation_synthetic_helpers.R),
[`diagnose_aggregation.R`](../diagnose_aggregation.R),
[`benchmark_aggregation.R`](../benchmark_aggregation.R), and the CSV outputs
in this directory. Earlier benchmark files and outputs were not overwritten.
