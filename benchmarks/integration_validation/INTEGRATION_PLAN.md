# Proposed opt-in production integration (not implemented)

This is a plan for review, not approval to change production behavior. The
legacy solver, no aggregation, and existing settings remain the defaults.
New behavior would require separate explicit approval.

## Minimal interface

1. Add independent `solver = "legacy" | "centered"` and
   `aggregation = "none" | "exact"` options, defaulting to legacy/none.
   Explicitly reject centered use outside degree 1 with the Gaussian kernel;
   leave existing kernels and degrees on the legacy route. The four combinations
   make the original implementation a reference without an automatic fallback.
2. In [locpol.c](../../src/locpol.c), add isolated centered CV and final-grid
   entry points based on the validated candidate, including the four fit status
   codes. Add a separate determinant-representability status rather than
   changing fit status when only the determinant cannot be represented.
   Retain direct Gaussian evaluation, anchored differences, long-double
   accumulation, the current interval and `optimise()` defaults.
3. In [locpol.R](../../R/locpol.R), expose opt-in paths through
   `regCVBwSelC` and `locPolSmootherC`, or compatible narrowly scoped wrappers.
   Register new C entry points in [init.c](../../src/init.c) and update
   [NAMESPACE](../../NAMESPACE) and package documentation if new wrappers are
   exported. Preserve existing positional calls and result fields by default.
   Decide and document the new diagnostic return shape before implementation.
4. For CV, group by **exact exposure and fold**, recompute weights, weighted
   responses, and within-group residual sum of squares `A`, and use
   `(G * grouped_score + A) / n`. For final fitting, group by **exact exposure
   alone**. Keep child mappings, original n, original responses and weights.
   Compute `sqrt(det)/(n*h)` using original n, not G. The prototype's direct
   child residuals and pipeline-interpolated residuals were both checked;
   grouped residuals are not substitutes.

## Registration mismatch

The existing exported `looLocPolSmootherC` wrapper and registered
`looLocPolSmoother` have ten arguments, while the actual function requires
eleven including folds. This is an unsafe pre-existing ABI mismatch.
Recommended compatibility approach: register a ten-argument adapter under
the legacy symbol that constructs unique leave-one-out fold labels and calls
the existing eleven-argument implementation; register a **separate**
explicitly fold-aware eleven-argument symbol for new callers. Verify the
adapter and the direct internal `regCVBwEvalB` call with package-level tests.
Document that the previous mismatched call had undefined behavior, so its
accidental results cannot be promised reproducible. An alternative is to
change the existing registered symbol to eleven arguments, but this breaks
raw ten-argument callers; choose only with approval.

The package-level `locpol()` currently calls `regCVBwSelC` without a fold
argument; its separate compatibility should be assessed before exposing the
new path there. It is not necessary to change it silently for the causal
pipeline.

## Causal pipeline and bootstrap

The current path is
`run_analysis` -> `run_ci_sims` -> `get_est_info` -> `get_thetaD_ests` ->
`get_thetaD_est_*` -> `wt_kernel_est` -> `my_locpol` ->
`regCVBwSelC`/`locPolSmootherC`; bootstrap replicates also pass through
`collect_sim_boots`. Thread both options through these functions, the
[configuration template](../../../EIF_method/config_template.R),
configuration validation, and residual-review entry point. Keep legacy
defaults when options are absent. Record choices, implementation version,
R/compiler/platform, RNG state and fold assignments or a reproducible seed in
run provenance.

[my_locpol](../../../EIF_method/kernel_functions.R) creates folds by location,
sorts the final model frame and weights, computes `xDen` using the original
sample size, and interpolates its grid back to original observations for
pseudo-data. Preserve each step and input order. Its caller `wt_kernel_est`
currently accepts a `bw` argument without forwarding it to `my_locpol`; do
not silently change that pre-existing behavior as part of this proposal.

[get_boot_wts](../../../EIF_method/bootstrap_functions.R) produces spatial
cluster-associated and treatment-normalized weights. Recompute weighted
group means and CV correction for **each** replicate; a key mapping may be
reused only when exposure and actual fold labels are identical. Keep the
original child-level weights for residual and downstream calculations.
Synthetic cluster- and observation-varying weights have been checked, not a
full spatial bootstrap pipeline. Validate that pipeline separately on approved
synthetic inputs before enabling the opt-in for research runs.

Expose status counts by code and non-finite objectives, plus selected
bandwidth and optimizer warnings, through a structured diagnostic field and
the existing LLKR logging/provenance mechanism. Preserve existing return
shapes for default legacy calls. Ensure the current error-catching path in
`wt_kernel_est` does not silently discard new diagnostics for opt-in calls;
settle the exact error/return contract before coding. Do not log individual
research observations by default.

## Variance and confidence intervals

The general package's `locpol()` also computes child residuals, a separate
local-constant variance smoother and `CIwidth`, consumed by `confInterval`.
No claim of preserving those outputs follows from grouping final-fit means.
Keep that path unchanged unless it receives independent child-level variance
and interval validation. The intended causal pipeline instead uses bootstrap
replicates; final point-fit agreement alone does not validate bootstrap
confidence intervals.

## Gates before activation

- Run the supplied validation on the actual Alpine R/compiler environment
  and resolve any failures under the existing tolerance.
- Confirm resource feasibility at the intended group count; no claim about
  production runtime follows from smaller or extrapolated measurements.
- Approve the API, diagnostics/error contract, legacy ABI adapter, and
  integration itself; then implement with tests for all four option
  combinations, CV correction, status codes, fold mapping, final determinant,
  original n, residuals, and changed bootstrap weights.
- Run an end-to-end synthetic causal pipeline including spatial bootstrap,
  ensuring old defaults and reproducibility remain unchanged. No confidential
  data are needed for that gate.

Gaussian underflow and statistically weak local exposure support can be
documented and monitored under the requested policy; they do not justify
silently introducing support thresholds, alternative kernels, or fallbacks.
