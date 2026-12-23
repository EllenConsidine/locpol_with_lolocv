#!/bin/bash
#SBATCH --job-name=llkr-validate
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=llkr-validate-%j.out

set -euo pipefail
: "${LLKR_REPO_DIR:?Set LLKR_REPO_DIR to the repository root on Alpine}"
: "${LLKR_INTEGRATION_OUTPUT:?Set LLKR_INTEGRATION_OUTPUT to a fresh output directory}"
if [[ -n "${LLKR_R_MODULE:-}" ]]; then
  type module >/dev/null 2>&1 || { echo "Environment modules are unavailable" >&2; exit 1; }
  module load "$LLKR_R_MODULE"
fi
command -v Rscript >/dev/null || { echo "Load a working R module before submission" >&2; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_NUMERIC=C
scripts="$LLKR_REPO_DIR/locpol_with_lolocv/benchmarks/integration_validation"
mkdir -p "$LLKR_INTEGRATION_OUTPUT"
run_script() {
  local script="$1"
  if [[ -x /usr/bin/time ]]; then
    [[ ! -e "$LLKR_INTEGRATION_OUTPUT/${script%.R}-resource-usage.txt" ]] || {
      echo "Refusing to overwrite resource usage output" >&2; return 1;
    }
    /usr/bin/time -v -o "$LLKR_INTEGRATION_OUTPUT/${script%.R}-resource-usage.txt" \
      Rscript --vanilla "$scripts/$script"
  else
    echo "Warning: /usr/bin/time unavailable; peak RSS not recorded." >&2
    Rscript --vanilla "$scripts/$script"
  fi
}
validation_status=0
run_script validate_portable.R || validation_status=$?
if [[ -f "$LLKR_INTEGRATION_OUTPUT/platform_metadata.txt" ]]; then
  run_script compare_platform.R
else
  echo "No platform metadata was produced." >&2
fi
if (( validation_status != 0 )); then
  echo "Portable validation failed; benchmark and final-fit validation are gated." >&2
  exit "$validation_status"
fi
run_script validate_final_fit.R
