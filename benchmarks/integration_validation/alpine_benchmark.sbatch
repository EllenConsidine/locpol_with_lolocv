#!/bin/bash
#SBATCH --job-name=llkr-synthetic-scale
#SBATCH --partition=acpu
#SBATCH --qos=cpu-normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:45:00
#SBATCH --output=llkr-scale-%j.out

set -euo pipefail
: "${LLKR_REPO_DIR:?Set LLKR_REPO_DIR to the repository root on Alpine}"
: "${LLKR_INTEGRATION_OUTPUT:?Set LLKR_INTEGRATION_OUTPUT to the validated output directory}"
if [[ -n "${LLKR_R_MODULE:-}" ]]; then
  type module >/dev/null 2>&1 || { echo "Environment modules are unavailable" >&2; exit 1; }
  module load "$LLKR_R_MODULE"
fi
command -v Rscript >/dev/null || { echo "Load a working R module before submission" >&2; exit 1; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_NUMERIC=C
export LLKR_BENCH_BUDGET_SECONDS="${LLKR_BENCH_BUDGET_SECONDS:-1800}"
script="$LLKR_REPO_DIR/locpol_with_lolocv/benchmarks/integration_validation/benchmark_scale.R"
if [[ -x /usr/bin/time ]]; then
  [[ ! -e "$LLKR_INTEGRATION_OUTPUT/benchmark-resource-usage.txt" ]] || {
    echo "Refusing to overwrite resource usage output" >&2; exit 1;
  }
  /usr/bin/time -v -o "$LLKR_INTEGRATION_OUTPUT/benchmark-resource-usage.txt" \
    Rscript --vanilla "$script"
else
  echo "Warning: /usr/bin/time unavailable; peak RSS not recorded." >&2
  Rscript --vanilla "$script"
fi
