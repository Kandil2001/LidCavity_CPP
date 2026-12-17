#!/usr/bin/env bash
#SBATCH --job-name=cavity-pressure
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
#SBATCH --output=cavity-pressure-%j.log
set -euo pipefail

# Submit from the exported repository root; add site account/partition flags as required.
cd "${SLURM_SUBMIT_DIR:-$PWD}"
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
job="${SLURM_JOB_ID:-local-$(date +%Y%m%d-%H%M%S)}"
build="$PWD/build/pressure-$job"
output="$PWD/results/pressure-$job"
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" --parallel 1
ctest --test-dir "$build" --output-on-failure
{
    echo "Build configuration: Release"
    "${CXX:-c++}" --version
    lscpu
    cat "$build/CMakeCache.txt"
} > "$build/build-metadata.txt"
revision_args=()
if [[ -n "${SOURCE_REVISION:-}" ]]; then revision_args=(--source-revision "$SOURCE_REVISION"); fi
python3 scripts/benchmark_pressure_solvers.py \
    --binary "$build/lid_cavity" --output "$output" \
    --build-metadata "$build/build-metadata.txt" "${revision_args[@]}" \
    --grids 32 64 --reynolds 100 --schemes upwind \
    --solvers RBSOR MG --repetitions 3 --timeout 1800
