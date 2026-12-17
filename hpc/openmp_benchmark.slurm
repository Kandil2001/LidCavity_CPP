#!/usr/bin/env bash
#SBATCH --job-name=cavity-openmp
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=24:00:00
#SBATCH --output=cavity-openmp-%j.log
set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"
export OMP_NUM_THREADS=2
export OMP_DYNAMIC=FALSE
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
job="${SLURM_JOB_ID:-local-$(date +%Y%m%d-%H%M%S)}"
build="$PWD/build/openmp-$job"
output="$PWD/results/openmp-$job"
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DLIDCAVITY_ENABLE_OPENMP=ON
cmake --build "$build" --parallel 2
ctest --test-dir "$build" --output-on-failure
{
    echo "Build configuration: Release, OpenMP"
    "${CXX:-c++}" --version
    lscpu
    cat "$build/CMakeCache.txt"
} > "$build/build-metadata.txt"
revision_args=()
if [[ -n "${SOURCE_REVISION:-}" ]]; then revision_args=(--source-revision "$SOURCE_REVISION"); fi
python3 scripts/benchmark_pressure_solvers.py \
    --binary "$build/lid_cavity" --output "$output" \
    --build-metadata "$build/build-metadata.txt" "${revision_args[@]}" \
    --grids 64 128 --reynolds 100 --schemes upwind \
    --solvers MG --threads 1 2 4 8 --repetitions 3 --timeout 1800
