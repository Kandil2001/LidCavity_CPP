# Lid-Driven Cavity Flow Solver in C++

<p align="center">
  <img src="https://img.shields.io/badge/Status-Phase%203%20development-brightgreen.svg" alt="Phase 3 development">
  <img src="https://img.shields.io/badge/C%2B%2B-17-blue.svg" alt="C++17">
  <img src="https://img.shields.io/badge/Grid-staggered%20MAC-blueviolet.svg" alt="Staggered MAC grid">
  <a href="https://github.com/Kandil2001/LidCavity_CPP/actions/workflows/ci.yml">
    <img src="https://github.com/Kandil2001/LidCavity_CPP/actions/workflows/ci.yml/badge.svg" alt="Build and smoke test">
  </a>
  <a href="https://github.com/Kandil2001/LidCavity_CPP/actions/workflows/verification.yml">
    <img src="https://github.com/Kandil2001/LidCavity_CPP/actions/workflows/verification.yml/badge.svg" alt="Numerical verification">
  </a>
  <img src="https://img.shields.io/badge/License-MIT-lightgrey.svg" alt="MIT License">
</p>

A C++17 solver for the two-dimensional incompressible lid-driven cavity benchmark, with a serial reference build and an optional shared-core OpenMP build.

The production solver uses a staggered Marker-and-Cell arrangement, a pseudo-transient projection method, compatible pressure-gradient and divergence operators, and convergence-aware termination. The repository also contains manufactured Poisson verification, discrete-operator tests, sanitizer builds, Ghia centerline comparisons, and configurable parameter studies.

## Established Phase 2 baseline and Phase 3 verification

The historical Phase 2 regression set was exercised with:

- the canonical `N=32`, `Re=100`, upwind, RBSOR case;
- all six `N=32` combinations at `Re=100`, `400`, and `1000` with upwind and central convection using RBSOR;
- the `N=16`, `32`, and `64`, `Re=100`, central, RBSOR grid sequence;
- RBGS/RBSOR manufactured Poisson tests;
- the compatibility test between the selected divergence, gradient, and Laplacian operators;
- GCC and Clang builds in Debug and Release configurations;
- AddressSanitizer and UndefinedBehaviorSanitizer checks.

The canonical strict case is continuously checked for convergence rather than stopping at a configured iteration limit. Phase 3 adds direct momentum residuals, manufactured-flow verification, multigrid and OpenMP equivalence; consult the Numerical verification workflow for the exact revision under test. The complete historical study must be repeated before publishing new convergence-controlled timing claims.

## Numerical method

The solver advances the nondimensional incompressible Navier–Stokes equations using:

1. a staggered MAC grid;
2. an explicit pseudo-time momentum predictor;
3. upwind or central convection differencing;
4. a pressure-correction Poisson equation;
5. RBGS, RBSOR, or geometric multigrid (MG) pressure iteration;
6. velocity correction using pressure gradients located consistently with the staggered velocity components;
7. convergence checks based on velocity updates, local divergence, global mass balance, and pressure convergence.

Velocity components are stored on cell faces and pressure is stored at cell centers. Cell-centered velocity values are reconstructed for CSV output and post-processing.

## Convergence contract

A production case is reported as `converged` only when all of the following remain satisfied for the configured number of consecutive iterations:

- dimensionless velocity-update `Linf` residual;
- dimensionless pseudo-time update rate `Linf`, computed as `max(|delta u|, |delta v|) * L / (U_lid^2 * dt)`;
- separate dimensionless steady momentum equation `Linf` residuals on active u and v faces, evaluated on the corrected velocity and updated pressure;
- dimensionless divergence `Linf` residual;
- dimensionless divergence `L2` residual;
- global boundary mass imbalance;
- successful pressure-Poisson convergence.

Possible terminal states include:

- `converged`
- `max_iterations`
- `pressure_not_converged`
- `stagnated`
- `diverged`
- `non_finite`

Use `--strict` when a script or CI job must fail if any requested case does not converge.

The update-rate gate prevents a very small pseudo-time step from satisfying the raw velocity-update tolerance by itself. The default rate threshold is `1e-5` and can be set using `--tol-steady-rate`. It is a provisional regression tolerance, not a discretization-error bound. The direct steady momentum residuals evaluate `-u·grad(u) - grad(p) + nu*laplacian(u)` using the same spatial stencil as the predictor, without pseudo-time or relaxation scaling. Both component maxima are scaled by `L/U_lid^2`; the default `--tol-momentum` is `1e-5`. This is a check of the discrete steady equations, not proof of continuum accuracy. The computed time step is never increased to meet the configured minimum; an invalid or too-small step produces an error.

The canonical CI regression also runs a three-step negative control with `dt=1e-6`, verifying that a small raw velocity update does not produce a false converged status. A second negative control relaxes the rate gate to isolate the direct momentum gate.

## Quick start

On Linux, WSL, or a Linux HPC node:

```bash
bash scripts/run_single.sh
```

This builds the solver and runs the canonical strict case:

```text
N = 32
Re = 100
scheme = upwind
pressure solver = RBSOR
```

A successful run ends with `status=converged` and writes CSV files to `results/data/`.

## Available runs

```bash
bash scripts/run_smoke_test.sh   # compilation and output check only
bash scripts/run_single.sh       # canonical converged regression
bash scripts/run_quick.sh        # four fast Re=100 cases
bash scripts/run_medium.sh       # six N=32 cases at Re=100/400/1000
bash scripts/run_grid.sh         # N=16/32/64 grid sequence at Re=100
bash scripts/run_re1000.sh       # strict N=32, Re=1000 central case (reverify under new step policy)
bash scripts/run_full.sh         # complete 36-case configuration
```

The full mode includes RBGS and grids up to `N=128`; it is intended for a workstation or HPC node.

## Direct command-line use

```bash
bash scripts/build.sh

bin/lid_cavity \
  --single \
  --N 32 \
  --Re 100 \
  --scheme upwind \
  --pressure RBSOR \
  --strict
```

Important numerical options include:

```text
--maxIter
--poisson-maxIter
--tol-velocity
--tol-steady-rate
--tol-momentum
--tol-divergence
--tol-divergence-l2
--poisson-tol
--alpha-u
--alpha-p
--cfl
--dt-max
--min-iterations
--consecutive-passes
```

Run `bin/lid_cavity --help` for the complete interface.

## CMake and tests

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

The CTest suite includes:

- discrete operator verification;
- production momentum stencil tests for moving-wall diffusion, constant pressure gradients, pressure gauge invariance and scheme-specific time-step bounds;
- manufactured spatial momentum convergence on 16/32/64 grids, with first-order upwind and second-order central expectations;
- analytically forced flow integration using the shared production predictor and projection;
- geometric multigrid Neumann eigenmode, gauge, projection and canonical cavity regressions;
- manufactured Poisson verification and grid refinement;
- convergence-state logic;
- the canonical production-solver regression.

For sanitizer checks:

```bash
cmake -S . -B build/sanitized \
  -DCMAKE_BUILD_TYPE=Debug \
  -DLIDCAVITY_ENABLE_SANITIZERS=ON
cmake --build build/sanitized --parallel
ctest --test-dir build/sanitized --output-on-failure
```

## Geometric multigrid and repeated benchmark

```bash
bin/lid_cavity --single --N 32 --Re 100 --scheme upwind --pressure MG --strict
python3 scripts/benchmark_pressure_solvers.py \
    --binary bin/lid_cavity --output results/pressure-study \
    --grids 32 64 --reynolds 100 --schemes upwind \
    --solvers RBSOR MG --repetitions 3
```

MG uses a zero-mean cell-centered Neumann pressure correction, red-black pre/post smoothing, volume-average restriction, bilinear prolongation and an iterative coarse-grid solve. It counts V-cycles rather than individual relaxation sweeps. Compare elapsed time at equal convergence and Ghia agreement, not iteration counts across algorithms. No pressure-solver speedup is asserted before measured runs.

The benchmark writes raw outcomes, a repeated-run summary, build/source metadata and per-run logs. A group receives a headline median only if every repetition passes convergence and Ghia thresholds. Use a fresh output directory for each study. On a Slurm cluster, submit `hpc/pressure_benchmark.slurm` with the appropriate site-specific partition/account; use `SOURCE_REVISION` for exported source without Git metadata.

## OpenMP build and scaling

```bash
cmake -S . -B build/openmp -DCMAKE_BUILD_TYPE=Release -DLIDCAVITY_ENABLE_OPENMP=ON
cmake --build build/openmp --parallel
OMP_NUM_THREADS=2 ctest --test-dir build/openmp --output-on-failure
python3 scripts/benchmark_pressure_solvers.py \
    --binary build/openmp/lid_cavity --output results/openmp-study \
    --grids 64 128 --reynolds 100 --schemes upwind \
    --solvers MG --threads 1 2 4 --repetitions 3
```

The OpenMP build parallelizes independent spatial loops and each red-black color separately, retaining synchronization between colors. Grids below 64 use serial loops to avoid excessive threading overhead. The production equivalence test compares u, v and pressure after identical fixed-work runs using one and four threads. This is an equivalence check, not a measured speedup. The benchmark records the binary build information and actual thread-team size, pins the thread policy, and rejects mismatched team counts. Slurm users can submit `hpc/openmp_benchmark.slurm` with the appropriate site-specific partition/account.

## Output files

Each case writes:

```text
results/data/study_summary_<mode>.csv
results/data/case_<id>_..._history.csv
results/data/case_<id>_..._fields.csv
```

The summary separates:

- execution status;
- iterative convergence;
- pressure convergence;
- divergence metrics;
- runtime;
- normalized pseudo-time update rate (`FinalSteadyRateLinf`);
- separate momentum equation residuals (`FinalMomentumULinf`, `FinalMomentumVLinf`);
- actual thread-team size (`ActualThreads`);
- Ghia benchmark agreement.

The history file stores iteration-by-iteration convergence information. The field file contains cell-center coordinates, velocity, pressure, speed, and vorticity.

## Ghia benchmark comparison

For `Re=100`, `400`, and `1000`, the solver compares:

- horizontal velocity `u(y)` on the vertical centerline;
- vertical velocity `v(x)` on the horizontal centerline.

The code reports `L2` and `Linf` errors. These are reference-benchmark comparisons, not experimental validation.

## Repository structure

```text
src/lid_cavity.cpp              production staggered-grid solver
include/lidcavity/              reusable verification interfaces
src/verification/               operator, Poisson, and convergence components
tests/                          CTest verification programs
scripts/                        build, run and benchmark helpers
hpc/                            Slurm pressure benchmark entry point
postprocess/                    Python plotting scripts
docs/                           method and verification notes
results/data/                   generated CSV output
.github/workflows/              smoke and numerical-verification CI
```

## Scope and limitations

This is an educational CFD and numerical-verification project, not a production CFD package.

Current limitations include:

- serial and optional OpenMP CPU execution; no MPI or GPU backend for this shared MAC core yet;
- explicit pseudo-time momentum advancement;
- multigrid currently uses geometric coarsening on square grids; each level above 8 must have an even dimension;
- the combined explicit time-step bounds are frozen-coefficient estimates, not a proof of nonlinear wall stability;
- no independent temporal-order study yet;
- no formal experimental validation;
- the exhaustive 36-case study can be computationally expensive, especially with RBGS and `N=128`.

The separate solver-comparison repository retains historical cross-language, streamfunction-vorticity and CUDA work. The optional OpenMP build here is a first shared-core backend; timings must not be mixed with those different formulations.

## Reference

Ghia, U., Ghia, K. N., & Shin, C. T. (1982). *High-Re solutions for incompressible flow using the Navier–Stokes equations and a multigrid method*. Journal of Computational Physics, 48(3), 387–411.

## Author

Ahmed Kandil — [Portfolio](https://kandil2001.github.io/) · [LinkedIn](https://www.linkedin.com/in/ahmed-kandil03/) · [ORCID](https://orcid.org/0009-0007-2724-4565)

Released under the [MIT License](LICENSE).
