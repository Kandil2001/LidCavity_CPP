"""Production regression: small time steps must not masquerade as steady state."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

binary = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as work:
    args = [str(binary), "--single", "--N", "16", "--Re", "100",
            "--scheme", "upwind", "--pressure", "RBSOR", "--no-fields",
            "--strict", "--maxIter", "3", "--min-iterations", "1",
            "--consecutive-passes", "1", "--tol-velocity", "0.01",
            "--tol-steady-rate", "1e-5", "--tol-momentum", "1e6", "--dt-max", "1e-6"]
    result = subprocess.run(args, cwd=work, capture_output=True, text=True, timeout=60)
    if result.returncode != 2:
        raise SystemExit(f"Expected strict nonconvergence (2), got {result.returncode}\n{result.stdout}\n{result.stderr}")
    with open(Path(work) / "results/data/study_summary_single.csv", encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    if len(rows) != 1:
        raise SystemExit("Expected one summary row")
    row = rows[0]
    if row["Status"] != "max_iterations" or int(row["FailedPressureSolves"]) != 0:
        raise SystemExit(f"Unexpected termination or pressure failure: {row}")
    raw = float(row["FinalVelocityLinf"])
    rate = float(row["FinalSteadyRateLinf"])
    if not (math.isfinite(raw) and math.isfinite(rate) and raw < 0.01 and rate > 1e-5):
        raise SystemExit(f"Negative control did not isolate the steady-rate gate: raw={raw}, rate={rate}")
    if not math.isclose(rate, raw / 1e-6, rel_tol=1e-8):
        raise SystemExit("Normalized rate is inconsistent with velocity update and time step")
    if float(row["FinalRcDiv"]) > 1e-9 or float(row["FinalDivergenceL2"]) > 2e-10:
        raise SystemExit("Negative control failed continuity thresholds")
    if float(row["GlobalMassImbalance"]) > 1e-12:
        raise SystemExit("Negative control failed global mass balance")
    print(f"Small-step false convergence prevented: update={raw:.6g}, rate={rate:.6g}")
    # Isolate the new momentum gate by allowing the raw and normalized updates.
    momentum_args = args.copy()
    momentum_args[momentum_args.index("--tol-steady-rate") + 1] = "1e6"
    momentum_args[momentum_args.index("--tol-momentum") + 1] = "1e-5"
    momentum = subprocess.run(momentum_args, cwd=work, capture_output=True, text=True, timeout=60)
    if momentum.returncode != 2:
        raise SystemExit(f"Momentum gate did not prevent false convergence: {momentum.stdout}\n{momentum.stderr}")
    with open(Path(work) / "results/data/study_summary_single.csv", encoding="utf-8") as file:
        row = next(csv.DictReader(file))
    ru, rv = (float(row[key]) for key in ("FinalMomentumULinf", "FinalMomentumVLinf"))
    if not (math.isfinite(ru) and math.isfinite(rv) and max(ru, rv) > 1e-5
            and float(row["FinalVelocityLinf"]) < 0.01
            and float(row["FinalSteadyRateLinf"]) < 1e6
            and float(row["FinalRcDiv"]) <= 1e-9
            and float(row["FinalDivergenceL2"]) <= 2e-10
            and float(row["GlobalMassImbalance"]) <= 1e-12
            and row["Status"] == "max_iterations" and int(row["FailedPressureSolves"]) == 0):
        raise SystemExit(f"Negative control did not isolate the momentum gate: {row}")
    print(f"Momentum false convergence prevented: Ru={ru:.6g}, Rv={rv:.6g}")
    # A configured maximum below the step floor must be rejected, never clamped upward.
    floor = subprocess.run([str(binary), "--single", "--dt-max", "1e-10"],
                           cwd=work, capture_output=True, text=True, timeout=10)
    if floor.returncode != 1 or "dt-max >= dt-min" not in floor.stderr:
        raise SystemExit(f"Unsafe time-step configuration not rejected: {floor.stderr}")
    print("Time-step floor regression passed.")
