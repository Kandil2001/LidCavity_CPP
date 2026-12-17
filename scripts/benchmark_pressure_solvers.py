#!/usr/bin/env python3
"""Repeat convergence-controlled cavity solves; preserve failed cases and metadata."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import tempfile
import time

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--grids", nargs="+", type=int, default=[32, 64])
    parser.add_argument("--reynolds", nargs="+", type=int, default=[100])
    parser.add_argument("--schemes", nargs="+", choices=["upwind", "central"], default=["upwind"])
    parser.add_argument("--solvers", nargs="+", choices=["RBGS", "RBSOR", "MG"], default=["RBSOR", "MG"])
    parser.add_argument("--repetitions", type=int, default=3)
    parser.add_argument("--threads", nargs="+", type=int, default=[1])
    parser.add_argument("--timeout", type=float, default=1800)
    parser.add_argument("--seed", type=int, default=20261217)
    parser.add_argument("--source-revision", help="Source commit for exported source without Git")
    parser.add_argument("--build-metadata", type=Path, help="Compiler and build configuration record")
    args = parser.parse_args()
    if args.repetitions < 1 or args.timeout <= 0 or min(args.grids) < 2 or min(args.reynolds) < 1 or min(args.threads) < 1:
        parser.error("positive repetitions, timeout, Reynolds numbers and grids >=2 required")
    if any(n < 64 for n in args.grids) and any(t > 1 for t in args.threads):
        parser.error("thread scaling requires grids >=64 to activate OpenMP loops")
    allocation = os.environ.get("SLURM_CPUS_PER_TASK")
    if allocation and max(args.threads) > int(allocation):
        parser.error("requested threads exceed Slurm CPU allocation")
    binary = args.binary.resolve(strict=True)
    build_info = subprocess.check_output([str(binary), "--build-info"], text=True).strip()
    if any(t > 1 for t in args.threads) and "OpenMP=1" not in build_info.splitlines():
        parser.error("thread scaling requires an OpenMP-enabled binary")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    root = Path(__file__).resolve().parents[1]
    try:
        git = subprocess.run(["git", "-C", str(root), "rev-parse", "HEAD"], capture_output=True, text=True)
        commit = git.stdout.strip() if git.returncode == 0 else None
    except FileNotFoundError:
        commit = None
    meta = {"commit": args.source_revision or commit,
            "build_metadata": args.build_metadata.read_text() if args.build_metadata else None,
            "slurm": {key: value for key, value in os.environ.items() if key in ("SLURM_JOB_ID", "SLURM_CPUS_PER_TASK", "SLURM_JOB_PARTITION", "SLURM_JOB_NODELIST")},
            "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
            "binary_build_info": build_info,
            "host": platform.node(), "platform": platform.platform(),
            "cpu_count": os.cpu_count(), "processor": platform.processor(),
            "grids": args.grids, "reynolds": args.reynolds, "schemes": args.schemes,
            "solvers": args.solvers, "threads": args.threads, "repetitions": args.repetitions,
            "openmp_environment": {"OMP_DYNAMIC": "FALSE", "OMP_PROC_BIND": "close", "OMP_PLACES": "cores"},
            "timeout_seconds": args.timeout, "order_seed": args.seed,
            "timing": "solver reported runtime excludes postprocessing; external wall time retained separately",
            "initialization": "fresh process, zero initial field, no continuation",
            "units": "MG counts V-cycles; RBGS/RBSOR count sweeps; iteration counts are not comparable"}
    (output / "metadata.json").write_text(json.dumps(meta, indent=2)+"\n")
    matrix = list(itertools.product(args.grids,args.reynolds,args.schemes,args.solvers,args.threads,range(1,args.repetitions+1)))
    random.Random(args.seed).shuffle(matrix)
    rows = []
    metrics = ["Status","Quality","Iterations","FinalVelocityLinf","FinalSteadyRateLinf",
               "FinalMomentumULinf","FinalMomentumVLinf","FinalRcDiv","FinalDivergenceL2",
               "GlobalMassImbalance","FailedPressureSolves","AvgPoissonIterations","Runtime_s",
               "HasGhia","ValidationPass","Ghia_u_L2","Ghia_v_L2","ActualThreads"]
    fields = ["N","Re","Scheme","PressureSolver","Threads","Repetition","Outcome","ReturnCode","Wall_s"]+metrics
    with (output/"runs.csv").open("w", newline="") as file:
        writer=csv.DictWriter(file,fieldnames=fields)
        writer.writeheader()
        for index,(n,re,scheme,solver,threads,rep) in enumerate(matrix,1):
            row=dict(N=n,Re=re,Scheme=scheme,PressureSolver=solver,Threads=threads,Repetition=rep)
            command=[str(binary),"--single","--N",str(n),"--Re",str(re),"--scheme",scheme,
                     "--pressure",solver,"--strict","--no-fields"]
            env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
                       OMP_PROC_BIND="close", OMP_PLACES="cores")
            start=time.monotonic()
            with tempfile.TemporaryDirectory() as work:
                log=output/f"run_{index:04d}.log"
                with log.open("w") as stream:
                    try:
                        process=subprocess.run(command,cwd=work,stdout=stream,stderr=subprocess.STDOUT,timeout=args.timeout,env=env)
                        row["ReturnCode"]=process.returncode
                        row["Outcome"]="failed"
                        summary=Path(work)/"results/data/study_summary_single.csv"
                        if summary.exists():
                            with summary.open() as source:
                                result=list(csv.DictReader(source))
                            if len(result)==1:
                                row.update({key:result[0].get(key,"") for key in metrics})
                                if process.returncode==0 and row["Status"]=="converged" and row["ActualThreads"]==str(threads):
                                    finite=all(math.isfinite(float(row[k])) for k in
                                               ("FinalVelocityLinf","FinalSteadyRateLinf","FinalMomentumULinf","FinalMomentumVLinf","Runtime_s"))
                                    if finite and row["HasGhia"]=="1" and row["ValidationPass"]=="1":
                                        row["Outcome"]="accepted"
                                    elif finite:
                                        row["Outcome"]="converged_unvalidated"
                    except subprocess.TimeoutExpired:
                        row["Outcome"]="timeout"
                row["Wall_s"]=time.monotonic()-start
                writer.writerow(row)
                file.flush()
                rows.append(row)
                print(index,len(matrix),n,re,scheme,solver,threads,rep,row["Outcome"],flush=True)
    with (output/"summary.csv").open("w",newline="") as file:
        writer=csv.writer(file)
        writer.writerow(["N","Re","Scheme","PressureSolver","Threads","Accepted","Attempted","MedianRuntime_s","RuntimeStdev_s"])
        for n,re,scheme,solver,threads in itertools.product(args.grids,args.reynolds,args.schemes,args.solvers,args.threads):
            group=[r for r in rows if (r["N"],r["Re"],r["Scheme"],r["PressureSolver"],r["Threads"])==(n,re,scheme,solver,threads)]
            times=[float(r["Runtime_s"]) for r in group if r["Outcome"]=="accepted"]
            # Do not publish a headline median from a partially failed group.
            full=len(times)==len(group) and bool(times)
            writer.writerow([n,re,scheme,solver,threads,len(times),len(group),
                             statistics.median(times) if full else "",
                             statistics.stdev(times) if full and len(times)>1 else ""])
    return 0 if all(r["Outcome"]=="accepted" for r in rows) else 2

if __name__=="__main__":
    raise SystemExit(main())
