"""Run experiments on the integrated model in a separate output directory."""
import argparse
import subprocess
import sys
import time

from experiments.common import ROOT,OUT,save_json


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--figures-only",action="store_true")
    args=parser.parse_args()
    if args.workers<1:parser.error("workers must be positive")
    commands=[("figures",["-m","experiments.baseline_figures"])]
    if not args.figures_only:
        commands=[("unit_tests",["-m","unittest","discover","-s","tests","-v"]),
            ("historical_reproduction",["-m","experiments.historical_tables","--check"]),
            ("foundation",["-m","experiments.foundation"]),
            ("dynamics",["-m","experiments.simulation","dynamics"]),
            ("risk",["-m","experiments.simulation","risk","--workers",str(args.workers)]),
            ("priority",["-m","experiments.simulation","priority"]),
            ("optimization",["-m","experiments.decisions","optimization"]),
            ("deployment",["-m","experiments.decisions","deployment"]),
            ("robustness",["-m","experiments.robustness"])]+commands+[("audit",["-m","experiments.audit"])]
    (OUT/"logs").mkdir(parents=True,exist_ok=True)
    runs=[]
    for name,arguments in commands:
        start=time.perf_counter();print("START",name,flush=True)
        log_path = OUT/"logs"/(name+".txt")
        with log_path.open("w", encoding="utf-8") as log:
            result=subprocess.run([sys.executable,*arguments],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        runs.append(dict(stage=name,command=["python",*arguments],exit_code=result.returncode,
                         elapsed_seconds=time.perf_counter()-start))
        save_json("figure_rebuild_log" if args.figures_only else "execution_log",runs)
        if result.returncode:
            raise SystemExit(f"{name} failed; inspect {log_path}")
        print("DONE",name,flush=True)


if __name__=="__main__":main()
