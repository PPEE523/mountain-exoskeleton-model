"""Run the frozen-theory experiments and figures, retaining each command log."""
import argparse
import subprocess
import sys
import time

from common import ROOT,OUT,save_json


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--figures-only",action="store_true")
    args=parser.parse_args()
    if args.workers<1:parser.error("workers must be positive")
    commands=[("figures",["experiments/figures.py"]),("audit",["experiments/audit.py"])]
    if not args.figures_only:
        commands=[("unit_tests",["-m","unittest","discover","-s","tests","-v"]),
            ("historical_reproduction",["reproduce.py","--check"]),
            ("foundation",["experiments/foundation.py"]),
            ("dynamics",["experiments/simulation.py","dynamics"]),
            ("risk",["experiments/simulation.py","risk","--workers",str(args.workers)]),
            ("priority",["experiments/simulation.py","priority"]),
            ("optimization",["experiments/decisions.py","optimization"]),
            ("deployment",["experiments/decisions.py","deployment"]),
            ("robustness",["experiments/robustness.py"])]+commands
    (OUT/"logs").mkdir(parents=True,exist_ok=True)
    runs=[]
    for name,arguments in commands:
        start=time.perf_counter();print("START",name,flush=True)
        with (OUT/"logs"/(name+".txt")).open("w") as log:
            result=subprocess.run([sys.executable,*arguments],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT)
        runs.append(dict(stage=name,command=["python",*arguments],exit_code=result.returncode,
                         elapsed_seconds=time.perf_counter()-start))
        save_json("execution_log",runs)
        if result.returncode:
            raise SystemExit(f"{name} failed; inspect results/experiments/logs/{name}.txt")
        print("DONE",name,flush=True)


if __name__=="__main__":main()
