"""Reproduce the mountain exoskeleton study from the repository root."""
import argparse
from importlib import import_module
import os
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
PAPER = ROOT / "results/paper"
OUTPUT = ROOT / "_reproduction"
PACKAGES = {"numpy": "2.3.5", "scipy": "1.16.3", "matplotlib": "3.10.6",
            "pandas": "2.3.3", "PIL": "12.0.0", "requests": "2.32.5"}


def dependencies():
    for package, expected in PACKAGES.items():
        try:
            module = import_module(package)
        except ImportError as exc:
            raise SystemExit(f"Could not load {package}: {exc}. Run python -m pip install -r requirements.txt.") from exc
        if module.__version__ != expected:
            print(f"{package} {module.__version__} (verified with {expected})", flush=True)


def run(module, *args, **settings):
    subprocess.run(
        [sys.executable, "-m", module, *map(str, args)], cwd=ROOT, check=True,
        env={**os.environ, "PYTHONUNBUFFERED": "1", **{key: str(value) for key, value in settings.items()}},
    )


def figures(results, generated=False):
    from figures.scripts.figure_data import check_and_export

    extracted = OUTPUT / "figure_data" if generated else None
    check_and_export(results, extracted)
    run("figures.scripts.paper_figures", MOUNTAIN_FIGURE_OUTPUT=OUTPUT / "figures/paper",
        MOUNTAIN_PLOT_DATA=extracted or ROOT / "figures/data")
    run("figures.scripts.supporting_figures", MOUNTAIN_FIGURE_INPUT=results,
        MOUNTAIN_FIGURE_OUTPUT=OUTPUT / "figures/supporting")


def quick():
    from experiments.study import Trip, RouteModel, winner
    from src.biomechanics import GaitReference
    from experiments.verification import close_field, read

    run("experiments.historical_tables", "--check")
    policy, design, strategy, lookahead = winner(PAPER)
    model = RouteModel(GaitReference(), policy["user"], policy["route"], design, independent=True, dense=True)
    outcome = model.run(Trip(soc=.25), strategy=strategy, lookahead=lookahead)
    print(f"Candidate {policy['candidate']}: {outcome['event']}, "
          f"{outcome['ascent_m']:.2f} m ascent, {outcome['human_Wh']:.3f} Wh gross human energy.")
    expected = next(row for row in read(PAPER / "finalist_control_convergence.csv")
                    if row["draw"] == "convergence-1-0.25")
    if not all(close_field(str(outcome[field]), expected[field])
               for field in ("event", "ascent_m", "human_Wh", "fatigue", "remaining_Wh")):
        raise SystemExit("Nominal 25%-charge replay differs from the archived convergence case.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--check", action="store_true", help="verify dependencies, checksums and paper inputs")
    modes.add_argument("--quick", action="store_true", help="rerun seven baseline tables and one selected trip")
    modes.add_argument("--all", action="store_true", help="recompute the manuscript experiments and figures")
    modes.add_argument("--figures", action="store_true", help="render all figures from frozen source data")
    parser.add_argument("--workers", type=int, default=4, help="parallel workers for --all")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be at least 1")
    dependencies()
    from experiments.verification import verify_counts, verify_manifest
    from figures.scripts.figure_data import check_and_export

    verify_manifest()
    if args.check:
        verify_counts()
        check_and_export(PAPER)
        raw = ROOT / "data/biomechanics/raw"
        if not (raw / "SubjectInfo.mat").is_file() or not any(raw.glob("AB06/*/stair/conditions/stair_1_*.mat")):
            print("Optional Camargo original files are absent or incomplete. See docs/data_sources.md "
                  "for full preprocessing and the two original-file tests.")
    elif args.quick:
        quick()
    elif args.figures:
        figures(PAPER)
    else:
        settings = {"MOUNTAIN_RESULTS_OUTPUT": OUTPUT / "results"}
        run("experiments.historical_tables", "--check")
        run("experiments.verification", "replay")
        run("experiments.reference_experiments", "--stage", "baseline", **settings)
        run("experiments.study", "all", "--workers", args.workers, **settings)
        run("experiments.verification", "summarize", **settings)
        run("experiments.verification", "compare", **settings)
        figures(OUTPUT / "results", generated=True)


if __name__ == "__main__":
    main()
