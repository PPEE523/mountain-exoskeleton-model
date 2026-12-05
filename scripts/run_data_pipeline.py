"""Run the full original-data pipeline; add --download to acquire/resume files."""
import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def run(script, *args):
    subprocess.run([sys.executable, str(ROOT / script), *args], cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    if args.download:
        for dataset, archive in (("fcgm3chfff", "Subjects_Part1_AB06-AB14.zip"),
                                 ("k9kvm5tn3f", "Subjects_Part2_AB15-AB24.zip"),
                                 ("jj3r5f9pnf", "Subjects_Part3_AB25-AB30.zip")):
            run("scripts/camargo_download.py", "--dataset", dataset,
                "--archive", archive, "--subjects", "all", "--fetch")
    run("scripts/audit_biomechanics.py")
    run("scripts/preprocess_biomechanics.py")
    run("scripts/analyze_biomechanics.py")
    run("scripts/report_biomechanics.py")
    subprocess.run([sys.executable, "-m", "experiments.historical_tables", "--check"], cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
