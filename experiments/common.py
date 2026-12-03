"""Shared I/O for reruns on the integrated model."""
import csv
from contextlib import contextmanager
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUT_REL = "results/experiments-integrated"
OUT = ROOT / OUT_REL
FIGURES = OUT / "figures"
SETTINGS = json.loads((ROOT / "configs/experiments_v2.json").read_text(encoding="utf-8"))


def write(name, rows):
    rows = list(rows)
    path = OUT / (name + ".csv")
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: json.dumps(v, ensure_ascii=False) if isinstance(v, (dict, tuple, list)) else v
                             for k, v in row.items()})
    return path


def read(name):
    return list(csv.DictReader((OUT / (name + ".csv")).open(encoding="utf-8")))


def save_json(name, value):
    path = OUT / (name + ".json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(8*1024**2), b""):
            digest.update(chunk)
    return digest.hexdigest()


@contextmanager
def parameters(values):
    from model import common
    previous = {key: common[key] for key in values}
    common.update(values)
    try:
        yield
    finally:
        common.update(previous)


def flatten(trip):
    return {key: value for key, value in trip.items() if key != "trajectory"}


def main_guard(stage):
    print(f"START {stage}", flush=True)
