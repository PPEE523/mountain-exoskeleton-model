"""Verify every selected original MAT file against the official ZIP central directory."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import zlib

from camargo_download import DATA
from preprocess_biomechanics import RESULTS, write_csv


def main():
    indexes = sorted((DATA / "metadata").glob("Subjects_*.zip.index.json"))
    expected_indexes = {"Subjects_Part1_AB06-AB14.zip.index.json",
                        "Subjects_Part2_AB15-AB24.zip.index.json",
                        "Subjects_Part3_AB25-AB30.zip.index.json"}
    if {p.name for p in indexes} != expected_indexes:
        raise SystemExit("Expected indexes for all three official archives; run run_data_pipeline.py --download")
    metadata = {}
    for path in (DATA / "metadata").glob("*_v2_files.json"):
        for file in json.loads(path.read_text(encoding="utf-8")):
            metadata[file["filename"]] = file
    rows, missing, bad = [], [], []
    subjects = set()
    expected = 0
    for path in indexes:
        archive_name = path.name.removesuffix(".index.json")
        source = metadata[archive_name]
        for entry in json.loads(path.read_text(encoding="utf-8")):
            name = entry["name"]
            parts = name.split("/")
            if not (len(parts) == 5 and name.endswith(".mat") and
                    parts[2] in ("ramp", "stair", "treadmill") and
                    parts[3] in ("id", "ik", "jp", "conditions", "gcLeft", "gcRight")):
                continue
            expected += 1
            subjects.add(parts[0])
            local = DATA / "raw" / name
            if not local.exists():
                missing.append(name)
                continue
            payload = local.read_bytes()
            crc = f"{zlib.crc32(payload):08x}"
            valid = crc == entry["crc32"] and len(payload) == entry["size"]
            if not valid:
                bad.append(name)
            rows.append(dict(member=name, bytes=len(payload), sha256=hashlib.sha256(payload).hexdigest(),
                crc32=crc, archive=archive_name, source_file_id=source["id"],
                source_archive_sha256=source["content_details"]["sha256_hash"], crc32_matches=valid))
    write_csv(RESULTS / "file_manifest.csv", rows)
    report = dict(selected_files_expected=expected, selected_files_local=len(rows),
        missing_count=len(missing), mismatched_count=len(bad),
        subjects_with_selected_trials=sorted(subjects),
        total_selected_bytes=sum(r["bytes"] for r in rows),
        files_per_subject=dict(Counter(r["member"].split("/")[0] for r in rows)),
        files_per_sensor=dict(Counter(r["member"].split("/")[3] for r in rows)),
        missing_files=missing, mismatched_files=bad,
        verification="Each downloaded member checked against official archive CRC32 and length; local SHA256 recorded; full ZIP SHA256 not verified")
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "audit_report.json").write_text(json.dumps(report, indent=2))
    print(json.dumps({k: v for k, v in report.items() if k not in ('missing_files', 'mismatched_files')}, indent=2))
    if missing or bad:
        raise SystemExit("Dataset incomplete or corrupt; inspect audit_report.json")


if __name__ == "__main__":
    main()
