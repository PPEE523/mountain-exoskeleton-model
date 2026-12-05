"""Build a reproducible processed-data Release archive and SHA256 manifest."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import tarfile

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results/biomechanics"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024**2), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT.parent / "deliverables")
    parser.add_argument("--version", default="biomechanics-data-v1")
    args = parser.parse_args()
    audit = json.loads((RESULTS / "audit_report.json").read_text(encoding="utf-8"))
    processing = json.loads((RESULTS / "processing_report.json").read_text(encoding="utf-8"))
    if audit["missing_count"] or audit["mismatched_count"] or processing["trial_errors"]:
        raise SystemExit("Resolve input/processing errors before packaging")
    files = [ROOT / "data/biomechanics/processed/normalized_strides.npz"]
    files += [ROOT / f"data/biomechanics/{name}" for name in ("README.txt", "sources.csv", "assumptions.json")]
    files += sorted(p for p in RESULTS.rglob("*") if p.is_file() and p.name != "release_assets.json")
    files = sorted(set(files))
    manifest = dict(version=args.version, source_dataset="Camargo 2021, official version 2",
        license="CC BY 4.0", source_doi="10.1016/j.jbiomech.2021.110320",
        subjects=len(processing["subjects_processed"]), accepted_strides=processing["accepted_unique_strides"],
        files=[dict(path=str(p.relative_to(ROOT)), bytes=p.stat().st_size, sha256=sha256(p)) for p in files])
    manifest_path = ROOT / "data/biomechanics/processed/bundle_manifest.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, sort_keys=True, indent=2)+"\n", encoding="utf-8")
    files.append(manifest_path)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    target = args.output_dir / f"{args.version}.tar.gz"
    with target.open("wb") as output:
        with gzip.GzipFile(filename="", fileobj=output, mode="wb", compresslevel=1, mtime=0) as compressed:
            with tarfile.open(fileobj=compressed, mode="w") as archive:
                for path in sorted(files):
                    info = archive.gettarinfo(str(path), arcname=str(path.relative_to(ROOT)))
                    info.mtime, info.uid, info.gid = 0, 0, 0
                    info.uname = info.gname = ""
                    info.mode = 0o644
                    with path.open("rb") as content:
                        archive.addfile(info, content)
    digest = sha256(target)
    checksum = target.with_name(f"{args.version}.sha256")
    checksum.write_text(f"{digest}  {target.name}\n", encoding="utf-8")
    receipt = dict(tag=args.version, archive=target.name, bytes=target.stat().st_size,
        sha256=digest, checksum=checksum.name, file_count=len(files),
        release_url=f"https://github.com/PPEE523/mountain-exoskeleton-model/releases/tag/{args.version}")
    (RESULTS / "release_assets.json").write_text(json.dumps(receipt, indent=2)+"\n")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
