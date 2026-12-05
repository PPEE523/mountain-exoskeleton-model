"""Fetch selected original Camargo files using HTTP ranges and ZIP CRC checks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import zipfile
from urllib.parse import parse_qsl, urlencode, urlsplit, urlunsplit

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/biomechanics"


def session():
    result = requests.Session()
    result.mount("https://", HTTPAdapter(max_retries=Retry(
        total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504])))
    return result


class RemoteZipFile(io.RawIOBase):
    """Seekable HTTP reader: reject servers that ignore requested byte ranges."""

    def __init__(self, url, size):
        self.url, self.size, self.pos = url, size, 0
        self.http = session()
        self.cache_start, self.cache = 0, b""

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        self.pos = offset + (self.pos if whence == 1 else self.size if whence == 2 else 0)
        if self.pos < 0:
            raise ValueError("Negative seek")
        return self.pos

    def read(self, count=-1):
        end = self.size if count < 0 else min(self.pos + count, self.size)
        if end <= self.pos:
            return b""
        if self.cache_start <= self.pos and end <= self.cache_start + len(self.cache):
            payload = self.cache[self.pos-self.cache_start:end-self.cache_start]
            self.pos = end
            return payload
        # A query distinguishes byte ranges in upstream HTTP caches.
        sep = "&" if "?" in self.url else "?"
        url = f"{self.url}{sep}range_start={self.pos}&range_end={end - 1}"
        with self.http.get(url, headers={"Range": f"bytes={self.pos}-{end - 1}"},
                           timeout=(20, 120), stream=True) as response:
            response.raise_for_status()
            expected = f"bytes {self.pos}-{end - 1}/{self.size}"
            if response.status_code != 206 or response.headers.get("Content-Range") != expected:
                raise IOError(f"Range unavailable: {response.status_code}, {response.headers.get('Content-Range')}")
            resolved = urlsplit(response.url)
            query = urlencode([(k, v) for k, v in parse_qsl(resolved.query)
                               if k not in ("range_start", "range_end")])
            self.url = urlunsplit(resolved._replace(query=query))
            payload = response.content
        if len(payload) != end - self.pos:
            raise IOError("Incomplete HTTP range")
        self.pos = end
        return payload

    def prefetch(self, start, end):
        self.seek(start)
        payload = self.read(end-start)
        self.cache_start, self.cache = start, payload


def metadata(dataset="fcgm3chfff", version=2):
    path = DATA / "metadata" / f"{dataset}_v{version}_files.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    r = session().get(f"https://data.mendeley.com/public-api/datasets/{dataset}/files",
        params={"folder_id": "root", "version": version, "$start": 0, "$limit": 1000},
        headers={"Accept": "application/vnd.mendeley-public-dataset.1+json"}, timeout=40)
    r.raise_for_status()
    path.write_text(json.dumps(r.json(), indent=2), encoding="utf-8")
    return r.json()


def archive(file):
    d = file["content_details"]
    return zipfile.ZipFile(RemoteZipFile(d["download_url"], d["size"]))


def fetch_support():
    files = metadata()
    for file in files:
        if file["filename"] not in ("README.txt", "SubjectInfo.mat"):
            continue
        details = file["content_details"]
        target = DATA / "raw" / file["filename"]
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists() and hashlib.sha256(target.read_bytes()).hexdigest() == details["sha256_hash"]:
            continue
        response = session().get(details["download_url"], timeout=60)
        response.raise_for_status()
        if hashlib.sha256(response.content).hexdigest() != details["sha256_hash"]:
            raise IOError(f"Hash mismatch: {file['filename']}")
        target.write_bytes(response.content)
    file = next(f for f in files if f["filename"] == "scripts.zip")
    if not (DATA / "raw/STRIDES.m").exists():
        with archive(file) as zf:
            fetch_member(zf, "STRIDES.m", DATA / "raw")


def fetch_member(zf, name, dest):
    dest = dest.resolve()
    target = (dest / name).resolve()
    if not target.is_relative_to(dest):
        raise ValueError("Unsafe archive path")
    info = zf.getinfo(name)
    if target.exists() and target.stat().st_size == info.file_size:
        import zlib
        if zlib.crc32(target.read_bytes()) == info.CRC:
            return target
    payload = zf.read(name)  # zipfile verifies each member's CRC32.
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(payload)
    record = dict(member=name, bytes=len(payload), crc32=f"{info.CRC:08x}",
                  sha256=hashlib.sha256(payload).hexdigest())
    with (DATA / "metadata" / "download_manifest.jsonl").open("a") as stream:
        stream.write(json.dumps(record) + "\n")
    print(f"Fetched {name} ({len(payload):,} bytes)", flush=True)
    return target


def fetch_batch(file, names, dest=None):
    """Coalesce nearby entries so downloading many small MAT files is practical."""
    dest = dest or DATA / "raw"
    with archive(file) as zf:
        selected = sorted((zf.getinfo(n) for n in names), key=lambda i: i.header_offset)
        groups = []
        for info in selected:
            target = dest / info.filename
            if target.exists() and target.stat().st_size == info.file_size:
                import zlib
                if zlib.crc32(target.read_bytes()) == info.CRC:
                    continue
            end = info.header_offset + 30 + len(info.filename.encode()) + len(info.extra) + info.compress_size + 128
            end = min(end, zf.fp.size)
            if (groups and info.header_offset - groups[-1][1] < 65536
                    and end - groups[-1][0] < 16 * 1024**2):
                groups[-1][1] = end
                groups[-1][2].append(info)
            else:
                groups.append([info.header_offset, end, [info]])
        print(f"Downloading {sum(len(g[2]) for g in groups)} files in {len(groups)} ranges", flush=True)
        def download_groups(subset):
            if not subset:
                return
            with archive(file) as worker_zip:
                for start, end, infos in subset:
                    worker_zip.fp.prefetch(start, end)
                    for info in infos:
                        fetch_member(worker_zip, info.filename, dest)

        with ThreadPoolExecutor(max_workers=4) as pool:
            futures = [pool.submit(download_groups, groups[i::4]) for i in range(4)]
            for future in futures:
                future.result()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dataset", default="fcgm3chfff")
    p.add_argument("--archive", default="scripts.zip")
    p.add_argument("--match", default="")
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--subjects", help="Comma-separated subjects; use all for all subjects")
    p.add_argument("--modes", default="ramp,stair,treadmill")
    p.add_argument("--sensors", default="id,ik,jp,gcLeft,gcRight,conditions")
    args = p.parse_args()
    if args.fetch:
        fetch_support()
    file = next(f for f in metadata(args.dataset) if f["filename"] == args.archive)
    with archive(file) as zf:
        infos = zf.infolist()
        index = [dict(name=i.filename, size=i.file_size, compressed=i.compress_size,
                      crc32=f"{i.CRC:08x}", offset=i.header_offset) for i in infos]
        (DATA / "metadata" / (args.archive + ".index.json")).write_text(json.dumps(index, indent=2))
        if args.subjects:
            names = []
            subjects = args.subjects.split(",")
            for info in infos:
                parts = info.filename.split("/")
                if (len(parts) == 5 and info.filename.endswith(".mat")
                        and (args.subjects == "all" or parts[0] in subjects)
                        and parts[2] in args.modes.split(",")
                        and parts[3] in args.sensors.split(",")):
                    names.append(info.filename)
            if args.fetch:
                fetch_batch(file, names)
            else:
                print(f"{len(names)} selected files, {sum(zf.getinfo(n).file_size for n in names)/1e6:.1f} MB")
            return
        for info in infos:
            if args.match.lower() in info.filename.lower() and not info.is_dir():
                if args.fetch:
                    fetch_member(zf, info.filename, DATA / "raw")
                else:
                    print(info.file_size, info.filename)


if __name__ == "__main__":
    main()
