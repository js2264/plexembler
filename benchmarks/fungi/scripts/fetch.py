"""Download a pool's reads from ENA: of each FASTQ file, the first bytes the pool
needs (runs.tsv's fetch_1 and fetch_2), in parallel ranged requests, each resumed
until whole; a file taken whole is checked against ENA's md5. Into <data>/<pool>/raw/.

    python3 -I fetch.py <pool> <data folder> [--parts 8] [--more 1.0]

Needs curl. A file already complete is kept, so the script can be run again after a
failure. --more 1.3 fetches 30 % more of each prefix, for when prepare.py says a run
fell short. About 14 GB for a typical pool (pools.tsv: download_gb).
"""

import argparse
import csv
import hashlib
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent


def part(url: str, start: int, end: int, out: Path) -> None:
    """Bytes start..end (inclusive) of url into out, resumed until whole."""
    want = end - start + 1
    for attempt in range(40):
        got = out.stat().st_size if out.exists() else 0
        if got >= want:
            return
        cmd = [
            "curl",
            "-s",
            "--fail",
            "--speed-limit",
            "10000",
            "--speed-time",
            "60",
            "-r",
            f"{start + got}-{end}",
            url,
        ]
        with out.open("ab") as handle:
            done = subprocess.run(cmd, stdout=handle, check=False)
        if done.returncode != 0:
            time.sleep(min(60, 5 * (attempt + 1)))
    raise RuntimeError(f"{url}: bytes {start}-{end} still incomplete after 40 tries")


def fetch(url: str, nbytes: int, total: int, md5: str, out: Path, parts: int) -> str:
    if out.exists() and out.stat().st_size == nbytes:
        return "kept"
    size = -(-nbytes // parts)
    ranges = [
        (i * size, min(nbytes, (i + 1) * size) - 1)
        for i in range(parts)
        if i * size < nbytes
    ]
    tmp = [out.with_name(f"{out.name}.part{i}") for i in range(len(ranges))]
    with ThreadPoolExecutor(len(ranges)) as pool:
        list(
            pool.map(
                lambda a: part(url, a[0][0], a[0][1], a[1]),
                zip(ranges, tmp, strict=True),
            )
        )
    with out.open("wb") as handle:
        for t in tmp:
            with t.open("rb") as piece:
                shutil.copyfileobj(piece, handle, 1 << 24)
            t.unlink()
    if out.stat().st_size != nbytes:
        raise RuntimeError(f"{out}: {out.stat().st_size} bytes, not {nbytes}")
    if nbytes == total and md5:
        digest = hashlib.md5()
        with out.open("rb") as handle:
            while chunk := handle.read(1 << 24):
                digest.update(chunk)
        if digest.hexdigest() != md5:
            out.unlink()
            raise RuntimeError(f"{out}: not ENA's md5 ({md5}); deleted, run again")
        return "whole, md5 checked"
    return "prefix"


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("pool")
    ap.add_argument("data", type=Path)
    ap.add_argument("--manifest", type=Path, default=HERE / "runs.tsv")
    ap.add_argument("--parts", type=int, default=8)
    ap.add_argument("--more", type=float, default=1.0)
    a = ap.parse_args()
    with a.manifest.open() as handle:
        rows = [
            r for r in csv.DictReader(handle, delimiter="\t") if r["pool"] == a.pool
        ]
    if not rows:
        sys.exit(f"{a.pool}: no such pool in {a.manifest}")
    raw = a.data / a.pool / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    total = sum(int(float(r["fetch_1"])) + int(float(r["fetch_2"] or 0)) for r in rows)
    print(f"{a.pool}: {len(rows)} runs, {total / 1e9:.1f} GB", flush=True)
    for r in rows:
        for mate in ("1", "2"):
            url = r[f"url_{mate}"]
            if not url:
                continue
            size = int(float(r[f"size_{mate}"]))
            nbytes = min(size, int(float(r[f"fetch_{mate}"]) * a.more))
            out = raw / f"{r['run']}_{mate}.fastq.gz"
            how = fetch(url, nbytes, size, r[f"md5_{mate}"], out, a.parts)
            print(
                f"{time.strftime('%T')} {r['species_id']} {r['kind']} {out.name}: "
                f"{nbytes / 1e6:,.0f} of {size / 1e6:,.0f} MB, {how}",
                flush=True,
            )


if __name__ == "__main__":
    main()
