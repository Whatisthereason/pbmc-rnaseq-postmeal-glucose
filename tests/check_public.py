"""Check that the repository holds nothing that must not be published. Run before every commit:

    python -I tests/check_public.py

Fails (exit 1) on: data files or files over 1 MB; notebooks with saved outputs; runs of 8 or more digits
outside checksums and identifiers such as ENSG... (possible participant IDs); e-mail addresses, IP addresses,
private keys and access tokens; absolute home paths. Project-specific patterns can be added from a file
kept outside the repository: PUBLIC_CHECK_LOCAL=<file> (one regular expression per line, # for comments).
"""
import json
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP_DIRS = {".git", "__pycache__", ".pixi"}
DATA_SUFFIXES = {".parquet", ".csv", ".tsv", ".txt", ".json", ".gz", ".zip", ".tar", ".rds", ".rda", ".rdata",
                 ".h5", ".h5ad", ".feather", ".pkl", ".npy", ".npz", ".bam", ".sam", ".vcf", ".fastq", ".log",
                 ".png", ".jpg", ".svg", ".pdf", ".xls", ".xlsx"}
ALLOWED = {"containers/pixi.lock", "containers/pins/cran.sha256", "containers/pins/herv.sha256",
           "containers/pins/iobr_data.sha256"}   # software lock and checksum lists of the container build
MAX_BYTES = 1_000_000
GENERIC = {
    "run of 8+ digits": re.compile(r"(?<![0-9A-Za-z.])\d{8,}(?![0-9A-Za-z])"),
    "e-mail address": re.compile(r"[\w.+-]+@[\w-]+\.[\w.]+"),
    "IP address": re.compile(r"\b(?:\d{1,3}\.){3}\d{1,3}\b"),
    "private key": re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY"),
    "access token": re.compile(r"\b(?:AKIA[0-9A-Z]{16}|gh[pousr]_[A-Za-z0-9]{20,}|xox[abp]-[A-Za-z0-9-]{10,})"),
    "absolute home path": re.compile(r"(?<![\w/])/(?:home|Users)/[A-Za-z]"),
}
SEEDS_AND_DATES = re.compile(r"^(19|20)\d{6}$")   # seeds and batch names written as YYYYMMDD


def local_patterns():
    path = os.environ.get("PUBLIC_CHECK_LOCAL")
    if not path:
        print("note: PUBLIC_CHECK_LOCAL not set, project-specific patterns not checked")
        return {}
    lines = [l.strip() for l in Path(path).read_text().splitlines()]
    return {f"local pattern {i}": re.compile(l, re.I) for i, l in enumerate(lines, 1) if l and not l.startswith("#")}


def problems(path, rel, patterns):
    if path.stat().st_size > MAX_BYTES and rel not in ALLOWED:
        yield "larger than 1 MB"
    if path.suffix.lower() in DATA_SUFFIXES and rel not in ALLOWED:
        yield "data-type file"
    if rel in ALLOWED:
        return
    text = path.read_text(encoding="utf-8", errors="replace")
    if path.suffix == ".ipynb" and any(c.get("outputs") or c.get("execution_count") for c in json.loads(text)["cells"]):
        yield "notebook has saved outputs"
    for n, line in enumerate(text.splitlines(), 1):
        for name, rx in patterns.items():
            for m in rx.finditer(line):
                if name == "run of 8+ digits" and SEEDS_AND_DATES.match(m.group(0)):
                    continue
                yield f"line {n}: {name}"
                break


patterns = {**GENERIC, **local_patterns()}
found = []
for p in sorted(ROOT.rglob("*")):
    rel = p.relative_to(ROOT).as_posix()
    if p.is_file() and not SKIP_DIRS & set(p.relative_to(ROOT).parts):
        found += [(rel, why) for why in problems(p, rel, patterns)]
for rel, why in found:
    print(f"{rel}: {why}")
print(f"{len(found)} problem(s)" if found else "OK: nothing to block publication")
sys.exit(1 if found else 0)
