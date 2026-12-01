"""Verify locally downloaded inputs against data/input_checksums.tsv.

Replace TO_BE_RECORDED_AFTER_DOWNLOAD with a SHA256 value after the first download.
This script rejects placeholder or missing entries rather than silently passing them.
"""
from pathlib import Path
import csv
import hashlib
import sys

ROOT = Path(__file__).resolve().parents[1]
manifest = ROOT / "data" / "input_checksums.tsv"
failed = False
with manifest.open(encoding="utf-8", newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        path = ROOT / "data" / row["relative_path"]
        recorded = row["sha256"].strip()
        if recorded.startswith("TO_BE") or recorded.startswith("ARCHIVED"):
            print(f"UNVERIFIED  {row['relative_path']} ({recorded})")
            failed = True
            continue
        if not path.is_file():
            print(f"MISSING     {row['relative_path']}")
            failed = True
            continue
        observed = hashlib.sha256(path.read_bytes()).hexdigest()
        if observed.lower() != recorded.lower():
            print(f"MISMATCH    {row['relative_path']}")
            failed = True
        else:
            print(f"OK          {row['relative_path']}")
sys.exit(1 if failed else 0)
