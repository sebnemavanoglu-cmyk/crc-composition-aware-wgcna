"""Download public GEO SOFT/matrix files used by the clinical microarray analyses.

Run from the repository root:
    python data/acquire_public_microarray_data.py

Downloads are saved under data/raw/ and are deliberately ignored by Git.
The script only downloads public source files; it does not create processed matrices.
"""
from pathlib import Path
from urllib.request import urlretrieve
import hashlib

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "raw"
OUT.mkdir(parents=True, exist_ok=True)

FILES = {
    "GSE271719_family.soft.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE271nnn/GSE271719/soft/GSE271719_family.soft.gz",
    "GSE39582_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39582/matrix/GSE39582_series_matrix.txt.gz",
    "GSE13294_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE13nnn/GSE13294/matrix/GSE13294_series_matrix.txt.gz",
    "GSE4554_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4554/matrix/GSE4554_series_matrix.txt.gz",
}

for name, url in FILES.items():
    target = OUT / name
    if target.exists():
        print(f"EXISTS  {name}")
    else:
        print(f"GET     {url}")
        urlretrieve(url, target)
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    print(f"SHA256  {name}  {digest}")

print("Done. Record these SHA256 values in data/input_checksums.tsv before analysis.")
