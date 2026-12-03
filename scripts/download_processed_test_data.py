"""Download a test file that holds *processed* values: Scanpy's "processed PBMC3k".

Used only by the tests, to check how the app recognizes what a file contains. In this file the
main matrix is scaled (negative values, which the app refuses) and its `raw` part holds
log-normalized values for all genes (which the app can offer instead). It is the file behind
`scanpy.datasets.pbmc3k_processed()`, published in CZ CELLxGENE's example data. Saved to data/
(never committed). Users never see it.

    conda activate scrna
    python scripts/download_processed_test_data.py
"""

import hashlib
import urllib.request
from pathlib import Path

URL = "https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad"
OUTPUT = Path(__file__).resolve().parent.parent / "data" / "pbmc3k_processed.h5ad"


def main() -> None:
    if OUTPUT.exists():
        print(f"Already downloaded: {OUTPUT}")
    else:
        OUTPUT.parent.mkdir(exist_ok=True)
        print(f"Downloading {URL} ...")
        with urllib.request.urlopen(URL) as response:
            OUTPUT.write_bytes(response.read())
        print(f"Saved to {OUTPUT}")
    print(f"Size: {OUTPUT.stat().st_size:,} bytes")
    print(f"SHA-256: {hashlib.sha256(OUTPUT.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
