"""Download the Cell Ontology (CL, "basic" edition): the standard family tree of cell types
("naive B cell" is a kind of "B cell", which is a kind of "lymphocyte", …) that CELLxGENE Census
uses for its cell type labels. The Census marker tables use it to compare each cell type only with
cell types it isn't related to. Licence: CC BY 4.0 (cite the Cell Ontology). Saved to data/markers/
(never committed).

    conda activate scrna
    python scripts/download_cell_ontology.py
"""

import hashlib
import urllib.request
from pathlib import Path

# Pinned release, so the Census marker tables (built on GitHub) and the app use the same ontology.
# To update: change the date, download, and paste the new SHA-256 the script prints.
URL = "http://purl.obolibrary.org/obo/cl/releases/2026-11-13/cl-basic.obo"
SHA256 = "983f2beffbca7c4a9e8b0f385752010aeec8f020dd6447656d7bd216de211aef"
OUTPUT = Path(__file__).resolve().parent.parent / "data" / "markers" / "cl-basic.obo"


def main() -> None:
    if OUTPUT.exists() and hashlib.sha256(OUTPUT.read_bytes()).hexdigest() == SHA256:
        print(f"Already downloaded: {OUTPUT}")
    else:  # missing, or another release (e.g. an older unpinned "latest" download)
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        print(f"Downloading {URL} ...")
        request = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(request) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != SHA256:
            raise SystemExit(f"{URL} doesn't match the pinned SHA-256; not saved.")
        OUTPUT.write_bytes(data)
        print(f"Saved to {OUTPUT}")
    version = next((line.split(":", 1)[1].strip() for line in OUTPUT.read_text().splitlines()[:30]
                    if line.startswith("data-version:")), "unknown")
    print(f"Version: {version}")
    print(f"Size: {OUTPUT.stat().st_size:,} bytes")
    print(f"SHA-256: {hashlib.sha256(OUTPUT.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
