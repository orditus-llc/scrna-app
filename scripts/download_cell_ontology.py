"""Download the Cell Ontology (CL, "basic" edition): the standard family tree of cell types
("naive B cell" is a kind of "B cell", which is a kind of "lymphocyte", …) that CELLxGENE Census
uses for its cell type labels. The Census marker tables use it to compare each cell type only with
cell types it isn't related to. Licence: CC BY 4.0 (cite the Cell Ontology). Saved to data/markers/
(never committed).

    conda activate scrna
    python scripts/download_cell_ontology.py
"""

import hashlib
import itertools
import urllib.request
from pathlib import Path

URL = "http://purl.obolibrary.org/obo/cl/cl-basic.obo"  # always the newest release
OUTPUT = Path(__file__).resolve().parent.parent / "data" / "markers" / "cl-basic.obo"


def read_version(lines) -> str:
    """The release named on the "data-version:" line near the top of the file."""
    for line in itertools.islice(lines, 30):
        if line.startswith("data-version:"):
            return line.split(":", 1)[1].strip()
    return "unknown"


def main() -> None:
    request = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0"})
    # Read only the header of the newest release to learn its version; the full file is ~4 MB.
    with urllib.request.urlopen(request) as response:
        latest = read_version(line.decode() for line in response)
    local = read_version(OUTPUT.open()) if OUTPUT.exists() else None

    if local == latest and latest != "unknown":
        print(f"Already up to date: {OUTPUT}")
    else:
        print(f"Downloading {latest} (have: {local or 'nothing'}) from {URL} ...")
        with urllib.request.urlopen(request) as response:
            data = response.read()
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        tmp = OUTPUT.with_suffix(".tmp")  # write then rename, so a failed download never leaves half a file
        tmp.write_bytes(data)
        tmp.replace(OUTPUT)
        print(f"Saved to {OUTPUT}")
    print(f"Version: {read_version(OUTPUT.open())}")
    print(f"Size: {OUTPUT.stat().st_size:,} bytes")
    print(f"SHA-256: {hashlib.sha256(OUTPUT.read_bytes()).hexdigest()}")


if __name__ == "__main__":
    main()
