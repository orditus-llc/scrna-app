"""Download CellGuide's canonical marker genes: short, literature-based marker lists per cell type
(and per tissue), published by CZ CELLxGENE Discover's CellGuide and taken from the HuBMAP
ASCT+B tables. Each cell type comes with its Cell Ontology ID, so it lines up with the Census
marker tables. Human gene symbols only. Saved to data/markers/cellguide/<snapshot>/ (never
committed): one table (TSV, gzip) and a provenance file (JSON) with the snapshot, the date and the
table's SHA-256.

CellGuide publishes one small file per cell type; cell types without canonical markers have no file.
Licence: CZ CELLxGENE Discover data is CC BY 4.0 and ASCT+B tables are CC BY 4.0; the files
themselves state none, so confirm before hosting a copy. Cite CZ CELLxGENE Discover (2025) and HuBMAP.

    conda activate scrna
    python scripts/download_cellguide_markers.py              # the latest snapshot
    python scripts/download_cellguide_markers.py --snapshot 1793556244
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import sys
import urllib.error
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scrna_analysis import marker_sources  # noqa: E402

BASE = "https://cellguide.cellxgene.cziscience.com"


def fetch_json(url: str):
    with urllib.request.urlopen(url, timeout=60) as response:
        return json.load(response)


def canonical_file(snapshot: str, term: str) -> list[dict] | None:
    """One cell type's canonical markers, or None when CellGuide has none for it (no file)."""
    try:
        with urllib.request.urlopen(f"{BASE}/{snapshot}/canonical_marker_genes/{term.replace(':', '_')}.json",
                                    timeout=60) as response:
            body = response.read()
    except urllib.error.HTTPError as error:
        if error.code in (403, 404):
            return None
        raise
    return json.loads(body) if body.strip() else None  # some cell types have an empty file


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--snapshot", help="CellGuide snapshot ID (default: the latest)")
    args = parser.parse_args()
    with urllib.request.urlopen(f"{BASE}/latest_snapshot_identifier", timeout=60) as response:
        latest = response.read().decode().strip()
    snapshot = args.snapshot or latest
    print(f"CellGuide snapshot {snapshot} (latest: {latest})")

    cell_types = fetch_json(f"{BASE}/{snapshot}/celltype_metadata.json")
    print(f"{len(cell_types):,} cell types listed; downloading their canonical markers…")
    with concurrent.futures.ThreadPoolExecutor(8) as pool:
        files = dict(zip(cell_types, pool.map(lambda t: canonical_file(snapshot, t), cell_types)))

    rows = [{"ontology_id": term, "cell_type": cell_types[term]["name"], "tissue": r["tissue"],
             "gene": r["symbol"], "gene_name": r.get("name", ""), "publication": r.get("publication", "")}
            for term, markers in files.items() if markers for r in markers]
    table = pd.DataFrame(rows, columns=marker_sources.CELLGUIDE_COLUMNS)
    provenance = {
        "source": marker_sources.CELLGUIDE,
        "snapshot": snapshot,
        "url": f"{BASE}/{snapshot}/canonical_marker_genes/",
        "species": "human",
        "cell_types_listed": len(cell_types),
        "licence": "not stated in the files (CZ CELLxGENE Discover and HuBMAP ASCT+B data are CC BY 4.0); confirm before hosting",
        "citation": marker_sources.CITATIONS[marker_sources.CELLGUIDE],
    }
    path = marker_sources.cellguide_path(snapshot)
    saved = marker_sources.save_cellguide(table, provenance, path)
    print(f"Saved {saved['n_rows']:,} rows for {saved['n_cell_types']:,} cell types to {path}")
    print(f"SHA-256: {saved['table_sha256']}")


if __name__ == "__main__":
    main()
