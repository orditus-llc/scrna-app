"""Download the CELLxGENE Census marker tables built by the GitHub workflow
(.github/workflows/build_census_tables.yml) and published as the GitHub release `census-<release>`
of this repository. Saved to data/markers/census/<release>/ (never committed): one table (TSV, gzip)
and one provenance file (JSON) per species and tissue, plus the release's tissue list (tissues.json).

The Census release comes from the app's settings (`CensusMarkerParams.release`), so the app and its
tables always agree. Only a *published* release is used: a draft can still change, and GitHub hides
it from anyone not logged in. Every table is checked against the SHA-256 in its provenance file
before anything is replaced; if one fails, nothing changes. Other files in the folder are kept.
No login is needed (the repository is public). The Docker build runs this script, so a missing or
unpublished release stops the build instead of shipping the app without its tables.

Census data: CC BY 4.0 (credit in every provenance file and the release notes).

    conda activate scrna
    python scripts/download_census_tables.py
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from scrna_analysis import census_markers  # noqa: E402
from scrna_analysis.params import CensusMarkerParams  # noqa: E402

REPO = "orditus-llc/scrna-app"
API = "https://api.github.com/repos/{repo}/releases/tags/{tag}"


class DownloadError(RuntimeError):
    """The release can't be used; the message says why and what to do."""


def fetch(url: str) -> bytes:
    """The bytes at a URL (GitHub's API asks for a User-Agent)."""
    request = urllib.request.Request(url, headers={"User-Agent": "scrna-app-download",
                                                   "Accept": "application/octet-stream, application/json"})
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read()


def release_assets(release: str, repo: str = REPO, get=fetch) -> dict[str, str]:
    """The published release's files: name -> download address."""
    tag = f"census-{release}"
    try:
        info = json.loads(get(API.format(repo=repo, tag=tag)))
    except urllib.error.HTTPError as error:
        if error.code == 404:
            raise DownloadError(
                f"There's no published release '{tag}' in {repo}. Build the tables with the GitHub workflow "
                "'Build Census marker tables', check them, and publish the draft release; then run this again."
            ) from error
        raise
    if info.get("draft"):
        raise DownloadError(f"The release '{tag}' is still a draft. Publish it on GitHub first.")
    return {a["name"]: a["browser_download_url"] for a in info.get("assets", [])}


def install(release: str, folder: str | Path = census_markers.CENSUS_DIR, repo: str = REPO, get=fetch) -> list[str]:
    """Download, check and install every table of the release. Returns the tables installed
    (e.g. "human_blood"). Raises DownloadError, leaving the folder unchanged, if anything is wrong."""
    assets = release_assets(release, repo, get)
    tables = sorted(name[: -len(".tsv.gz")] for name in assets if name.endswith(".tsv.gz"))
    if census_markers.TISSUE_LIST not in assets:
        raise DownloadError(f"The release census-{release} has no {census_markers.TISSUE_LIST}.")
    if not tables:
        raise DownloadError(f"The release census-{release} has no tables.")
    missing = [t for t in tables if f"{t}.json" not in assets]
    if missing:
        raise DownloadError(f"These tables have no provenance file in the release: {', '.join(missing)}.")

    target = Path(folder) / release
    target.mkdir(parents=True, exist_ok=True)
    names = [census_markers.TISSUE_LIST] + [f"{t}{ext}" for t in tables for ext in (".tsv.gz", ".json")]
    with tempfile.TemporaryDirectory(dir=target.parent, prefix=".download-") as tmp:
        tmp = Path(tmp)
        for name in names:
            (tmp / name).write_bytes(get(assets[name]))
        for t in tables:  # every table must match its fingerprint and this Census release
            try:
                _, provenance = census_markers.load_marker_table(tmp / f"{t}.tsv.gz")
            except census_markers.CensusMarkerError as error:
                raise DownloadError(f"{t}: {error}") from error
            if provenance.get("census_version") != release:
                raise DownloadError(f"{t} was built from Census {provenance.get('census_version')}, not {release}.")
        if json.loads((tmp / census_markers.TISSUE_LIST).read_text()).get("census_version") != release:
            raise DownloadError(f"The release's {census_markers.TISSUE_LIST} is for another Census release.")
        for name in names:  # all checked: now replace
            shutil.move(str(tmp / name), str(target / name))
    return tables


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--repo", default=REPO, help=f"GitHub repository (default: {REPO})")
    args = parser.parse_args()
    release = CensusMarkerParams.release
    print(f"Census marker tables for Census {release}, from {args.repo} release census-{release}")
    try:
        tables = install(release, repo=args.repo)
    except DownloadError as error:
        sys.exit(f"Not installed: {error}")
    by_species = {}
    for t in tables:
        by_species.setdefault(t.split("_", 1)[0], []).append(t)
    counts = ", ".join(f"{len(v)} {k}" for k, v in sorted(by_species.items()))
    print(f"Installed {len(tables)} tables ({counts}) in {Path(census_markers.CENSUS_DIR) / release}")


if __name__ == "__main__":
    main()
