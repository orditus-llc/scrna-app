"""scripts/download_census_tables.py: installs the published Census marker tables from a GitHub release.
Tested against a fake GitHub (no internet): every table is checked before anything is replaced, and a
missing, unpublished or damaged release changes nothing."""

import gzip
import hashlib
import importlib.util
import io
import json
import urllib.error
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "download_census_tables.py"
spec = importlib.util.spec_from_file_location("download_census_tables", SCRIPT)
dl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dl)

RELEASE = "2000-01-01"  # a made-up Census release, so nothing here depends on the real one


def table_files(name: str, release: str = RELEASE) -> dict[str, bytes]:
    """A tiny marker table and its provenance file, as the build script writes them."""
    tsv = "cell_type\tontology_id\trank\tgene\ncell A\tCL:0000001\t1\tGENE1\ncell B\tCL:0000002\t1\tGENE2\n"
    table = gzip.compress(tsv.encode(), mtime=0)
    provenance = {"census_version": release, "table_file": f"{name}.tsv.gz",
                  "table_sha256": hashlib.sha256(table).hexdigest(), "n_cell_types": 2}
    return {f"{name}.tsv.gz": table, f"{name}.json": json.dumps(provenance).encode()}


def fake_github(files: dict[str, bytes], status: int | None = None, draft: bool = False):
    """A stand-in for `fetch`: the release API answer, then each file's bytes."""
    def get(url: str) -> bytes:
        if url.startswith("https://api.github.com/"):
            if status:
                raise urllib.error.HTTPError(url, status, "Not Found", {}, io.BytesIO())
            assets = [{"name": n, "browser_download_url": f"fake://{n}"} for n in files]
            return json.dumps({"draft": draft, "assets": assets}).encode()
        return files[url.removeprefix("fake://")]
    return get


def release_files(release: str = RELEASE) -> dict[str, bytes]:
    tissues = json.dumps({"census_version": release, "tissues": {"human": [], "mouse": []}}).encode()
    return {"tissues.json": tissues, **table_files("human_blood", release), **table_files("mouse_brain", release)}


def test_installs_every_table_and_keeps_other_files(tmp_path):
    (tmp_path / RELEASE).mkdir()
    (tmp_path / RELEASE / "human_liver.tsv.gz").write_bytes(b"built here")  # not in the release
    tables = dl.install(RELEASE, tmp_path, get=fake_github(release_files()))
    assert tables == ["human_blood", "mouse_brain"]
    folder = tmp_path / RELEASE
    assert {p.name for p in folder.iterdir()} == {"tissues.json", "human_liver.tsv.gz", "human_blood.tsv.gz",
                                                  "human_blood.json", "mouse_brain.tsv.gz", "mouse_brain.json"}
    assert (folder / "human_liver.tsv.gz").read_bytes() == b"built here"
    assert not list(tmp_path.glob(".download-*"))  # the temporary folder is removed


def test_a_damaged_table_changes_nothing(tmp_path):
    files = release_files()
    files["mouse_brain.tsv.gz"] = gzip.compress(b"cell_type\tontology_id\trank\tgene\n", mtime=0)
    (tmp_path / RELEASE).mkdir()
    (tmp_path / RELEASE / "human_blood.tsv.gz").write_bytes(b"old copy")
    with pytest.raises(dl.DownloadError, match="mouse_brain.*fingerprint"):
        dl.install(RELEASE, tmp_path, get=fake_github(files))
    assert (tmp_path / RELEASE / "human_blood.tsv.gz").read_bytes() == b"old copy"  # not half-replaced
    assert {p.name for p in (tmp_path / RELEASE).iterdir()} == {"human_blood.tsv.gz"}
    assert not list(tmp_path.glob(".download-*"))


def test_an_unpublished_release_is_refused(tmp_path):
    with pytest.raises(dl.DownloadError, match="no published release 'census-2000-01-01'"):
        dl.install(RELEASE, tmp_path, get=fake_github({}, status=404))  # GitHub hides drafts: 404
    with pytest.raises(dl.DownloadError, match="still a draft"):
        dl.install(RELEASE, tmp_path, get=fake_github(release_files(), draft=True))
    assert not (tmp_path / RELEASE).exists() or not any((tmp_path / RELEASE).iterdir())


def test_tables_from_another_census_release_are_refused(tmp_path):
    files = {**release_files(), **table_files("mouse_brain", release="1999-01-01")}
    with pytest.raises(dl.DownloadError, match="mouse_brain was built from Census 1999-01-01"):
        dl.install(RELEASE, tmp_path, get=fake_github(files))


def test_a_release_without_its_tissue_list_or_provenance_is_refused(tmp_path):
    files = release_files()
    del files["tissues.json"]
    with pytest.raises(dl.DownloadError, match="tissues.json"):
        dl.install(RELEASE, tmp_path, get=fake_github(files))
    files = release_files()
    del files["human_blood.json"]
    with pytest.raises(dl.DownloadError, match="no provenance file.*human_blood"):
        dl.install(RELEASE, tmp_path, get=fake_github(files))
