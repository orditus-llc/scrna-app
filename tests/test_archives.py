"""Matrix Market folders uploaded as one archive (input formats step B, 2026-11-29).

Every archive is built here from the demo's own counts (10x layouts v3 and v2, and a plain Matrix
Market file with two name files), so the answer is known: loading must give back exactly the same
cells, genes and values. The careful unpacking is tested with archives made to misbehave.
"""

from __future__ import annotations

import gzip
import shutil
import tarfile
import zipfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import io as sio
from scipy import sparse

from scrna_analysis import archives
from scrna_analysis import input_values as iv
from scrna_analysis.load_data import InputValidationError, SampleFile, load_dataset, load_samples


@pytest.fixture(scope="module")
def demo(raw_data_path) -> ad.AnnData:
    adata, _ = load_dataset(raw_data_path)
    adata = adata[:250].copy()
    return adata[:, np.asarray((adata.X > 0).sum(axis=0)).ravel() > 0].copy()


def _write(path: Path, text: str, gz: bool) -> None:
    if gz:
        with gzip.open(str(path) + ".gz", "wt") as f:
            f.write(text)
    else:
        path.write_text(text)


def write_10x(folder: Path, adata: ad.AnnData, v3: bool = True, extra_features: bool = False) -> Path:
    """Cell Ranger's layout: matrix (genes × cells), barcodes, features (v3, gzipped) or genes (v2)."""
    folder.mkdir(parents=True)
    matrix = sparse.csr_matrix(adata.X.T).astype(np.int64)
    ids, symbols = list(adata.var["gene_ids"]), list(adata.var_names)
    lines = [f"{i}\t{s}\tGene Expression" if v3 else f"{i}\t{s}" for i, s in zip(ids, symbols)]
    if extra_features:  # antibody capture rows, which the app leaves out
        matrix = sparse.vstack([matrix, sparse.csr_matrix(np.ones((2, adata.n_obs), dtype=np.int64))]).tocsr()
        lines += ["CD3_TotalSeqB\tCD3\tAntibody Capture", "CD4_TotalSeqB\tCD4\tAntibody Capture"]
    sio.mmwrite(str(folder / "matrix.mtx"), matrix)
    if v3:
        with open(folder / "matrix.mtx", "rb") as src, gzip.open(folder / "matrix.mtx.gz", "wb") as dst:
            shutil.copyfileobj(src, dst)
        (folder / "matrix.mtx").unlink()
    _write(folder / ("features.tsv" if v3 else "genes.tsv"), "\n".join(lines) + "\n", v3)
    _write(folder / "barcodes.tsv", "\n".join(adata.obs_names) + "\n", v3)
    return folder


def zip_folder(root: Path, out: Path) -> Path:
    with zipfile.ZipFile(out, "w") as z:
        for p in sorted(root.rglob("*")):
            if p.is_file():
                z.write(p, p.relative_to(root))
    return out


def tar_folder(root: Path, out: Path, mode: str = "w:gz") -> Path:
    with tarfile.open(out, mode) as t:
        for p in sorted(root.iterdir()):
            t.add(p, arcname=p.name)
    return out


def _same(loaded: ad.AnnData, demo: ad.AnnData) -> None:
    assert list(loaded.obs_names) == list(demo.obs_names)
    assert list(loaded.var_names) == list(demo.var_names)
    assert (sparse.csr_matrix(loaded.X) != demo.X).nnz == 0


def test_10x_v3_nested_in_a_zip(demo, tmp_path):
    root = tmp_path / "upload"
    write_10x(root / "outs" / "filtered_feature_bc_matrix", demo, extra_features=True)
    loaded, summary = load_dataset(zip_folder(root, tmp_path / "sample.zip"))
    _same(loaded, demo)  # the antibody rows are left out (gene expression only)
    assert list(loaded.var["gene_ids"]) == list(demo.var["gene_ids"])
    assert summary.file_format == "Archive (.zip) · 10x Genomics folder, in outs/filtered_feature_bc_matrix"
    assert summary.table is None
    assert summary.values.source("X").kind == iv.RAW_COUNTS


def test_10x_v2_in_a_tar_gz(demo, tmp_path):
    root = tmp_path / "upload"
    write_10x(root / "hg19", demo, v3=False)
    loaded, summary = load_dataset(tar_folder(root, tmp_path / "sample.tar.gz"))
    _same(loaded, demo)
    assert summary.file_format == "Archive (.tar.gz) · 10x Genomics folder, in hg19"


@pytest.mark.parametrize("cells_in_rows", [True, False])
def test_plain_matrix_market(demo, tmp_path, cells_in_rows):
    root = tmp_path / "upload"
    root.mkdir()
    sio.mmwrite(str(root / "counts.mm"), sparse.csr_matrix(demo.X if cells_in_rows else demo.X.T).astype(np.int64))
    (root / "cells.txt").write_text("\n".join(demo.obs_names) + "\n")
    (root / "genes.txt").write_text("\n".join(demo.var_names) + "\n")
    loaded, summary = load_dataset(tar_folder(root, tmp_path / "plain.tgz"))
    _same(loaded, demo)
    assert summary.table.detected == ("columns" if cells_in_rows else "rows")


def test_plain_matrix_market_unclear_layout(tmp_path):
    root = tmp_path / "upload"
    root.mkdir()
    sio.mmwrite(str(root / "m.mtx"), sparse.csr_matrix(np.arange(12).reshape(3, 4) % 3))
    (root / "a.txt").write_text("a1\na2\na3\n")
    (root / "b.txt").write_text("b1\nb2\nb3\nb4\n")
    path = zip_folder(root, tmp_path / "plain.zip")
    loaded, summary = load_dataset(path)
    assert summary.table.detected is None and list(loaded.obs_names) == ["b1", "b2", "b3", "b4"]
    loaded, _ = load_dataset(path, genes_in="columns")
    assert list(loaded.obs_names) == ["a1", "a2", "a3"]


def test_several_samples_as_archives(demo, tmp_path):
    paths = []
    for name, part in (("a", demo[:120]), ("b", demo[120:])):
        root = tmp_path / name
        write_10x(root / "filtered_feature_bc_matrix", part.copy())
        paths.append(zip_folder(root, tmp_path / f"{name}.zip"))
    combined, summary = load_samples([SampleFile(str(paths[0]), "A"), SampleFile(str(paths[1]), "B")])
    assert combined.n_obs == demo.n_obs and len(summary.samples) == 2


# --- Careful unpacking -----------------------------------------------------------------------------

def test_entry_outside_the_folder_is_refused(tmp_path):
    path = tmp_path / "evil.zip"
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("../evil.txt", "x")
    with pytest.raises(InputValidationError, match="points outside its folder"):
        load_dataset(path)
    assert not (tmp_path / "evil.txt").exists()


def test_links_are_refused(tmp_path):
    path = tmp_path / "link.tar"
    with tarfile.open(path, "w") as t:
        info = tarfile.TarInfo("matrix.mtx")
        info.type = tarfile.SYMTYPE
        info.linkname = "/etc/passwd"
        t.addfile(info)
    with pytest.raises(InputValidationError, match="link"):
        load_dataset(path)


def test_size_and_file_limits(demo, tmp_path, monkeypatch):
    root = tmp_path / "upload"
    write_10x(root / "m", demo)
    path = zip_folder(root, tmp_path / "s.zip")
    monkeypatch.setattr(archives, "MAX_FILES", 2)
    with pytest.raises(InputValidationError, match="at most 2 are unpacked"):
        load_dataset(path)
    monkeypatch.setattr(archives, "MAX_FILES", 1000)
    monkeypatch.setattr(archives, "MAX_UNPACKED_BYTES", 100)
    with pytest.raises(InputValidationError, match="is allowed"):
        load_dataset(path)


def test_unpacked_files_are_deleted(demo, tmp_path, monkeypatch):
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    monkeypatch.setattr(archives.tempfile, "tempdir", str(scratch))
    root = tmp_path / "upload"
    write_10x(root / "m", demo)
    load_dataset(zip_folder(root, tmp_path / "s.zip"))
    assert list(scratch.iterdir()) == []


@pytest.mark.parametrize("files,message", [
    ({"readme.txt": "hello"}, "has no Matrix Market file"),
    ({"a/matrix.mtx": "x", "b/matrix.mtx": "x"}, "holds 2 matrices"),
])
def test_archives_without_one_matrix(tmp_path, files, message):
    path = tmp_path / "x.zip"
    with zipfile.ZipFile(path, "w") as z:
        for name, text in files.items():
            z.writestr(name, text)
    with pytest.raises(InputValidationError, match=message):
        load_dataset(path)


def test_damaged_archive_and_loose_matrix(tmp_path):
    bad = tmp_path / "broken.zip"
    bad.write_bytes(b"not a zip")
    with pytest.raises(InputValidationError, match="couldn't be unpacked"):
        load_dataset(bad)
    loose = tmp_path / "matrix.mtx.gz"
    loose.write_bytes(b"x")
    with pytest.raises(InputValidationError, match="Upload the whole folder"):
        load_dataset(loose)
