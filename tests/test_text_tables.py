"""Text tables (.csv / .tsv / .txt, optionally .gz) and the refusal of reads and annotations (input
formats step A, 2026-11-29). Every table is made here from the demo's own counts, so the answer is
known: loading it must give back exactly the same cells, genes and values."""

from __future__ import annotations

import gzip

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from scrna_analysis import input_values as iv
from scrna_analysis import text_tables as tt
from scrna_analysis.load_data import InputValidationError, load_dataset, load_samples, SampleFile
from scrna_analysis.pipeline import AnalysisRun, PipelineError


@pytest.fixture(scope="module")
def demo(raw_data_path) -> ad.AnnData:
    """300 demo cells and the genes detected in them (raw counts)."""
    adata, _ = load_dataset(raw_data_path)
    adata = adata[:300].copy()
    return adata[:, np.asarray((adata.X > 0).sum(axis=0)).ravel() > 0].copy()


def _frame(adata, genes_in="rows") -> pd.DataFrame:
    x = pd.DataFrame(adata.X.toarray().astype(int), index=adata.obs_names, columns=adata.var_names)
    return x.T if genes_in == "rows" else x


def _same(loaded, demo):
    assert list(loaded.obs_names) == list(demo.obs_names)
    assert list(loaded.var_names) == list(demo.var_names)
    assert (loaded.X != demo.X).nnz == 0


@pytest.mark.parametrize("name,sep,genes_in", [
    ("counts.csv", ",", "rows"), ("counts.csv", ",", "columns"), ("counts.tsv", "\t", "rows"),
    ("counts.txt", "\t", "rows"), ("counts.txt", " ", "columns")])
def test_tables_load_back_exactly(demo, tmp_path, name, sep, genes_in):
    path = tmp_path / name
    _frame(demo, genes_in).to_csv(path, sep=sep)
    loaded, summary = load_dataset(path)
    _same(loaded, demo)
    assert summary.table.detected == genes_in and summary.table.genes_in == genes_in
    assert "barcodes" in summary.table.reason
    assert summary.values.source("X").kind == iv.RAW_COUNTS


def test_gzip_and_written_as_decimals(demo, tmp_path):
    path = tmp_path / "counts.csv.gz"
    with gzip.open(path, "wt") as f:
        _frame(demo).astype(float).to_csv(f, float_format="%.1f")  # "3.0": still whole numbers
    loaded, summary = load_dataset(path)
    _same(loaded, demo)
    assert summary.file_format == "Text table (.csv.gz)" and summary.values.source("X").kind == iv.RAW_COUNTS


def test_text_columns_become_annotations(demo, tmp_path):
    frame = _frame(demo)
    frame.insert(0, "symbol", [g.lower() for g in frame.index])
    path = tmp_path / "with_symbols.csv"
    frame.to_csv(path)
    loaded, summary = load_dataset(path)
    _same(loaded, demo)
    assert summary.table.annotation_columns == ("symbol",)
    assert list(loaded.var["symbol"]) == [g.lower() for g in demo.var_names]


def test_layout_unclear_without_clues(tmp_path):
    frame = pd.DataFrame([[1, 0, 2], [0, 3, 1]], index=["a", "b"], columns=["x", "y", "z"])
    path = tmp_path / "plain.csv"
    frame.to_csv(path)
    loaded, summary = load_dataset(path)
    assert summary.table.detected is None and summary.table.genes_in == tt.GENES_IN_ROWS
    assert list(loaded.obs_names) == ["x", "y", "z"]  # read with genes in rows until the user says
    loaded, _ = load_dataset(path, genes_in=tt.GENES_IN_COLUMNS)
    assert list(loaded.obs_names) == ["a", "b"]


def test_gene_ids_and_mito_genes_show_the_layout():
    assert tt.guess_genes_in(pd.Index(["ENSG00000141510", "ENSG00000012048"]), pd.Index(["c1", "c2"]))[0] == "rows"
    assert tt.guess_genes_in(pd.Index(["c1", "c2"]), pd.Index(["CD3D", "MT-CO1"]))[0] == "columns"


@pytest.mark.parametrize("content,message", [
    ("gene,c1\nA,1\nB,x\nC,2\n", "isn't a number in row 'B'"),
    ("gene,c1\nA,1\nB,\n", "NaN"),
    ("gene\nA\nB\n", "only one column"),
    ("gene,c1\nA,a\nB,b\n", "no columns of numbers"),
    ("gene,c1\n", "no rows of values"),
])
def test_table_refusals(tmp_path, content, message):
    path = tmp_path / "bad.csv"
    path.write_text(content)
    with pytest.raises(InputValidationError, match=message):
        load_dataset(path)


@pytest.mark.parametrize("name,what", [
    ("reads.fastq.gz", "raw sequencing reads"), ("reads.fq", "raw sequencing reads"),
    ("aligned.bam", "aligned sequencing reads"), ("aligned.sam", "aligned sequencing reads"),
    ("genes.gtf", "gene annotation"), ("genes.gff3.gz", "gene annotation"),
])
def test_reads_and_annotations_are_explained(tmp_path, name, what):
    path = tmp_path / name
    path.write_bytes(b"not used")
    with pytest.raises(InputValidationError, match=what):
        load_dataset(path)


def test_unsupported_and_compressed_h5ad(tmp_path):
    for name in ("data.xlsx", "data.h5ad.gz"):
        path = tmp_path / name
        path.write_bytes(b"x")
        with pytest.raises(InputValidationError, match="isn't a supported format"):
            load_dataset(path)


def test_normalized_table_is_recognized(demo, tmp_path):
    frame = _frame(demo).astype(float)
    frame = np.log1p(frame / frame.sum(axis=0) * 1e4)  # per cell (columns): log-normalized
    path = tmp_path / "lognorm.csv"
    frame.to_csv(path)
    _, summary = load_dataset(path)
    assert summary.values.source("X").kind == iv.LOG_NORMALIZED


def test_confirming_the_layout_rereads_the_table(tmp_path):
    rng = np.random.default_rng(0)
    frame = pd.DataFrame(rng.poisson(2, size=(30, 12)), index=[f"g{i}" for i in range(30)],
                         columns=[f"cell{i}" for i in range(12)])
    path = tmp_path / "plain.csv"
    frame.to_csv(path)
    run = AnalysisRun(path, require_metadata=True)
    run.load()
    with pytest.raises(PipelineError, match="rows or the columns"):
        run.confirm_metadata("other", values="raw")
    run.confirm_metadata("other", values="raw", genes_in="columns")  # cells in the rows
    assert list(run.result("load").obs_names) == list(frame.index)
    assert run.record()["input"]["metadata"]["genes_in"] == "columns"
    assert [h["stage"] for h in run.history] == ["load", "load", "metadata"]
    run.confirm_metadata("other", values="raw", genes_in="rows")
    assert list(run.result("load").obs_names) == list(frame.columns)


def test_samples_from_tables(demo, tmp_path):
    a, b = demo[:150].copy(), demo[150:].copy()
    paths = []
    for name, part, layout in (("a.csv", a, "rows"), ("b.tsv", b, "columns")):
        path = tmp_path / name
        _frame(part, layout).to_csv(path, sep="," if name.endswith("csv") else "\t")
        paths.append(path)
    combined, summary = load_samples([SampleFile(str(paths[0]), "A"), SampleFile(str(paths[1]), "B")])
    assert combined.n_obs == demo.n_obs and summary.table is None
    # Each table is read the way its own names show (asked per file only when they don't).
    assert {k: t.detected for k, t in summary.tables_by_sample.items()} == {"A": "rows", "B": "columns"}
