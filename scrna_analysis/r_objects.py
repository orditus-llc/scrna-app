"""Read Seurat and SingleCellExperiment objects saved from R (.rds, .rda / .RData), without R.

The file is parsed with rds2py's low-level reader (`parse_rds` / `parse_rda`), which returns R's own
structure (S4 slots, lists, vectors); the matrices and names are taken from it here:

- Seurat (v5 `Assay5` or v3/v4 `Assay`): the RNA assay (else the active one). Its counts become the
  main matrix and its normalized data a layer, so "What's in the file?" offers both. v5 layers split
  by sample (counts.a, counts.b, …) are joined back. An object with only normalized data gives those.
  `meta.data` becomes the cell table.
- SingleCellExperiment / SummarizedExperiment: every assay (counts, logcounts, …); `colData` becomes
  the cell table.

Matrices must be stored in the file (sparse dgCMatrix or a plain R matrix). Matrices kept on disk
elsewhere (BPCells, HDF5Array, DelayedArray) can't be read and are explained. An .RData file must hold
exactly one single-cell object. Seurat renames genes with "_" to "-" when it creates an object; the
names are read as stored.
"""

from __future__ import annotations

import contextlib
import io
from dataclasses import dataclass, field

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

R_ENDINGS = (".rds", ".rda", ".rdata")
SINGLE_CELL_CLASSES = ("Seurat", "SingleCellExperiment", "SummarizedExperiment", "RangedSummarizedExperiment")
MAIN_LAYERS = ("counts", "data", "logcounts")  # the first one present is the main matrix


class RObjectError(ValueError):
    """The R file can't be read as single-cell data. The message says why."""


@dataclass(frozen=True)
class ReadInfo:
    detail: str  # e.g. "Seurat object, assay RNA (Seurat v5)"
    notes: tuple[str, ...] = field(default_factory=tuple)


def _parsers():
    """rds2py's readers. Importing it prints notes about optional packages the app doesn't use."""
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        from rds2py import parse_rda, parse_rds
    return parse_rds, parse_rda


# --- R structure helpers ---------------------------------------------------------------------------

def _attr(x, name):
    return (x.get("attributes") or {}).get(name) if isinstance(x, dict) else None


def _vec(x):
    return None if x is None else x.get("data")


def _strings(x) -> list[str] | None:
    data = _vec(x)
    return None if data is None or len(data) == 0 else [str(v) for v in data]


def _named(x) -> dict:
    """An R list -> {name: element}."""
    return dict(zip(_strings(_attr(x, "names")) or [], _vec(x) or []))


def _slots(x) -> dict:
    return x.get("attributes") or {}


def _class(x) -> str:
    if not isinstance(x, dict):
        return type(x).__name__
    if x.get("class_name") and x.get("type") == "S4":
        return x["class_name"]
    return (_strings(_attr(x, "class")) or [x.get("class_name") or x.get("type") or "unknown"])[0]


def _matrix(x, what: str) -> tuple[sparse.csc_matrix, list[str] | None, list[str] | None]:
    """An R matrix (rows × columns) with its row and column names."""
    cls = _class(x)
    if cls == "dgCMatrix":
        s = _slots(x)
        n_rows, n_cols = (int(v) for v in _vec(s["Dim"]))
        m = sparse.csc_matrix((np.asarray(_vec(s["x"]), dtype=np.float32), np.asarray(_vec(s["i"])),
                               np.asarray(_vec(s["p"]))), shape=(n_rows, n_cols))
        dimnames = _vec(s.get("Dimnames")) or [None, None]
    elif _attr(x, "dim") is not None and x.get("type") in ("integer", "double"):
        n_rows, n_cols = (int(v) for v in _vec(_attr(x, "dim")))
        m = sparse.csc_matrix(np.asarray(_vec(x), dtype=np.float32).reshape(n_cols, n_rows).T)
        dimnames = _vec(_attr(x, "dimnames")) or [None, None]
    else:
        raise RObjectError(f"The {what} is stored as an R '{cls}' object (for example kept on disk outside the file), "
                           "which can't be read. In R, convert it with as(x, \"dgCMatrix\") and save the object again.")
    names = [_strings(d) if isinstance(d, dict) else None for d in dimnames]
    return m, names[0], names[1]


def _table(x, n_rows: int) -> pd.DataFrame:
    """An R data.frame / DataFrame's columns (factors decoded); columns of another length are skipped."""
    columns = _named(x) if _class(x) == "data.frame" else _named(_slots(x).get("listData") or {})
    out = {}
    for name, column in columns.items():
        data = _vec(column)
        if data is None or len(data) != n_rows:
            continue
        levels = _strings(_attr(column, "levels"))
        out[name] = [levels[int(c) - 1] if c is not None and int(c) > 0 else None for c in data] if levels else list(data)
    return pd.DataFrame(out)


# --- Seurat ---------------------------------------------------------------------------------------

def _logmap(x) -> tuple[list[str], list[str], np.ndarray]:
    """A Seurat v5 LogMap: names × layers, which names each layer has."""
    dimnames = _vec(_attr(x, "dimnames"))
    names, layers = _strings(dimnames[0]) or [], _strings(dimnames[1]) or []
    mask = np.asarray(_vec(x), dtype=bool).reshape(len(layers), len(names)).T
    return names, layers, mask


def _assay5_layers(slots: dict) -> tuple[dict[str, sparse.csc_matrix], list[str], list[str], list[str]]:
    """A v5 assay's layers (split layers joined), its genes and cells, and notes."""
    genes_all, gene_layers, gene_mask = _logmap(slots["features"])
    cells_all, cell_layers, cell_mask = _logmap(slots["cells"])
    parts: dict[str, list[tuple[sparse.csc_matrix, list[str], list[str]]]] = {}
    for name, x in _named(slots["layers"]).items():
        m, _, _ = _matrix(x, f"layer '{name}'")
        genes = [g for g, keep in zip(genes_all, gene_mask[:, gene_layers.index(name)]) if keep]
        cells = [c for c, keep in zip(cells_all, cell_mask[:, cell_layers.index(name)]) if keep]
        parts.setdefault(name.split(".")[0], []).append((m, genes, cells))  # counts.a -> counts

    layers, layer_genes, layer_cells = {}, {}, {}
    for base, pieces in parts.items():
        if len(pieces) == 1:
            layers[base], layer_genes[base], layer_cells[base] = pieces[0]
            continue
        genes = [g for g in genes_all if any(g in set(p[1]) for p in pieces)]  # joined: genes in any piece
        index = {g: i for i, g in enumerate(genes)}
        blocks, cells = [], []
        for m, piece_genes, piece_cells in pieces:
            rows = np.array([index[g] for g in piece_genes])
            coo = m.tocoo()
            blocks.append(sparse.csc_matrix((coo.data, (rows[coo.row], coo.col)), shape=(len(genes), m.shape[1])))
            cells += piece_cells
        layers[base], layer_genes[base], layer_cells[base] = sparse.hstack(blocks).tocsc(), genes, cells

    main = next((b for b in MAIN_LAYERS if b in layers), next(iter(layers)))
    notes = []
    if any(len(p) > 1 for p in parts.values()):
        notes.append("The layers were split by sample in the Seurat object; they were joined back into one matrix.")
    for base in list(layers):
        if base != main and (layer_genes[base] != layer_genes[main] or set(layer_cells[base]) != set(layer_cells[main])):
            notes.append(f"Layer '{base}' covers different genes or cells than '{main}', so it was left out.")
            del layers[base]
    for base in layers:  # every layer in the main layer's cell order
        if layer_cells[base] != layer_cells[main]:
            position = {c: i for i, c in enumerate(layer_cells[base])}
            layers[base] = layers[base][:, [position[c] for c in layer_cells[main]]]
    return {main: layers.pop(main), **layers}, layer_genes[main], layer_cells[main], notes


def _from_seurat(obj) -> tuple[ad.AnnData, ReadInfo]:
    s = _slots(obj)
    assays = _named(s["assays"])
    active = (_strings(s.get("active.assay")) or [None])[0]
    name = "RNA" if "RNA" in assays else active if active in assays else next(iter(assays))
    assay = assays[name]
    slots = _slots(assay)
    notes = [f"Only the {name} assay was read; left out: {', '.join(a for a in assays if a != name)}."] \
        if len(assays) > 1 else []
    if _class(assay) == "Assay5":
        layers, genes, cells, more = _assay5_layers(slots)
        notes += more
        version = "Seurat v5"
    else:
        layers, genes, cells = {}, None, None
        for slot in ("counts", "data"):
            if slot in slots:
                m, g, c = _matrix(slots[slot], f"'{slot}' matrix")
                if m.shape[0] and m.shape[1] and (genes is None or (g == genes and c == cells)):
                    layers[slot], genes, cells = m, g, c
        version = "Seurat v3/v4"
    if not layers or genes is None or cells is None:
        raise RObjectError(f"The Seurat object's {name} assay has no counts or data matrix with gene and cell names.")
    meta = _table(s["meta.data"], len(cells))
    meta_cells = _strings(_attr(s["meta.data"], "row.names"))
    if meta_cells and set(meta_cells) == set(cells):
        meta.index = meta_cells
        meta = meta.loc[cells]
    else:
        meta = pd.DataFrame(index=cells)
    return _anndata(layers, genes, cells, meta), ReadInfo(f"Seurat object, assay {name} ({version})", tuple(notes))


# --- SingleCellExperiment / SummarizedExperiment -------------------------------------------------------

def _from_sce(obj) -> tuple[ad.AnnData, ReadInfo]:
    s = _slots(obj)
    assays = _named(_slots(_slots(s["assays"])["data"])["listData"])
    if not assays:
        raise RObjectError("The SingleCellExperiment object has no assays (matrices).")
    col_data = s.get("colData")
    cells_from_coldata = _strings(_slots(col_data).get("rownames")) if col_data else None
    genes_from_names = _strings(s.get("NAMES"))
    layers, genes, cells = {}, None, None
    for name, x in assays.items():
        m, g, c = _matrix(x, f"assay '{name}'")
        layers[name] = m
        genes, cells = genes or g, cells or c
    genes = genes or genes_from_names
    cells = cells or cells_from_coldata
    if genes is None or cells is None:
        raise RObjectError("The SingleCellExperiment object has no gene or cell names.")
    main = next((b for b in MAIN_LAYERS if b in layers), next(iter(layers)))
    meta = _table(col_data, len(cells)) if col_data else pd.DataFrame()
    meta.index = cells
    return (_anndata({main: layers.pop(main), **layers}, genes, cells, meta),
            ReadInfo(f"{_class(obj)}, assays {', '.join([main, *layers])}"))


def _anndata(layers: dict, genes: list[str], cells: list[str], meta: pd.DataFrame) -> ad.AnnData:
    """Cells × genes: the first layer is the main matrix, the rest are layers (R stores genes × cells)."""
    names = list(layers)
    out = ad.AnnData(X=layers[names[0]].T.tocsr(), obs=meta, var=pd.DataFrame(index=pd.Index(genes)))
    out.obs_names = pd.Index(cells)
    for name in names[1:]:
        out.layers[name] = layers[name].T.tocsr()
    return out


def read_r_file(path, file_name: str) -> tuple[ad.AnnData, ReadInfo]:
    """Read the single-cell object in an .rds or .rda / .RData file. Raises `RObjectError`."""
    parse_rds, parse_rda = _parsers()
    is_rds = file_name.lower().endswith(".rds")
    try:
        objects = {"": parse_rds(str(path))} if is_rds else dict(parse_rda(str(path)))
    except Exception as error:
        raise RObjectError(f"'{file_name}' couldn't be read as an R file: {error}") from error
    found = {name: obj for name, obj in objects.items() if _class(obj) in SINGLE_CELL_CLASSES}
    if not found:
        kinds = ", ".join(sorted({_class(o) for o in objects.values()})) or "nothing"
        raise RObjectError(f"'{file_name}' holds {kinds}, not a Seurat or SingleCellExperiment object.")
    if len(found) > 1:
        raise RObjectError(f"'{file_name}' holds {len(found)} single-cell objects ({', '.join(found)}). Save the one to "
                           "analyze on its own in R, e.g. saveRDS(obj, \"obj.rds\"), and upload that.")
    name, obj = next(iter(found.items()))
    try:
        adata, info = _from_seurat(obj) if _class(obj) == "Seurat" else _from_sce(obj)
    except RObjectError:
        raise
    except (KeyError, IndexError, TypeError, ValueError) as error:
        raise RObjectError(f"The {_class(obj)} object in '{file_name}' couldn't be read: {error}") from error
    if name:
        info = ReadInfo(f"{info.detail}, object '{name}'", info.notes)
    return adata, info
