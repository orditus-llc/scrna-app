"""Recognize what kind of values a loaded file holds, and where in the file they are.

Users may upload raw counts (what the app's full workflow needs) or values that were already
processed. Before anything runs, the app looks at every matrix in the file (the main matrix,
each layer, and the "raw" part) and classifies its values. The user then confirms which values
to analyze; nothing is chosen or converted silently.

Kinds of values (from the numbers themselves, not from names or labels in the file):

- ``raw_counts``: whole numbers, none negative.
- ``log_counts``: raw counts with only the log applied (log(1 + count)); undoing the log gives
  whole numbers again, so the raw counts can be restored exactly.
- ``normalized``: every cell adds up to the same total (e.g. 10,000), not logged.
- ``log_normalized``: undoing the log (exp(x) - 1) makes every cell add up to the same total.
- ``unclear``: no negatives, but none of the above (e.g. normalized before genes were removed,
  so cell totals now differ); whether it is logged can't be told from the numbers.
- ``scaled``: has negative values (scaled, z-scored or batch-corrected). Not analyzable.

The checks are generic: no dataset-specific values or names.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import anndata as ad
import numpy as np
from scipy import sparse

RAW_COUNTS = "raw_counts"
LOG_COUNTS = "log_counts"
NORMALIZED = "normalized"
LOG_NORMALIZED = "log_normalized"
UNCLEAR = "unclear"
SCALED = "scaled"
KINDS = (RAW_COUNTS, LOG_COUNTS, NORMALIZED, LOG_NORMALIZED, UNCLEAR, SCALED)

# Short descriptions for the page (sentence case, no code names).
KIND_TEXT = {
    RAW_COUNTS: "Raw counts",
    LOG_COUNTS: "Raw counts, log-transformed",
    NORMALIZED: "Normalized values (not log-transformed)",
    LOG_NORMALIZED: "Log-normalized values",
    UNCLEAR: "Normalized values (log state unclear)",
    SCALED: "Scaled values",
}

# Where a matrix sits in the file: "X" (main matrix), "raw" (the file's raw part), "layer:<name>".
MAIN = "X"
RAW_PART = "raw"
LAYER_PREFIX = "layer:"

# Tolerances (the app's own rules). Files store values as 32-bit floats, which carry about 7
# significant digits, so exact equality can't be expected after a log or a normalization.
SAME_TOTAL_RTOL = 1e-3  # cell totals count as "the same" within 0.1% of their median
WHOLE_ABS_TOL = 1e-3  # a value counts as a whole number within 0.001 ...
WHOLE_RTOL = 1e-5  # ... plus 0.001% of its size (undoing a log magnifies rounding in large counts)


@dataclass(frozen=True)
class ValueSource:
    """One matrix in a file and what its values look like."""

    where: str  # MAIN, RAW_PART or LAYER_PREFIX + name
    kind: str  # one of KINDS
    n_cells: int
    n_genes: int
    target_total: float | None = None  # per-cell total for normalized / log-normalized values
    max_value: float = 0.0

    @property
    def label(self) -> str:
        """Where the matrix is, in words."""
        if self.where == MAIN:
            return "Main matrix"
        if self.where == RAW_PART:
            return 'The file\'s "raw" part'
        return f'Layer "{self.where[len(LAYER_PREFIX):]}"'

    @property
    def usable(self) -> bool:
        """False for scaled values, which the app refuses."""
        return self.kind != SCALED

    @property
    def gives_raw_counts(self) -> bool:
        """True if raw counts can be taken from this matrix (as they are, or by undoing the log)."""
        return self.kind in (RAW_COUNTS, LOG_COUNTS)


@dataclass(frozen=True)
class FileValues:
    """Every matrix found in a file, and the one the app suggests analyzing."""

    sources: tuple[ValueSource, ...]
    suggested: str | None  # `where` of the suggested source; None if nothing is usable
    notes: tuple[str, ...] = field(default_factory=tuple)

    def source(self, where: str) -> ValueSource:
        for s in self.sources:
            if s.where == where:
                return s
        raise KeyError(f"No matrix '{where}' in this file.")


class ValuesError(ValueError):
    """The chosen values can't be used. The message says why."""


def stored_values(matrix) -> np.ndarray:
    """The stored values of a dense or sparse matrix, as a flat array (implicit zeros left out)."""
    if sparse.issparse(matrix):
        return np.asarray(matrix.data)
    return np.asarray(matrix).ravel()


def _is_whole(values: np.ndarray) -> bool:
    return bool(np.all(np.abs(values - np.round(values)) <= WHOLE_ABS_TOL + WHOLE_RTOL * np.abs(values)))


def _cell_totals(matrix, transform=None) -> np.ndarray:
    """Each cell's total, optionally after applying `transform` to the stored values."""
    if transform is not None:
        if sparse.issparse(matrix):
            matrix = matrix.copy()
            matrix.data = transform(matrix.data.astype(np.float64))
        else:
            matrix = transform(np.asarray(matrix, dtype=np.float64))
    return np.asarray(matrix.sum(axis=1), dtype=np.float64).ravel()


def _same_total(totals: np.ndarray) -> float | None:
    """The common total if every cell with any values has (nearly) the same total, else None."""
    totals = totals[totals > 0]
    if totals.size < 2:
        return None
    median = float(np.median(totals))
    if np.all(np.abs(totals - median) <= SAME_TOTAL_RTOL * median):
        return median
    return None


def classify(matrix) -> tuple[str, float | None]:
    """The kind of values in `matrix` (one of `KINDS`) and, for normalized kinds, the per-cell total.

    The matrix must already have passed the basic checks (no NaN, not all zero); see
    `load_data.check_matrix`.
    """
    values = stored_values(matrix)
    if (values < 0).any():
        return SCALED, None
    if _is_whole(values):
        return RAW_COUNTS, None
    target = _same_total(_cell_totals(matrix))
    if target is not None:
        return NORMALIZED, target
    restored = np.expm1(values[values != 0].astype(np.float64))
    if restored.size and _is_whole(restored) and np.round(restored).min() >= 1:
        return LOG_COUNTS, None
    target = _same_total(_cell_totals(matrix, np.expm1))
    if target is not None:
        return LOG_NORMALIZED, target
    return UNCLEAR, None


def _checkable(matrix) -> bool:
    """A matrix worth classifying: some non-zero values and no missing (NaN) values."""
    values = stored_values(matrix)
    return bool(values.size) and not np.isnan(values).any() and bool(values.any())


def _describe(where: str, matrix) -> ValueSource:
    kind, target = classify(matrix)
    values = stored_values(matrix)
    return ValueSource(where=where, kind=kind, n_cells=int(matrix.shape[0]), n_genes=int(matrix.shape[1]),
                       target_total=target, max_value=float(values.max()) if values.size else 0.0)


def find_values(adata: ad.AnnData) -> FileValues:
    """Classify every matrix in `adata`: the main matrix, each layer with the same shape, and the
    raw part (matrices with missing values or only zeros are left out). Suggests a matrix with the
    most genes (analyst's choice 2026-11-25: raw counts for only some genes lose too much): among
    those, raw counts first, then log-transformed raw counts, then the first one (main matrix,
    layers, raw part). Notes explain the suggestion."""
    candidates = [(MAIN, adata.X)]
    candidates += [(LAYER_PREFIX + str(name), layer) for name, layer in adata.layers.items()
                   if layer is not None and layer.shape == adata.shape]
    if adata.raw is not None:
        candidates.append((RAW_PART, adata.raw.X))
    sources = [_describe(where, m) for where, m in candidates if _checkable(m)]

    usable = [s for s in sources if s.usable]
    most_genes = max((s.n_genes for s in usable), default=0)
    full = [s for s in usable if s.n_genes == most_genes]
    # Raw counts if a matrix with all the genes holds them, then log-transformed raw counts, then the
    # first such matrix (main matrix, layers, raw part).
    chosen = (next((s for s in full if s.kind == RAW_COUNTS), None)
              or next((s for s in full if s.gives_raw_counts), None)
              or next(iter(full), None))
    suggested = chosen.where if chosen is not None else None

    notes = []
    main = next((s for s in sources if s.where == MAIN), None)
    if chosen is not None and chosen.where != MAIN:
        notes.append((f"The main matrix holds {KIND_TEXT[main.kind].lower()}. " if main else "")
                     + f"Suggested instead: {chosen.label} ({KIND_TEXT[chosen.kind].lower()}, {chosen.n_genes:,} genes).")
    fewer = [s for s in usable if s.gives_raw_counts and s.n_genes < most_genes]
    if chosen is not None and not chosen.gives_raw_counts and fewer:
        notes.append(f"{fewer[0].label} holds raw counts for only {fewer[0].n_genes:,} genes, so the values "
                     f"with all {most_genes:,} genes are suggested.")
    if chosen is None:
        notes.append("Every matrix in this file has negative values, so it holds scaled values. "
                     "Upload the normalized values or the raw counts instead." if sources else
                     "This file has no usable values (they are all zero or missing).")
    return FileValues(sources=tuple(sources), suggested=suggested, notes=tuple(notes))


# The user's answer to "What's in the file?" (Confirm your data).
RAW = "raw"
NORM = "normalized"
CHOICES = (RAW, NORM)


def logged_from_kind(kind: str) -> bool | None:
    """Whether values of this kind are log-transformed, when the numbers tell (else None)."""
    return {RAW_COUNTS: False, LOG_COUNTS: True, NORMALIZED: False, LOG_NORMALIZED: True}.get(kind)


def check_choice(found: FileValues, values: str, where: str | None = None,
                 logged: bool | None = None) -> dict:
    """The user's answer, checked against what is in the file. Returns {values, where, kind, logged,
    warning}; raises `ValuesError` with a plain-language message.

    `values` is RAW or NORM; `where` the matrix (default: the suggested one); `logged` whether
    normalized values are already log-transformed, needed only when the numbers can't tell.
    """
    if values not in CHOICES:
        raise ValuesError("Choose whether the file holds raw counts or normalized values.")
    where = where or found.suggested
    try:
        source = found.source(where)
    except KeyError:
        raise ValuesError(f"This file has no matrix called '{where}'.") from None
    if not source.usable:
        raise ValuesError(f"{source.label} holds scaled values (it has negative numbers), which can't be analyzed. "
                          "Choose another matrix, or upload the normalized values or the raw counts.")
    warning = None
    if values == RAW:
        if not source.gives_raw_counts:
            raise ValuesError(f"{source.label} holds {KIND_TEXT[source.kind].lower()}, not raw counts (its values "
                              "aren't whole numbers). Choose Normalized values, or another matrix.")
        logged = None
    else:
        known = logged_from_kind(source.kind)
        if known is not None:
            logged = known
        elif logged is None:
            raise ValuesError("Say whether these values are already log-transformed.")
        if source.gives_raw_counts:
            warning = (f"{source.label} looks like raw counts ({KIND_TEXT[source.kind].lower()}), "
                       "but you chose Normalized values.")
    return {"values": values, "where": source.where, "kind": source.kind, "logged": logged, "warning": warning}


def default_choice(found: FileValues) -> dict | None:
    """The suggested answer (used until the user confirms one), or None when nothing is usable or
    the numbers can't tell whether the suggested values are logged."""
    if found.suggested is None:
        return None
    source = found.source(found.suggested)
    values = RAW if source.gives_raw_counts else NORM
    if values == NORM and logged_from_kind(source.kind) is None:
        return None
    return check_choice(found, values, source.where)


def values_from(adata: ad.AnnData, where: str) -> ad.AnnData:
    """A new AnnData whose main matrix holds the values at `where` (cells and their obs kept).

    Log-transformed raw counts (``log_counts``) are restored to whole-number counts. The raw part
    can have more genes than the main matrix; its own genes are used. Scaled values are refused.
    The input isn't changed.
    """
    if where == MAIN:
        matrix, var = adata.X, adata.var
    elif where == RAW_PART:
        if adata.raw is None:
            raise ValuesError('This file has no "raw" part.')
        matrix, var = adata.raw.X, adata.raw.var
    elif where.startswith(LAYER_PREFIX) and where[len(LAYER_PREFIX):] in adata.layers:
        matrix, var = adata.layers[where[len(LAYER_PREFIX):]], adata.var
    else:
        raise ValuesError(f"This file has no matrix called '{where}'.")

    kind, _ = classify(matrix)
    if kind == SCALED:
        raise ValuesError("These values have negative numbers (scaled values), so they can't be analyzed. "
                          "Choose the normalized values or the raw counts.")
    matrix = matrix.copy()
    if kind == LOG_COUNTS:
        if sparse.issparse(matrix):
            matrix.data = np.round(np.expm1(matrix.data.astype(np.float64))).astype(np.float32)
        else:
            matrix = np.round(np.expm1(np.asarray(matrix, dtype=np.float64))).astype(np.float32)
    if where == MAIN:
        out = adata.copy()
        out.X = matrix
        if kind == LOG_COUNTS:
            out.uns.pop("log1p", None)  # the log was undone
        return out
    out = ad.AnnData(X=matrix, obs=adata.obs.copy(), var=var.copy())
    out.var_names_make_unique()  # as for the main matrix on loading
    return out
