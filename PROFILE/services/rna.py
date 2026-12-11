"""RNA expression -> normalized and binary profiles (spec 11, step 2).

A port of the RNA code of the original notebooks
(``Scripts/Profiles/Fumia_*_profiles.Rmd``, commit ``87db279``): each gene's
distribution is classified (``compute_criteria``), then normalized to [0, 1]
(``normalize_exp``) and binarized to 0/1/NA (``binarize_exp``) by the rule of its
category, optionally against a reference cohort. Genes are then mapped to model
nodes by :func:`~.profiles.build_profile`.

The original classifies every gene of the matrix. Here only the range of every
gene is computed (the threshold needs it); the other statistics only for the
genes of the model, which gives the same categories for them.
"""
from __future__ import annotations

import csv
from collections.abc import Collection
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import diptest
import numpy as np
import pandas as pd

from .model import LoadedModel
from .omics import _NA, _checked, _comment_lines, read_symbols
from .profiles import (
    MAX_COLUMNS,
    MAX_PATIENTS,
    GeneMapping,
    Profile,
    RawTable,
    build_profile,
)
from .rna_stats import Mixture, density_peak, fit_mixture, kurtosis, mad, quantile

Category = Literal["Discarded", "Bimodal", "ZeroInf", "Unimodal"]
Transform = Literal["none", "log2p1"]
Output = Literal["normalized", "binary"]
CATEGORIES: tuple[Category, ...] = ("Discarded", "Bimodal", "ZeroInf", "Unimodal")
NORMALIZED_KINDS = ("rates_basic", "init_cond", "rates_advanced")
BINARY_KINDS = ("init_cond", "mutants")
SUFFIXES: dict[Output, str] = {"normalized": "_norm", "binary": "_bin"}

THRESHOLD_DIVISOR = 10  # range threshold = median range of all genes / 10
MAX_DROPOUT = 0.95
BIMODAL_INDEX = 1.5
DIP_P_VALUE = 0.05
MAX_EXCESS_KURTOSIS = 1
CONFIDENT_UNCERTAINTY = 0.05
_ROWS_PER_CHUNK = 2000
MAX_EXPRESSION_BYTES = 2 * 1024**3  # whole-transcriptome matrices are large (METABRIC: ~700 MB)
_ID_COLUMNS = ("Hugo_Symbol", "Entrez_Gene_Id", "Cytoband")


@dataclass(frozen=True)
class Expression:
    """The wanted genes of one expression matrix, and what the whole matrix says."""

    values: pd.DataFrame  # samples x wanted genes, float, NaN for missing
    gene_count: int  # lines of the matrix with at least one value
    range_threshold: float
    repeated_genes: list[str]  # wanted genes on several lines: left out, as in the original


@dataclass(frozen=True)
class GeneCriteria:
    """``compute_criteria`` for one gene, on the reference's values."""

    gene: str
    category: Category
    reason: str | None  # why a gene is discarded
    values: int
    amplitude: float | None
    dropout_rate: float | None
    bimodality_index: float | None
    dip_p_value: float | None
    excess_kurtosis: float | None
    density_peak: float | None
    mixture: Mixture | None = field(default=None, repr=False)


@dataclass(frozen=True)
class RnaProfiles:
    profiles: dict[Output, Profile]
    criteria: list[GeneCriteria]
    transform: Transform
    patient_count: int
    reference_sample_count: int | None
    gene_count: int
    range_threshold: float
    genes_not_in_matrix: list[str]
    genes_not_in_reference: list[str]
    repeated_genes: list[str]
    warnings: list[str]


# ---------------------------------------------------------------------------
# Reading
# ---------------------------------------------------------------------------


def read_expression(
    path: str | Path,
    genes: Collection[str] | None,
    *,
    label: str,
    symbols: dict[str, str] | None = None,
    transform: Transform = "none",
) -> tuple[Expression, list[str]]:
    """Read a cBioPortal expression matrix (genes x samples); return ``(expression, warnings)``.

    Only ``genes`` are kept (all genes with ``None``); the range of every line
    is computed for the threshold. Genes are renamed through ``symbols``
    (Entrez ID -> HUGO) as the original's ``entrez_to_hugo``. Lines whose symbol
    is repeated count only in the threshold: the original names them
    ``SYMBOL-ENTREZ``, which no model gene matches.
    """
    file = _checked(path, label, limit=MAX_EXPRESSION_BYTES)
    wanted_genes = None if genes is None else set(genes)
    skip = _comment_lines(file)
    options = {
        "sep": "\t", "skiprows": skip, "keep_default_na": False, "na_values": _NA,
        "encoding": "utf-8-sig", "dtype": {"Hugo_Symbol": str, "Entrez_Gene_Id": str},
    }
    try:
        header = pd.read_csv(file, nrows=0, **options).columns
        if "Hugo_Symbol" not in header:
            raise ValueError(f"The expression matrix ({label}) has no column 'Hugo_Symbol'.")
        samples = [c for c in header if c not in _ID_COLUMNS and not str(c).startswith("Unnamed:")]
        if not samples:
            raise ValueError(f"The expression matrix ({label}) has no sample column.")
        warnings: list[str] = []
        if symbols is not None and "Entrez_Gene_Id" not in header:
            warnings.append(f"The symbol table was not used for {label}: the matrix has no Entrez_Gene_Id column.")

        ids, amplitudes, kept = [], [], []
        negative = False
        for chunk in pd.read_csv(file, chunksize=_ROWS_PER_CHUNK, **options):
            values = chunk[samples].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
            negative = negative or bool(np.any(values < 0))
            if transform == "log2p1":
                with np.errstate(invalid="ignore", divide="ignore"):
                    values = np.log2(values + 1)
            has_value = ~np.all(np.isnan(values), axis=1)
            with np.errstate(invalid="ignore"):
                amplitudes.append(np.nanmax(values[has_value], axis=1) - np.nanmin(values[has_value], axis=1))
            symbol = chunk["Hugo_Symbol"].str.strip()
            entrez = chunk["Entrez_Gene_Id"] if "Entrez_Gene_Id" in chunk else pd.Series(None, index=chunk.index)
            ids.append(pd.DataFrame({"symbol": symbol, "entrez": entrez}))
            if wanted_genes is None:
                candidate = np.ones(len(chunk), dtype=bool)
            else:  # by symbol or by renamed symbol; the final name is decided once all lines are read
                candidate = symbol.isin(wanted_genes).to_numpy()
                if symbols is not None:
                    candidate = candidate | entrez.map(symbols).isin(wanted_genes).to_numpy()
            kept.append(pd.DataFrame(values[candidate], index=chunk.index[candidate], columns=samples))
    except (UnicodeDecodeError, pd.errors.ParserError, pd.errors.EmptyDataError, csv.Error) as exc:
        raise ValueError(f"{label} {file} could not be read as a tab-separated matrix: {exc}") from exc

    if negative and transform == "log2p1":
        warnings.append(
            f"{label} has negative values, so it is probably on a log scale already: log2(x + 1) leaves values "
            "below -1 missing. Use transform='none' unless the values are counts."
        )
    names_frame = pd.concat(ids)
    names = names_frame["symbol"]
    if symbols is not None and "Entrez_Gene_Id" in header:
        entrez = names_frame["entrez"]
        unique = ~entrez.duplicated(keep=False)
        names = entrez.where(unique).map(symbols).fillna(names)

    wanted = names.notna() if wanted_genes is None else names.isin(wanted_genes)
    repeated = sorted(set(names[wanted & names.duplicated(keep=False)]))
    if repeated and genes is not None:
        warnings.append(
            f"{len(repeated)} gene(s) of the model have several lines in {label} and were left out "
            f"(e.g. {', '.join(repeated[:3])}), as in the original."
        )
    wanted &= ~names.isin(repeated)
    frame = pd.concat(kept).loc[wanted[wanted].index]
    table = pd.DataFrame(frame.to_numpy().T, index=[str(s) for s in samples], columns=list(names[wanted]))

    ranges = np.concatenate(amplitudes) if amplitudes else np.array([])
    if len(ranges) == 0:
        raise ValueError(f"The expression matrix ({label}) has no gene with a value.")
    expression = Expression(
        values=table.sort_index(axis=1),
        gene_count=len(ranges),
        range_threshold=float(np.median(ranges)) / THRESHOLD_DIVISOR,
        repeated_genes=repeated,
    )
    return expression, warnings


# ---------------------------------------------------------------------------
# Classification, normalization and binarization of one gene
# ---------------------------------------------------------------------------


def classify(gene: str, x: np.ndarray, threshold: float) -> GeneCriteria:
    """``compute_criteria`` for the non-missing values ``x`` of one gene."""
    if len(x) == 0:
        return GeneCriteria(gene, "Discarded", "no value", 0, None, None, None, None, None, None)
    amplitude = float(x.max() - x.min())
    if amplitude == 0:  # the original computes nothing else; the range test discards it
        return GeneCriteria(gene, "Discarded", "constant", len(x), 0.0, None, None, None, None, None)
    dropout = float(np.mean(x == 0))
    if amplitude < threshold or dropout > MAX_DROPOUT:
        reason = (
            f"range {amplitude:.4g} below the threshold {threshold:.4g}"
            if amplitude < threshold
            else f"{dropout:.1%} of the values are 0 (over {MAX_DROPOUT:.0%})"
        )
        return GeneCriteria(gene, "Discarded", reason, len(x), amplitude, dropout, None, None, None, None)

    mixture = fit_mixture(x)
    index = mixture.bimodality_index if mixture is not None else None
    dip_p = float(diptest.diptest(x)[1])
    excess = kurtosis(x) - 3
    peak = density_peak(x)
    if index is not None and index > BIMODAL_INDEX and dip_p < DIP_P_VALUE and excess < MAX_EXCESS_KURTOSIS:
        category: Category = "Bimodal"
    elif peak < threshold:
        category = "ZeroInf"
    else:
        category = "Unimodal"
    return GeneCriteria(gene, category, None, len(x), amplitude, dropout, index, dip_p, excess, peak, mixture)


def _high_component(mixture: Mixture) -> int | None:
    """Index of the higher-mean component; ``None`` when the means are equal (the original gives NA)."""
    difference = mixture.means[1] - mixture.means[0]
    return 1 if difference > 0 else 0 if difference < 0 else None


def normalize(x: np.ndarray, reference: np.ndarray, criteria: GeneCriteria) -> np.ndarray:
    """``normalize_exp`` for one gene: patients' values ``x`` (with NaN) scored against ``reference``."""
    result = np.full(len(x), np.nan)
    present = ~np.isnan(x)
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        if criteria.category == "Bimodal":
            assert criteria.mixture is not None  # a bimodal gene has a fitted mixture
            high = _high_component(criteria.mixture)
            if high is not None and present.any():
                result[present] = criteria.mixture.posterior(x[present])[:, high]
        elif criteria.category == "Unimodal":  # norm_fun_sig
            steepness = np.log(3) / mad(reference)
            result = 1 / (1 + np.exp(-steepness * (x - np.median(reference))))
        elif criteria.category == "ZeroInf":  # norm_fun_lin
            shifted = x - quantile(reference, 0.01)
            if present.any():
                result = np.clip(shifted / quantile(shifted[present], 0.99), 0, 1)
    return result


def binarize(x: np.ndarray, reference: np.ndarray, criteria: GeneCriteria) -> np.ndarray:
    """``binarize_exp`` for one gene: 0, 1 or NaN."""
    result = np.full(len(x), np.nan)
    if criteria.category == "Discarded":
        return result
    if criteria.category == "Bimodal":  # BIMclass
        assert criteria.mixture is not None
        high = _high_component(criteria.mixture)
        if high is None:
            return result
        z = criteria.mixture.z  # mc$z: the posteriors of the reference, in its order
        component = np.argmax(z, axis=1)
        confident = 1 - z.max(axis=1) <= CONFIDENT_UNCERTAINTY
        low_values = reference[confident & (component == 1 - high)]
        high_values = reference[confident & (component == high)]
        down = low_values.max() if len(low_values) else -np.inf  # R: max(numeric(0)) is -Inf
        up = high_values.min() if len(high_values) else np.inf
        with np.errstate(invalid="ignore"):
            result[x <= down] = 0
            result[x >= up] = 1
        return result
    # OSclass: tails beyond one inter-quartile range
    q25, q75 = quantile(reference, 0.25), quantile(reference, 0.75)
    spread = q75 - q25
    with np.errstate(invalid="ignore"):
        result[x > spread + q75] = 1
        result[x < q25 - spread] = 0
    return result


@dataclass(frozen=True)
class GeneScores:
    """Per-gene results: criteria of the genes in the reference, patients x genes tables."""

    criteria: list[GeneCriteria]
    tables: dict[Output, pd.DataFrame]


def score_genes(patients: Expression, reference: Expression, outputs: Collection[Output]) -> GeneScores:
    """Classify every gene of ``patients`` on ``reference``, then normalize and/or binarize it.

    A gene missing from the reference has no criteria and only missing values.
    """
    genes = list(patients.values.columns)
    tables = {o: np.full(patients.values.shape, np.nan) for o in outputs}
    criteria: list[GeneCriteria] = []
    for column, gene in enumerate(genes):
        if gene not in reference.values.columns:
            continue
        ref = reference.values[gene].to_numpy(dtype=float)
        ref = ref[~np.isnan(ref)]
        gene_criteria = classify(gene, ref, reference.range_threshold)
        criteria.append(gene_criteria)
        x = patients.values[gene].to_numpy(dtype=float)
        if "normalized" in tables:
            tables["normalized"][:, column] = normalize(x, ref, gene_criteria)
        if "binary" in tables:
            tables["binary"][:, column] = binarize(x, ref, gene_criteria)
    return GeneScores(
        criteria=criteria,
        tables={o: pd.DataFrame(t, index=patients.values.index, columns=genes) for o, t in tables.items()},
    )


# ---------------------------------------------------------------------------
# The profiles
# ---------------------------------------------------------------------------


def build_rna_profiles(
    name: str,
    model: LoadedModel,
    expression_path: str | Path,
    *,
    reference_path: str | Path | None = None,
    transform: Transform = "none",
    mapping: GeneMapping | None = None,
    symbols_path: str | Path | None = None,
    outputs: Collection[Output] = ("normalized", "binary"),
    normalized_kind: str = "rates_basic",
    binary_kind: str = "init_cond",
) -> RnaProfiles:
    """Build the normalized and/or binary profiles of ``model`` from an expression matrix."""
    outputs = [o for o in ("normalized", "binary") if o in set(outputs)]
    if not outputs:
        raise ValueError("Choose at least one output: 'normalized' and/or 'binary'.")
    if normalized_kind not in NORMALIZED_KINDS:
        raise ValueError(f"normalized_kind must be one of {', '.join(NORMALIZED_KINDS)} (values lie in [0, 1]).")
    if binary_kind not in BINARY_KINDS:
        raise ValueError(f"binary_kind must be one of {', '.join(BINARY_KINDS)}.")

    genes = sorted(mapping.genes if mapping else set(model.nodes))
    symbols = read_symbols(symbols_path) if symbols_path is not None else None
    patients, warnings = read_expression(
        expression_path, genes, label="expression_path", symbols=symbols, transform=transform
    )
    reference = patients
    if reference_path is not None:
        reference, notes = read_expression(
            reference_path, genes, label="reference_path", symbols=symbols, transform=transform
        )
        warnings += notes

    found = list(patients.values.columns)
    if not found:
        raise ValueError(
            "No gene of the model appears in the expression matrix. "
            + ("Check the mapping." if mapping else "Node names are not gene symbols: give mapping_path.")
        )
    if len(patients.values) > MAX_PATIENTS or len(found) > MAX_COLUMNS:
        raise ValueError(
            f"{len(patients.values)} patients x {len(found)} genes exceeds the limit of "
            f"{MAX_PATIENTS} patients and {MAX_COLUMNS} columns."
        )
    not_in_reference = [g for g in found if g not in reference.values.columns]
    if not_in_reference:
        warnings.append(
            f"{len(not_in_reference)} gene(s) of the model are not in the reference matrix and have no value "
            f"(e.g. {', '.join(not_in_reference[:3])})."
        )

    scores = score_genes(patients, reference, outputs)
    kinds = {"normalized": normalized_kind, "binary": binary_kind}
    aggregations = {"normalized": "mean", "binary": "agreement"}
    profiles: dict[Output, Profile] = {}
    for output in outputs:
        table = RawTable(
            patients=list(patients.values.index), columns=found, values=scores.tables[output].to_numpy(dtype=float)
        )
        profiles[output] = build_profile(
            name + SUFFIXES[output], kinds[output], table, model, mapping, aggregation=aggregations[output]
        )

    return RnaProfiles(
        profiles=profiles,
        criteria=scores.criteria,
        transform=transform,
        patient_count=len(patients.values),
        reference_sample_count=None if reference_path is None else len(reference.values),
        gene_count=reference.gene_count,
        range_threshold=reference.range_threshold,
        genes_not_in_matrix=[g for g in genes if g not in found and g not in patients.repeated_genes],
        genes_not_in_reference=not_in_reference,
        repeated_genes=patients.repeated_genes,
        warnings=warnings,
    )
