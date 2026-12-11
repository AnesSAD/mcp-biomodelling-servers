"""Patient profile tables: parsing, validation and gene-to-node aggregation (spec 02).

A profile is a patients x nodes table of values in [0, 1] (0/1 for ``mutants``)
with missing values. It is loaded once, validated against the generic model, and
then only read. The loader never repairs data: out-of-range values are errors,
unknown columns are dropped and reported.
"""
from __future__ import annotations

import csv
import difflib
import hashlib
import json
import math
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .model import LoadedModel

PROFILE_KINDS = ("mutants", "init_cond", "rates_basic", "rates_advanced")
# Kinds that hold 0/1 calls. Gene-level data are aggregated with the agreement
# rule for these and with the mean for the continuous kinds (spec 02).
BINARY_KINDS = frozenset({"mutants"})
MAX_PATIENTS = 5000
MAX_COLUMNS = 500
NA_TOKENS = frozenset({"", "NA", "NAN"})
SUGGESTIONS_PER_COLUMN = 3
PROBLEMS_SHOWN = 5


# ---------------------------------------------------------------------------
# Reading the CSV
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class RawTable:
    """A parsed CSV: one row per patient, one column per (node or gene) name."""

    patients: list[str]
    columns: list[str]
    values: np.ndarray  # float, NaN for missing


def _quoted(items: Iterable[str], shown: int = PROBLEMS_SHOWN) -> str:
    items = list(items)
    text = ", ".join(repr(item) for item in items[:shown])
    return text + (f" … (+{len(items) - shown} more)" if len(items) > shown else "")


def _check_value(token: str, kind: str) -> tuple[float, str | None]:
    """Return ``(value, problem)``; ``value`` is NaN for a missing value."""
    text = token.strip()
    if text.upper() in NA_TOKENS:
        return math.nan, None
    try:
        value = float(text)
    except ValueError:
        return math.nan, "is not a number (use NA for a missing value)"
    if not math.isfinite(value):
        return math.nan, "is not a finite number"
    if kind in BINARY_KINDS:
        if value not in (0.0, 1.0):
            return math.nan, "must be 0, 1 or NA for this kind"
    elif not 0.0 <= value <= 1.0:
        return math.nan, "must be between 0 and 1, or NA"
    return value, None


def parse_table(lines: Iterable[str], kind: str) -> RawTable:
    """Parse a profile CSV (header row, patient ID in the first column)."""
    reader = csv.reader(lines)
    header: list[str] | None = None
    for row in reader:
        if row and any(cell.strip() for cell in row):
            header = row
            break
    if header is None:
        raise ValueError("The profile CSV is empty.")
    if len(header) < 2:
        hint = ""
        if any(separator in header[0] for separator in ("\t", ";")):
            hint = " The file looks tab- or semicolon-separated; profiles must be comma-separated CSV."
        raise ValueError(
            "The profile CSV needs a patient ID column followed by at least one data column."
            + hint
        )
    columns = [cell.strip() for cell in header[1:]]
    if any(not column for column in columns):
        raise ValueError("Every column after the patient ID needs a name in the header row.")
    if len(columns) > MAX_COLUMNS:
        raise ValueError(f"The profile has {len(columns)} columns; the limit is {MAX_COLUMNS}.")
    duplicated = [column for column, count in Counter(columns).items() if count > 1]
    if duplicated:
        raise ValueError(f"Duplicate column(s) in the header: {_quoted(duplicated)}.")

    patients: list[str] = []
    rows: list[list[float]] = []
    problems: list[str] = []
    problem_count = 0
    for row in reader:
        if not row or (len(row) == 1 and not row[0].strip()):
            continue  # blank line
        line = reader.line_num
        if len(row) != len(header):
            raise ValueError(f"Line {line} has {len(row)} fields; the header has {len(header)}.")
        patient = row[0].strip()
        if not patient:
            raise ValueError(f"Line {line} has an empty patient ID.")
        if len(patients) >= MAX_PATIENTS:
            raise ValueError(f"The profile has more than {MAX_PATIENTS} patients, which is the limit.")
        values = []
        for column, token in zip(columns, row[1:], strict=True):
            value, problem = _check_value(token, kind)
            if problem is not None:
                problem_count += 1
                if len(problems) < PROBLEMS_SHOWN:
                    problems.append(f"line {line}, patient {patient!r}, column {column!r}: {token.strip()!r} {problem}")
            values.append(value)
        patients.append(patient)
        rows.append(values)
    if not patients:
        raise ValueError("The profile has a header but no patient rows.")
    repeated = [patient for patient, count in Counter(patients).items() if count > 1]
    if repeated:
        raise ValueError(f"Duplicate patient ID(s): {_quoted(repeated)}.")
    if problem_count:
        raise ValueError(
            f"{problem_count} invalid value(s) for kind {kind!r}; values are never clipped. "
            + "; ".join(problems)
            + (" …" if problem_count > len(problems) else "")
        )
    return RawTable(patients=patients, columns=columns, values=np.array(rows, dtype=float))


def read_table(path: str | Path, kind: str) -> RawTable:
    """Read a profile CSV from ``path`` (UTF-8, with or without a BOM)."""
    try:
        with open(path, newline="", encoding="utf-8-sig") as handle:
            return parse_table(handle, kind)
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path} is not UTF-8 text: {exc.reason}.") from exc


# ---------------------------------------------------------------------------
# Gene -> node mapping (original ``namesToHugo`` format)
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class GeneMapping:
    """Genes behind each model node: ``Node<TAB>GENE1,GENE2`` per line."""

    genes_by_node: dict[str, tuple[str, ...]]

    @property
    def genes(self) -> set[str]:
        return {gene for genes in self.genes_by_node.values() for gene in genes}


def read_mapping(path: str | Path) -> GeneMapping:
    """Read a ``namesToHugo`` mapping file (UTF-8)."""
    try:
        return parse_mapping(Path(path).read_text(encoding="utf-8-sig"))
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path} is not UTF-8 text: {exc.reason}.") from exc


def parse_mapping(text: str) -> GeneMapping:
    """Parse a tab-separated ``namesToHugo`` file.

    The original has a header (``Node<TAB>HGNC.symbols``) and one row per node;
    a node may have no gene. A header is recognised by its first cell being
    ``Node``. A node repeated on several lines collects all its genes.
    """
    genes_by_node: dict[str, list[str]] = {}
    for number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        fields = line.split("\t")
        node = fields[0].strip()
        if not genes_by_node and number == 1 and node.lower() == "node":
            continue
        if len(fields) > 2:
            raise ValueError(f"Mapping line {number} has {len(fields)} tab-separated columns; expected 2 (node, genes).")
        if len(fields) == 1 and any(ch in node for ch in " ,;"):
            raise ValueError(
                f"Mapping line {number} has no tab. The format is 'Node<TAB>GENE1,GENE2' (tab-separated)."
            )
        genes = [g.replace(" ", "") for g in (fields[1].split(",") if len(fields) == 2 else [])]
        bucket = genes_by_node.setdefault(node, [])
        bucket.extend(g for g in genes if g and g not in bucket)
    if not genes_by_node:
        raise ValueError("The mapping file has no node rows.")
    return GeneMapping({node: tuple(genes) for node, genes in genes_by_node.items()})


# ---------------------------------------------------------------------------
# The loaded profile
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class MappingReport:
    mapped_nodes: int
    nodes_not_in_model: list[str]
    nodes_without_profile_genes: list[str]  # no gene of the node is a column of the CSV
    nodes_with_missing_genes: list[str]  # some, not all, genes are columns of the CSV


@dataclass(frozen=True)
class Profile:
    """One validated profile, expressed on the model's nodes."""

    name: str
    kind: str
    frame: pd.DataFrame  # patients x node columns (model order); NaN = missing
    content_hash: str
    model_revision: str
    source_column_count: int
    aggregation: str  # "none" | "mean" | "agreement"
    unknown_columns: dict[str, list[str]]  # dropped column -> close-name suggestions
    ignored_columns: dict[str, str]  # kept column -> why it has no effect for this kind
    coverage: pd.Series  # per patient: non-NA values that will change the model
    mapping: MappingReport | None = None
    warnings: list[str] = field(default_factory=list)

    @property
    def patients(self) -> list[str]:
        return list(self.frame.index)

    @property
    def nodes(self) -> list[str]:
        return list(self.frame.columns)

    @property
    def zero_coverage_patients(self) -> list[str]:
        return [p for p, n in self.coverage.items() if n == 0]


def ignored_reason(kind: str, node: str, model: LoadedModel) -> str | None:
    """Why a profile value for ``node`` has no effect for ``kind`` (spec 03), or ``None``.

    ``init_cond`` applies to every node. ``rates_basic`` and ``mutants`` change
    the node's own ``$u_``/``$d_`` parameters. ``rates_advanced`` uses the value
    to change the rates of the nodes it regulates; an input node also takes it
    as its initial state.
    """
    info = model.nodes[node]
    if kind == "init_cond":
        return None
    if kind in ("rates_basic", "mutants"):
        return None if info.has_rate_parameters else "node has no $u_/$d_ rate parameters"
    if info.kind == "input":
        return None
    regulates_rated = any(
        node in regulation.regulators and model.nodes[target].has_rate_parameters
        for target, regulation in model.graph.by_node.items()
    )
    return None if regulates_rated else "node regulates no node that has $u_/$d_ rate parameters"


def _suggestions(column: str, universe: Sequence[str]) -> list[str]:
    by_lower: dict[str, list[str]] = {}
    for name in universe:
        by_lower.setdefault(name.lower(), []).append(name)
    if column.lower() in by_lower:
        return by_lower[column.lower()][:SUGGESTIONS_PER_COLUMN]
    return difflib.get_close_matches(column, universe, n=SUGGESTIONS_PER_COLUMN, cutoff=0.8)


def _aggregate(
    raw: pd.DataFrame, agreement: bool, mapping: GeneMapping, model: LoadedModel
) -> tuple[pd.DataFrame, MappingReport]:
    """Gene columns -> node columns, with the original ``inverse_mapping`` rules.

    A node's value is the mean of its genes present in the CSV (missing values
    skipped). With ``agreement`` (binary values) it is kept only when it is
    exactly 0 or 1, i.e. all those genes agree; otherwise it is missing.
    """
    present = set(raw.columns)
    columns: dict[str, pd.Series] = {}
    not_in_model, without_genes, with_missing = [], [], []
    for node, genes in mapping.genes_by_node.items():
        if node not in model.nodes:
            not_in_model.append(node)
            continue
        available = [g for g in genes if g in present]
        if not available:
            without_genes.append(node)
            continue
        if len(available) < len(genes):
            with_missing.append(node)
        value = raw[available].mean(axis=1, skipna=True)
        if agreement:
            value = value.where((value == 0) | (value == 1))
        columns[node] = value
    ordered = [n for n in model.nodes if n in columns]
    frame = pd.DataFrame({n: columns[n] for n in ordered}, index=raw.index, columns=ordered)
    return frame, MappingReport(
        mapped_nodes=len(mapping.genes_by_node),
        nodes_not_in_model=not_in_model,
        nodes_without_profile_genes=without_genes,
        nodes_with_missing_genes=with_missing,
    )


def content_hash(kind: str, frame: pd.DataFrame) -> str:
    """Hash of what personalization consumes: kind, patients (in order), nodes, values."""
    columns = sorted(frame.columns)
    values = frame[columns].to_numpy(dtype=float)
    payload = {
        "kind": kind,
        "patients": list(frame.index),
        "nodes": columns,
        "values": [[None if math.isnan(v) else v for v in row] for row in values.tolist()],
    }
    return hashlib.sha256(json.dumps(payload, separators=(",", ":")).encode()).hexdigest()


def build_profile(
    name: str,
    kind: str,
    table: RawTable,
    model: LoadedModel,
    mapping: GeneMapping | None = None,
    *,
    aggregation: str | None = None,
) -> Profile:
    """Validate ``table`` against ``model`` and express it on the model's nodes.

    With a mapping, genes are aggregated by ``aggregation``: ``"agreement"``
    (binary values) or ``"mean"``. By default, ``"agreement"`` for binary kinds.
    """
    if kind not in PROFILE_KINDS:
        raise ValueError(f"Unknown profile kind {kind!r}. Use one of: {', '.join(PROFILE_KINDS)}.")
    if aggregation not in (None, "mean", "agreement"):
        raise ValueError(f"Unknown aggregation {aggregation!r}: use 'mean' or 'agreement'.")
    raw = pd.DataFrame(table.values, index=table.patients, columns=table.columns)
    warnings: list[str] = []
    mapping_report: MappingReport | None = None

    if mapping is None:
        known = set(model.nodes)
        unknown = [c for c in raw.columns if c not in known]
        kept = [n for n in model.nodes if n in raw.columns]
        frame = raw[kept]
        universe: Sequence[str] = list(model.nodes)
        aggregation = "none"
    else:
        genes = mapping.genes
        unknown = [c for c in raw.columns if c not in genes]
        aggregation = aggregation or ("agreement" if kind in BINARY_KINDS else "mean")
        frame, mapping_report = _aggregate(raw, aggregation == "agreement", mapping, model)
        universe = sorted(genes)
        direct = [c for c in unknown if c in model.nodes]
        if direct:
            warnings.append(
                f"A gene mapping was given, but {len(direct)} unmatched column(s) are model node names "
                f"(e.g. {_quoted(direct, 3)}). If the profile is already on nodes, load it without a mapping."
            )
        if mapping_report.nodes_not_in_model:
            warnings.append(
                f"{len(mapping_report.nodes_not_in_model)} node(s) of the mapping are not in the model "
                "and were skipped."
            )
        if mapping_report.nodes_with_missing_genes:
            warnings.append(
                f"{len(mapping_report.nodes_with_missing_genes)} node(s) are aggregated from only some "
                "of their mapped genes (the others are not columns of the CSV)."
            )

    if frame.shape[1] == 0:
        suggested = {c: _suggestions(c, universe) for c in unknown[:PROBLEMS_SHOWN]}
        detail = "; ".join(f"{c!r} → {s}" if s else repr(c) for c, s in suggested.items())
        raise ValueError(
            f"None of the {len(raw.columns)} columns match "
            + ("a gene of the mapping" if mapping else "a node of the model")
            + f". Unmatched columns: {detail}. Check the column names"
            + ("" if mapping else " (node names are case-sensitive) or provide a gene mapping")
            + "."
        )

    unknown_columns = {c: _suggestions(c, universe) for c in unknown}
    if unknown_columns:
        warnings.append(
            f"{len(unknown_columns)} column(s) did not match and were dropped "
            f"(e.g. {_quoted(unknown_columns, 3)}); see unknown_columns for suggestions."
        )

    ignored = {}
    for node in frame.columns:
        reason = ignored_reason(kind, node, model)
        if reason is not None:
            ignored[node] = reason
    if ignored:
        warnings.append(
            f"{len(ignored)} column(s) have no effect for kind {kind!r} "
            f"(e.g. {_quoted(ignored, 3)}); see ignored_columns."
        )

    effective = [c for c in frame.columns if c not in ignored]
    coverage = (
        frame[effective].notna().sum(axis=1)
        if effective
        else pd.Series(0, index=frame.index, dtype=int)
    )
    profile = Profile(
        name=name,
        kind=kind,
        frame=frame,
        content_hash=content_hash(kind, frame),
        model_revision=model.revision,
        source_column_count=len(raw.columns),
        aggregation=aggregation,
        unknown_columns=unknown_columns,
        ignored_columns=ignored,
        coverage=coverage.astype(int),
        mapping=mapping_report,
        warnings=warnings,
    )
    if profile.zero_coverage_patients:
        warnings.append(
            f"{len(profile.zero_coverage_patients)} patient(s) have no usable value and would be "
            f"identical to the generic model (e.g. {_quoted(profile.zero_coverage_patients, 3)})."
        )
    return profile


# ---------------------------------------------------------------------------
# Several profiles
# ---------------------------------------------------------------------------


def patient_intersection(profiles: Sequence[Profile]) -> tuple[list[str], dict[str, list[str]]]:
    """Patients present in every profile, and the patients each profile loses.

    A cohort run only simulates patients found in all the profiles it combines
    (spec 02, decision 3). The common patients keep the first profile's order.
    """
    if not profiles:
        return [], {}
    common = set(profiles[0].patients)
    for profile in profiles[1:]:
        common &= set(profile.patients)
    ordered = [p for p in profiles[0].patients if p in common]
    return ordered, {p.name: [x for x in p.patients if x not in common] for p in profiles}
