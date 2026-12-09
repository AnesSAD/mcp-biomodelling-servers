"""Cohort results: tables, summaries, group comparisons and exports (spec 05).

Everything is read from the run's journal on disk (spec 04), so a table is the
same whether the run is finished, cancelled or still going: patients that have
no result yet are ``pending``, failed ones keep their error, and neither
contributes a value to any statistic.

The main score is, as in the original PROFILE, the marginal probability that an
output node is ON at the last time point.
"""
from __future__ import annotations

import csv
import math
import os
from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from .cohort import RESERVED_ID, CohortRun, read_journal

MAX_GROUPS = 20
MAX_CLINICAL_ROWS = 20000
TOP_PATIENTS = 5
TRAJECTORY_POINTS = 100
SMALL_GROUP = 5
NA_TOKENS = frozenset({"", "NA", "NAN"})
SORT_PATIENT = "patient"


# ---------------------------------------------------------------------------
# The results table
# ---------------------------------------------------------------------------


@dataclass
class CohortResults:
    """One run's results: the WT reference and a row per patient, in patient order."""

    run: CohortRun
    state: str
    outputs: list[str]
    wt: dict | None  # the WT journal record when it succeeded
    wt_status: str  # pending | ok | failed
    frame: pd.DataFrame  # index patient_id; status, <output>, delta_<output>, th, final_time, error
    records: dict[str, dict] = field(repr=False, default_factory=dict)

    @property
    def run_id(self) -> str:
        return self.run.run_id

    @property
    def sort_columns(self) -> list[str]:
        return [SORT_PATIENT, *self.outputs, *(f"delta_{o}" for o in self.outputs), "th"]

    def counts(self) -> dict[str, int]:
        status = self.frame["status"]
        return {
            "total": len(status),
            "ok": int((status == "ok").sum()),
            "failed": int((status == "failed").sum()),
            "pending": int((status == "pending").sum()),
        }

    @property
    def ok(self) -> pd.DataFrame:
        return self.frame[self.frame["status"] == "ok"]

    def wt_value(self, output: str) -> float | None:
        return None if self.wt is None else float(self.wt["outputs"][output])


def load_results(run: CohortRun) -> CohortResults:
    """Build the results table from the run's journal."""
    outputs = list(run.plan.outputs)
    wt, records = read_journal(run.journal_path)
    wt_status = "pending" if wt is None else wt["status"]
    wt = wt if wt_status == "ok" else None
    rows = []
    for patient in run.plan.patients:
        record = records.get(patient)
        status = "pending" if record is None else record["status"]
        row: dict = {"patient_id": patient, "status": status, "th": math.nan, "final_time": math.nan,
                     "error": "", "diagnostic": ""}
        for output in outputs:
            row[output] = math.nan
            row[f"delta_{output}"] = math.nan
        if record is not None and status == "ok":
            row["th"] = record["th"]
            row["final_time"] = record["final_time"]
            for output in outputs:
                value = record["outputs"][output]
                row[output] = value
                if wt is not None:
                    row[f"delta_{output}"] = value - wt["outputs"][output]
        elif record is not None:
            row["error"] = record.get("error") or ""
            row["diagnostic"] = record.get("diagnostic") or ""
        rows.append(row)
    columns = ["patient_id", "status", *outputs, *(f"delta_{o}" for o in outputs), "th", "final_time", "error", "diagnostic"]
    frame = pd.DataFrame(rows, columns=columns).set_index("patient_id")
    return CohortResults(run=run, state=run.status().state, outputs=outputs, wt=wt, wt_status=wt_status, frame=frame, records=records)


# ---------------------------------------------------------------------------
# Summary, pages, one patient
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Describe:
    n: int
    mean: float | None
    median: float | None
    sd: float | None
    minimum: float | None
    maximum: float | None


def describe(values: Iterable[float]) -> Describe:
    """Count, mean, median, sample standard deviation (None for one value), min and max."""
    array = np.asarray([v for v in values if not math.isnan(v)], dtype=float)
    if array.size == 0:
        return Describe(0, None, None, None, None, None)
    return Describe(
        n=int(array.size),
        mean=float(array.mean()),
        median=float(np.median(array)),
        sd=float(array.std(ddof=1)) if array.size > 1 else None,
        minimum=float(array.min()),
        maximum=float(array.max()),
    )


@dataclass(frozen=True)
class OutputSummary:
    output: str
    wt: float | None
    stats: Describe
    highest: list[tuple[str, float]]
    lowest: list[tuple[str, float]]


def summarize(results: CohortResults) -> list[OutputSummary]:
    """Per output: WT value, spread over the finished patients, and the 5 highest and lowest."""
    ok = results.ok
    summaries = []
    for output in results.outputs:
        column = ok[output]
        ordered = column.sort_values(ascending=False, kind="stable")
        lowest = column.sort_values(ascending=True, kind="stable")
        summaries.append(
            OutputSummary(
                output=output,
                wt=results.wt_value(output),
                stats=describe(column.tolist()),
                highest=[(p, float(v)) for p, v in ordered.head(TOP_PATIENTS).items()],
                lowest=[(p, float(v)) for p, v in lowest.head(TOP_PATIENTS).items()],
            )
        )
    return summaries


def page(
    results: CohortResults, *, offset: int, limit: int, sort_by: str = SORT_PATIENT, descending: bool = False
) -> tuple[pd.DataFrame, int]:
    """A page of rows, sorted by patient order or by a result column; unfinished rows come last."""
    if sort_by not in results.sort_columns:
        raise ValueError(f"Cannot sort by {sort_by!r}. Use one of: {', '.join(results.sort_columns)}.")
    frame = results.frame
    if sort_by != SORT_PATIENT:
        frame = frame.sort_values(sort_by, ascending=not descending, na_position="last", kind="stable")
    elif descending:
        frame = frame.iloc[::-1]
    return frame.iloc[offset : offset + limit], len(frame)


def trajectory_points(path: Path, outputs: list[str]) -> tuple[list[float], dict[str, list[float]], int]:
    """Read a saved output trajectory, thinned to at most ``TRAJECTORY_POINTS`` evenly spaced times."""
    table = pd.read_csv(path)
    total = len(table)
    if total > TRAJECTORY_POINTS:
        table = table.iloc[np.unique(np.linspace(0, total - 1, TRAJECTORY_POINTS).round().astype(int))]
    return table["time"].tolist(), {o: table[o].tolist() for o in outputs}, total


# ---------------------------------------------------------------------------
# Clinical data and groups
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Clinical:
    """Clinical table reduced to what grouping needs."""

    id_column: str
    group_column: str
    rows: int
    groups: dict[str, str]  # patient ID -> group, for rows that have one
    without_group: frozenset[str]  # rows whose group cell is empty or NA


def parse_clinical(lines: Iterable[str], group_column: str, id_column: str | None = None) -> Clinical:
    """Parse a clinical CSV: a patient ID column and a categorical group column."""
    reader = csv.reader(lines)
    header = next((row for row in reader if any(cell.strip() for cell in row)), None)
    if header is None:
        raise ValueError("The clinical CSV is empty.")
    columns = [cell.strip() for cell in header]
    id_column = id_column or columns[0]
    for label, column in (("id_column", id_column), ("group_column", group_column)):
        if column not in columns:
            shown = ", ".join(repr(c) for c in columns[:30]) + (" …" if len(columns) > 30 else "")
            raise ValueError(f"{label} {column!r} is not a column of the clinical CSV (columns: {shown}).")
    id_at, group_at = columns.index(id_column), columns.index(group_column)
    groups: dict[str, str] = {}
    without: set[str] = set()
    seen: set[str] = set()
    for row in reader:
        if not row or (len(row) == 1 and not row[0].strip()):
            continue
        if len(row) != len(columns):
            raise ValueError(f"Line {reader.line_num} of the clinical CSV has {len(row)} fields; the header has {len(columns)}.")
        patient = row[id_at].strip()
        if not patient:
            raise ValueError(f"Line {reader.line_num} of the clinical CSV has an empty patient ID.")
        if patient in seen:
            raise ValueError(f"Duplicate patient ID in the clinical CSV: {patient!r}.")
        seen.add(patient)
        if len(seen) > MAX_CLINICAL_ROWS:
            raise ValueError(f"The clinical CSV has more than {MAX_CLINICAL_ROWS} rows, which is the limit.")
        value = row[group_at].strip()
        if value.upper() in NA_TOKENS:
            without.add(patient)
        else:
            groups[patient] = value
    distinct = sorted(set(groups.values()))
    if len(distinct) > MAX_GROUPS:
        raise ValueError(
            f"Column {group_column!r} has {len(distinct)} distinct values; at most {MAX_GROUPS} groups are "
            "supported. It looks continuous: bin it into categories first (e.g. age bands)."
        )
    return Clinical(id_column, group_column, len(seen), groups, frozenset(without))


def read_clinical(path: str | Path, group_column: str, id_column: str | None = None) -> Clinical:
    try:
        with open(path, newline="", encoding="utf-8-sig") as handle:
            return parse_clinical(handle, group_column, id_column)
    except UnicodeDecodeError as exc:
        raise ValueError(f"{path} is not UTF-8 text: {exc.reason}.") from exc


@dataclass
class Grouping:
    """Finished patients by group, and who was left out and why."""

    groups: dict[str, list[str]]  # group -> patient IDs (plan order); groups sorted by name
    no_clinical_row: list[str]
    no_group: list[str]
    unfinished: int
    clinical_rows_outside_cohort: int


def assign_groups(results: CohortResults, clinical: Clinical) -> Grouping:
    """Group the finished patients with the clinical table (patients missing from it are reported)."""
    groups: dict[str, list[str]] = {}
    no_row, no_group = [], []
    known = set(results.frame.index)
    for patient in results.ok.index:
        if patient in clinical.groups:
            groups.setdefault(clinical.groups[patient], []).append(patient)
        elif patient in clinical.without_group:
            no_group.append(patient)
        else:
            no_row.append(patient)
    outside = sum(1 for p in [*clinical.groups, *clinical.without_group] if p not in known)
    return Grouping(
        groups=dict(sorted(groups.items())),
        no_clinical_row=no_row,
        no_group=no_group,
        unfinished=len(results.frame) - len(results.ok),
        clinical_rows_outside_cohort=outside,
    )


@dataclass(frozen=True)
class GroupTest:
    name: str  # mann_whitney_u | kruskal_wallis
    statistic: float | None
    p_value: float | None
    note: str | None = None


@dataclass
class OutputComparison:
    output: str
    wt: float | None
    per_group: dict[str, Describe]
    test: GroupTest


@dataclass
class GroupComparison:
    grouping: Grouping
    test_name: str
    outputs: list[OutputComparison]
    warnings: list[str]


def _test(values: list[list[float]]) -> GroupTest:
    name = "mann_whitney_u" if len(values) == 2 else "kruskal_wallis"
    flat = np.concatenate(values)
    if np.ptp(flat) == 0:
        return GroupTest(name, None, None, "all values are identical, so there is nothing to test")
    if name == "mann_whitney_u":
        result = stats.mannwhitneyu(values[0], values[1], alternative="two-sided")
    else:
        result = stats.kruskal(*values)
    return GroupTest(name, float(result.statistic), float(result.pvalue))


def compare_groups(results: CohortResults, clinical: Clinical) -> GroupComparison:
    """Per group summaries of each output, with a non-parametric test across the groups.

    Mann-Whitney U (two-sided) for two groups, Kruskal-Wallis H for more. The p-values are
    not adjusted for the number of outputs.
    """
    grouping = assign_groups(results, clinical)
    if len(grouping.groups) < 2:
        found = ", ".join(f"{g!r} ({len(p)})" for g, p in grouping.groups.items()) or "none"
        raise ValueError(
            f"Need at least two groups with finished patients to compare; found: {found}. "
            "Check that the clinical patient IDs match the cohort's and that the run has finished."
        )
    frame = results.frame
    comparisons = []
    for output in results.outputs:
        values = [frame.loc[patients, output].to_numpy(dtype=float).tolist() for patients in grouping.groups.values()]
        comparisons.append(
            OutputComparison(
                output=output,
                wt=results.wt_value(output),
                per_group={g: describe(v) for g, v in zip(grouping.groups, values, strict=True)},
                test=_test(values),
            )
        )
    warnings = []
    small = [f"{g} (n={len(p)})" for g, p in grouping.groups.items() if len(p) < SMALL_GROUP]
    if small:
        warnings.append(f"Small group(s), tests have little power: {', '.join(small)}.")
    if len(results.outputs) > 1:
        warnings.append(f"p-values are not adjusted for comparing {len(results.outputs)} outputs.")
    if grouping.no_clinical_row or grouping.no_group:
        warnings.append(
            f"{len(grouping.no_clinical_row)} finished patient(s) have no clinical row and "
            f"{len(grouping.no_group)} have no value for {clinical.group_column!r}: left out."
        )
    if grouping.unfinished:
        warnings.append(f"{grouping.unfinished} patient(s) have not finished (failed or pending): left out.")
    return GroupComparison(grouping, comparisons[0].test.name, comparisons, warnings)


# ---------------------------------------------------------------------------
# Exports
# ---------------------------------------------------------------------------


def _write_atomic(path: Path, write) -> None:
    temporary = path.with_name(f".{path.name}.tmp")
    with open(temporary, "w", encoding="utf-8", newline="") as handle:
        write(handle)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


def results_table(results: CohortResults) -> pd.DataFrame:
    """The ``cohort_results`` table: the WT row first, then every patient in patient order."""
    outputs = results.outputs
    columns = ["patient_id", "status", *outputs, *(f"delta_{o}" for o in outputs), "th"]
    wt_row: dict = {"patient_id": RESERVED_ID, "status": results.wt_status}
    if results.wt:
        wt_row.update({o: results.wt["outputs"][o] for o in outputs})
        wt_row["th"] = results.wt["th"]
    body = results.frame.reset_index()[columns]
    return pd.concat([pd.DataFrame([wt_row], columns=columns), body], ignore_index=True)


def export_csv(results: CohortResults, path: Path) -> int:
    """Write ``cohort_results.csv`` (WT first; delta = patient - WT, empty for WT); returns the rows."""
    table = results_table(results)
    _write_atomic(path, lambda handle: table.to_csv(handle, index=False))
    return len(table)


def _state_order(label: str) -> tuple[int, str]:
    return (0, "") if label == "<nil>" else (1, label)


def state_table(results: CohortResults) -> pd.DataFrame:
    """Final probability of each combination of outputs: WT first, one column per state seen."""
    if not results.run.plan.keep_states:
        raise ValueError(
            "This run did not store state probabilities. Start it with run_cohort(keep_states=true)."
        )
    rows: dict[str, dict[str, float]] = {}
    if results.wt is not None:
        rows[RESERVED_ID] = results.wt["states"]
    for patient in results.ok.index:
        rows[patient] = results.records[patient]["states"]
    labels = sorted({label for states in rows.values() for label in states}, key=_state_order)
    table = pd.DataFrame([{"patient_id": p, **{label: states.get(label, 0.0) for label in labels}} for p, states in rows.items()])
    return table


def export_state_probabilities(results: CohortResults, path: Path) -> int:
    table = state_table(results)
    _write_atomic(path, lambda handle: table.to_csv(handle, index=False))
    return len(table)


def export_profile_txt(results: CohortResults, path: Path) -> int:
    """Write the original PROFILE result file: ``n_profile Patient_ID Time <outputs> TH``, tab-separated.

    One line per finished simulation, WT (n_profile 0) first, then the patients numbered 1..N in
    patient order. As in the original, a failed or missing patient has no line.
    """
    outputs = results.outputs
    lines = ["\t".join(["n_profile", "Patient_ID", "Time", *outputs, "TH"])]

    def line(number: int, patient: str, record: dict) -> str:
        values = [repr(float(record["outputs"][o])) for o in outputs]
        return "\t".join([str(number), patient, repr(float(record["final_time"])), *values, repr(float(record["th"]))])

    if results.wt is not None:
        lines.append(line(0, RESERVED_ID, results.wt))
    for number, patient in enumerate(results.run.plan.patients, start=1):
        record = results.records.get(patient)
        if record is not None and record["status"] == "ok":
            lines.append(line(number, patient, record))
    _write_atomic(path, lambda handle: handle.write("\n".join(lines) + "\n"))
    return len(lines) - 1
