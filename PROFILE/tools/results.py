"""Results and analysis tools (spec 05): read, compare, plot and export a cohort run."""
from __future__ import annotations

import hashlib
import math
import os
from pathlib import Path
from typing import Annotated, Literal

import pandas as pd
from mcp.server.mcpserver import Image
from mcp.types import CallToolResult, TextContent
from pydantic import Field

from mcp_biomodelling_servers.artifact_manager import (
    get_artifact_dir,
    safe_artifact_path,
)
from mcp_biomodelling_servers.inline_sources import resolve_source_path
from mcp_biomodelling_servers.structured_outputs import (
    artifact_file_summary,
    structured_report,
)

from ..app import tool
from ..contracts import IDEMPOTENT as _IDEMPOTENT_TOOL
from ..contracts import READ_ONLY as _READ_ONLY_TOOL
from ..contracts import NonEmptyString
from ..locking import session_locked as _session_locked
from ..outputs import (
    CohortCounts,
    CohortExportResult,
    CohortPlotResult,
    CohortResultsResult,
    GroupComparisonResult,
    GroupSize,
    GroupStatistics,
    GroupTestSummary,
    NameList,
    OutputGroupComparison,
    OutputStatistics,
    PatientValue,
    ResultRow,
    TrajectorySeries,
)
from ..services import plots
from ..services import results as R
from ..services.cohort import RESERVED_ID
from ..session_manager import ensure_session

_SERVER_ROOT = Path(__file__).parent.parent
MAX_PAGE = 100
SHOWN_DECIMALS = 3


def _num(value: float | None) -> float | None:
    """A float for the structured result: NaN (no value) becomes null."""
    return None if value is None or math.isnan(value) else float(value)


def _fmt(value: float | None) -> str:
    return "-" if value is None or math.isnan(value) else f"{value:.{SHOWN_DECIMALS}f}"


def _counts(results: R.CohortResults) -> CohortCounts:
    return CohortCounts(**results.counts())


def _row(results: R.CohortResults, patient: str) -> ResultRow:
    record = results.frame.loc[patient]
    outputs = results.outputs
    return ResultRow(
        patient_id=patient,
        status=record["status"],
        outputs={o: _num(record[o]) for o in outputs},
        delta_vs_wt={o: _num(record[f"delta_{o}"]) for o in outputs},
        entropy=_num(record["th"]),
        error=record["error"] or None,
    )


def _statistics(summary: R.OutputSummary) -> OutputStatistics:
    stats = summary.stats
    return OutputStatistics(
        output=summary.output,
        wt=_num(summary.wt),
        n=stats.n,
        mean=stats.mean,
        median=stats.median,
        sd=stats.sd,
        minimum=stats.minimum,
        maximum=stats.maximum,
        highest=[PatientValue(patient_id=p, value=v) for p, v in summary.highest],
        lowest=[PatientValue(patient_id=p, value=v) for p, v in summary.lowest],
    )


def _group_stats(group: str, stats: R.Describe) -> GroupStatistics:
    return GroupStatistics(
        group=group, n=stats.n, mean=stats.mean, median=stats.median, sd=stats.sd,
        minimum=stats.minimum, maximum=stats.maximum,
    )


def _state_notes(results: R.CohortResults) -> list[str]:
    counts = results.counts()
    notes = []
    if results.state == "running":
        notes.append("The run is still going: patients without a result are 'pending' and are not in any statistic.")
    if counts["failed"]:
        notes.append(f"{counts['failed']} patient(s) failed; resume_cohort_run() tries them again.")
    if counts["pending"] and results.state != "running":
        notes.append(f"{counts['pending']} patient(s) have no result; resume_cohort_run() simulates them.")
    if results.wt_status != "ok":
        notes.append(f"The WT reference is {results.wt_status}: no WT values or differences are available.")
    return notes


def _read_clinical(
    clinical_path: str | None,
    clinical_text: str | None,
    group_column: str,
    id_column: str | None,
    art_dir: Path,
) -> R.Clinical:
    resolved = resolve_source_path(
        clinical_path,
        clinical_text,
        artifact_dir=art_dir,
        suffix=".csv",
        path_name="clinical_path",
        text_name="clinical_text",
    )
    if resolved is None:
        raise ValueError("Provide the clinical table as clinical_path or clinical_text.")
    if not Path(resolved).is_file():
        raise ValueError(
            f"clinical_path {resolved!r} is not a readable file. If this server cannot see your files "
            "(sandboxed host), pass the content as clinical_text instead."
        )
    return R.read_clinical(resolved, group_column, id_column)


def _write_bytes_atomic(path: Path, data: bytes) -> None:
    temporary = path.with_name(f".{path.name}.tmp")
    with open(temporary, "wb") as handle:
        handle.write(data)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


# ---------------------------------------------------------------------------
# get_cohort_results
# ---------------------------------------------------------------------------


def _summary_text(summaries: list[R.OutputSummary]) -> list[str]:
    lines = []
    for item in summaries:
        s = item.stats
        if s.n == 0:
            lines.append(f"{item.output}: no finished patient yet. WT {_fmt(item.wt)}.")
            continue
        lines.append(
            f"{item.output}: WT {_fmt(item.wt)}; n={s.n}, mean {_fmt(s.mean)}, median {_fmt(s.median)}, "
            f"sd {_fmt(s.sd)}, range {_fmt(s.minimum)}-{_fmt(s.maximum)}."
        )
        lines.append("  highest: " + ", ".join(f"{p} {v:.3f}" for p, v in item.highest))
        lines.append("  lowest: " + ", ".join(f"{p} {v:.3f}" for p, v in item.lowest))
    return lines


def _table_text(results: R.CohortResults, rows: list[ResultRow]) -> list[str]:
    header = ["patient", "status", *results.outputs, *(f"delta_{o}" for o in results.outputs), "TH"]
    lines = ["\t".join(header)]
    for row in rows:
        values = [_fmt(row.outputs[o]) for o in results.outputs]
        deltas = [_fmt(row.delta_vs_wt[o]) for o in results.outputs]
        lines.append("\t".join([row.patient_id, row.status, *values, *deltas, _fmt(row.entropy)]))
    return lines


def _trajectory(results: R.CohortResults, record: dict, patient: str) -> tuple[TrajectorySeries | None, str]:
    run = results.run
    path = run.trajectory_path(record["index"])
    if not path.is_file():
        if patient in run.plan.keep_trajectories:
            return None, "The trajectory file of this patient is missing from the session's files."
        return None, "No trajectory was kept for this patient (see run_cohort keep_trajectories)."
    times, series, total = R.trajectory_points(path, results.outputs)
    wt_series = None
    wt_path = run.trajectory_path(None)
    if wt_path.is_file():
        wt_table = pd.read_csv(wt_path)
        kept = wt_table[wt_table["time"].isin(times)]
        wt_series = {o: kept[o].tolist() for o in results.outputs}
    trajectory = TrajectorySeries(times=times, series=series, points_in_file=total, wt_series=wt_series)
    return trajectory, f"Trajectory: {len(times)} of {total} time points are in the structured result."


@tool(
    title="Get cohort results",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def get_cohort_results(
    view: Annotated[
        Literal["summary", "page", "patient"],
        Field(
            description=(
                "'summary' (default): per output the WT value, spread over the cohort and the 5 highest and lowest "
                "patients. 'page': a sortable page of patient rows. 'patient': one patient, with its trajectory "
                "if it was kept."
            )
        ),
    ] = "summary",
    cohort_run_id: NonEmptyString | None = Field(
        default=None, description="Run to read. Omit for the session's most recent run."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the run. Omit to use the active default session."
    ),
    offset: int = Field(default=0, ge=0, description="Page view: first row."),
    limit: int = Field(default=20, ge=1, le=MAX_PAGE, description="Page view: rows to return (at most 100)."),
    sort_by: NonEmptyString = Field(
        default=R.SORT_PATIENT,
        description="Page view: 'patient' (run order), an output name, 'delta_<output>' or 'th'.",
    ),
    descending: bool = Field(default=False, description="Page view: largest first."),
    patient_id: NonEmptyString | None = Field(default=None, description="Patient view: the patient to show."),
) -> Annotated[CallToolResult, CohortResultsResult]:
    """Read the results of a cohort run, also while it is still running.

    The score of each output is the marginal probability that the output node is ON at the last time
    point (as in the original PROFILE), between 0 and 1. delta_<output> is the patient minus WT. Patients
    that have not finished are 'pending', failed ones keep their error; neither enters a statistic.
    """
    sess = ensure_session(session_id)
    run = sess.get_run(cohort_run_id)
    results = R.load_results(run)
    outputs = results.outputs
    payload: dict = {
        "server": "PROFILE",
        "session_id": sess.session_id,
        "cohort_run_id": run.run_id,
        "state": results.state,
        "view": view,
        "wt_status": results.wt_status,
        "counts": _counts(results),
        "outputs": outputs,
        "wt": {o: _num(results.wt_value(o)) for o in outputs},
        "summary": [],
        "rows": [],
        "offset": 0,
        "limit": 0,
        "total_rows": len(results.frame),
        "sort_by": None,
        "descending": False,
        "trajectory": None,
        "notes": _state_notes(results),
    }
    counts = results.counts()
    head = (
        f"Cohort run {run.run_id} ({results.state}): {counts['ok']} finished, {counts['failed']} failed, "
        f"{counts['pending']} pending of {counts['total']}. Scores are P(output ON) at the last time point; "
        f"WT reference {results.wt_status}."
    )
    if view == "summary":
        summaries = R.summarize(results)
        payload["summary"] = [_statistics(s) for s in summaries]
        lines = [head, *_summary_text(summaries)]
        lines.append(
            "\nNEXT STEP: get_cohort_results(view='page', sort_by=<output>) for patient rows, plot_cohort() for "
            "figures, compare_groups() with a clinical table, export_cohort_results() for files."
        )
    elif view == "page":
        frame, total = R.page(results, offset=offset, limit=limit, sort_by=sort_by, descending=descending)
        rows = [_row(results, p) for p in frame.index]
        payload.update(rows=rows, offset=offset, limit=limit, total_rows=total, sort_by=sort_by, descending=descending)
        shown = (
            f"rows {offset + 1}-{offset + len(rows)} of {total}" if rows else f"no rows at offset {offset} (total {total})"
        )
        lines = [head, f"Sorted by {sort_by}{' (descending)' if descending else ''}; {shown}.", *_table_text(results, rows)]
        if offset + len(rows) < total:
            lines.append(f"\nNEXT STEP: call again with offset={offset + len(rows)} for more rows.")
    else:
        if patient_id is None:
            raise ValueError("view='patient' needs patient_id.")
        if patient_id not in results.frame.index:
            raise ValueError(
                f"{patient_id!r} is not a patient of run {run.run_id}. Look one up with "
                "get_cohort_results(view='page')."
            )
        row = _row(results, patient_id)
        payload.update(rows=[row], total_rows=1, limit=1)
        lines = [head, *_table_text(results, [row])]
        if row.error:
            lines.append(f"FAILED: {row.error}")
        record = results.records.get(patient_id)
        if record is not None and record["status"] == "ok":
            payload["trajectory"], message = _trajectory(results, record, patient_id)
            lines.append(message)
    lines.extend(f"NOTE: {note}" for note in payload["notes"])
    return structured_report("\n".join(lines), CohortResultsResult(**payload))


# ---------------------------------------------------------------------------
# compare_groups
# ---------------------------------------------------------------------------


@tool(
    title="Compare patient groups",
    annotations=_READ_ONLY_TOOL,
    structured_output=True,
)
@_session_locked
def compare_groups(
    group_column: NonEmptyString = Field(
        description="Column of the clinical CSV that holds the group, e.g. 'subtype' or 'stage'."
    ),
    cohort_run_id: NonEmptyString | None = Field(
        default=None, description="Run to analyse. Omit for the session's most recent run."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the run. Omit to use the active default session."
    ),
    clinical_path: NonEmptyString | None = Field(
        default=None, description="Path to the clinical CSV: header row, one row per patient."
    ),
    clinical_text: str | None = Field(
        default=None, description="Content of the clinical CSV, for hosts where this server cannot read your files."
    ),
    id_column: NonEmptyString | None = Field(
        default=None, description="Column with the patient ID. Default: the first column."
    ),
) -> Annotated[CallToolResult, GroupComparisonResult]:
    """Compare each output between groups of patients defined by a clinical column.

    Per group: n, mean, median, sd, min and max of the output; per output a non-parametric test across
    the groups: Mann-Whitney U for two groups, Kruskal-Wallis H for more (two-sided, p-values not adjusted
    for the number of outputs). Only finished patients take part; patients missing from the clinical table
    or without a group value are listed. At most 20 groups; a continuous column must be binned first.
    """
    sess = ensure_session(session_id)
    run = sess.get_run(cohort_run_id)
    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    clinical = _read_clinical(clinical_path, clinical_text, group_column, id_column, art_dir)
    results = R.load_results(run)
    comparison = R.compare_groups(results, clinical)
    grouping = comparison.grouping
    payload = GroupComparisonResult(
        server="PROFILE",
        session_id=sess.session_id,
        cohort_run_id=run.run_id,
        state=results.state,
        group_column=clinical.group_column,
        id_column=clinical.id_column,
        clinical_rows=clinical.rows,
        groups=[GroupSize(group=g, n=len(p)) for g, p in grouping.groups.items()],
        test=comparison.test_name,
        outputs=[
            OutputGroupComparison(
                output=item.output,
                wt=_num(item.wt),
                groups=[_group_stats(g, s) for g, s in item.per_group.items()],
                test=GroupTestSummary(
                    name=item.test.name, statistic=item.test.statistic, p_value=item.test.p_value, note=item.test.note
                ),
            )
            for item in comparison.outputs
        ],
        no_clinical_row=NameList.of(grouping.no_clinical_row),
        no_group_value=NameList.of(grouping.no_group),
        unfinished_patients=grouping.unfinished,
        clinical_rows_outside_cohort=grouping.clinical_rows_outside_cohort,
        warnings=comparison.warnings,
    )
    test_label = "Mann-Whitney U" if comparison.test_name == "mann_whitney_u" else "Kruskal-Wallis H"
    sizes = ", ".join(f"{g} (n={len(p)})" for g, p in grouping.groups.items())
    lines = [
        f"Cohort run {run.run_id}: {clinical.group_column!r} splits the finished patients into {sizes}. Test: {test_label}."
    ]
    for item in comparison.outputs:
        means = ", ".join(f"{g} {_fmt(s.mean)}" for g, s in item.per_group.items())
        verdict = f"p = {item.test.p_value:.3g}" if item.test.p_value is not None else f"no test ({item.test.note})"
        lines.append(f"{item.output}: mean by group: {means}; WT {_fmt(item.wt)}; {verdict}.")
    lines.extend(f"WARNING: {w}" for w in comparison.warnings)
    lines.append("\nNEXT STEP: plot_cohort(group_column=...) to see the groups.")
    return structured_report("\n".join(lines), payload)


# ---------------------------------------------------------------------------
# plot_cohort
# ---------------------------------------------------------------------------


@tool(
    title="Plot cohort results",
    annotations=_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def plot_cohort(
    kind: Annotated[
        Literal["distribution", "heatmap"],
        Field(
            description=(
                "'distribution': one panel per output, a histogram of the cohort or violins by group, with the WT "
                "value as a reference line. 'heatmap': patients by outputs (at most 200 patients), WT on top, "
                "rows grouped when a clinical table is given."
            )
        ),
    ],
    cohort_run_id: NonEmptyString | None = Field(
        default=None, description="Run to plot. Omit for the session's most recent run."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the run. Omit to use the active default session."
    ),
    outputs: list[NonEmptyString] | None = Field(
        default=None, max_length=10, description="Distribution only: a subset of the run's outputs. Default: all."
    ),
    patients: list[NonEmptyString] | None = Field(
        default=None, max_length=200, description="Heatmap only: a subset of finished patients (required above 200)."
    ),
    group_column: NonEmptyString | None = Field(
        default=None, description="Group by this column of the clinical CSV (needs clinical_path or clinical_text)."
    ),
    clinical_path: NonEmptyString | None = Field(default=None, description="Path to the clinical CSV."),
    clinical_text: str | None = Field(default=None, description="Content of the clinical CSV."),
    id_column: NonEmptyString | None = Field(
        default=None, description="Clinical column with the patient ID. Default: the first."
    ),
) -> Annotated[CallToolResult, CohortPlotResult]:
    """Draw the cohort results as a PNG (saved in the session's files and returned inline).

    Plots show finished patients only. Probabilities are on a fixed 0-1 scale so plots of different runs
    compare. With a clinical table, patients are grouped (at most 8 groups are drawn in the distribution plot).
    """
    sess = ensure_session(session_id)
    run = sess.get_run(cohort_run_id)
    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    results = R.load_results(run)
    grouping = None
    if group_column is not None:
        clinical = _read_clinical(clinical_path, clinical_text, group_column, id_column, art_dir)
        grouping = R.assign_groups(results, clinical)
        if not grouping.groups:
            raise ValueError(
                f"No finished patient has a value for {group_column!r}: check that the clinical patient IDs "
                "match the cohort's."
            )
    elif clinical_path or clinical_text:
        raise ValueError("A clinical table was given without group_column. Name the column to group by.")
    if kind == "distribution":
        if patients:
            raise ValueError("patients applies to the heatmap only.")
        figure = plots.plot_distribution(results, grouping, list(outputs) if outputs else None)
    else:
        if outputs:
            raise ValueError("outputs applies to the distribution plot only; the heatmap shows every output.")
        figure = plots.plot_heatmap(results, grouping, list(patients) if patients else None)
    digest = hashlib.sha256(figure.png).hexdigest()[:10]
    path = safe_artifact_path(art_dir, f"cohort_{run.run_id}_{kind}_{digest}.png")
    _write_bytes_atomic(path, figure.png)
    payload = CohortPlotResult(
        server="PROFILE",
        session_id=sess.session_id,
        cohort_run_id=run.run_id,
        kind=kind,
        outputs=figure.outputs,
        patients_plotted=figure.patients,
        groups=[GroupSize(group=g, n=n) for g, n in figure.groups.items()],
        image_file=artifact_file_summary(path, session_id=sess.session_id),
    )
    what = "heatmap" if kind == "heatmap" else "histograms" if grouping is None else "violins"
    text = f"Saved {what} of {figure.patients} finished patient(s) for {', '.join(figure.outputs)}: {path}"
    if figure.groups:
        text += f" Groups: {', '.join(f'{g} (n={n})' for g, n in figure.groups.items())}."
    return CallToolResult(
        content=[TextContent(type="text", text=text), Image(data=figure.png, format="png").to_image_content()],
        structured_content=payload.model_dump(mode="json"),
    )


# ---------------------------------------------------------------------------
# export_cohort_results
# ---------------------------------------------------------------------------


@tool(
    title="Export cohort results",
    annotations=_IDEMPOTENT_TOOL,
    structured_output=True,
)
@_session_locked
def export_cohort_results(
    format: Annotated[
        Literal["csv", "profile_txt"],
        Field(
            description=(
                "'csv': cohort_results.csv with the WT row first, a status column, one column per output and "
                "delta_<output> (patient minus WT); also the state-probability table when the run kept states. "
                "'profile_txt': the original PROFILE result file (tab-separated: n_profile, Patient_ID, Time, "
                "one column per output, TH) that the original R analysis scripts read."
            )
        ),
    ] = "csv",
    cohort_run_id: NonEmptyString | None = Field(
        default=None, description="Run to export. Omit for the session's most recent run."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session that started the run. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, CohortExportResult]:
    """Write the cohort results to files in the session's folder (made from the saved run, so repeatable).

    Works while a run is going or after a cancel: unfinished patients are 'pending' in the csv and absent
    from profile_txt (the original format has no line for a patient without a result).
    """
    sess = ensure_session(session_id)
    run = sess.get_run(cohort_run_id)
    art_dir = get_artifact_dir(_SERVER_ROOT, sess.session_id)
    results = R.load_results(run)
    files: list[Path] = []
    notes = _state_notes(results)
    without_line = 0
    if format == "csv":
        main = safe_artifact_path(art_dir, f"cohort_{run.run_id}_cohort_results.csv")
        rows = R.export_csv(results, main)
        files.append(main)
        if run.plan.keep_states:
            states = safe_artifact_path(art_dir, f"cohort_{run.run_id}_state_probabilities.csv")
            R.export_state_probabilities(results, states)
            files.append(states)
        else:
            notes.append(
                "No state-probability table: the run did not keep states (run_cohort(keep_states=true) stores them)."
            )
        notes.append(f"In the csv, '{RESERVED_ID}' is the reference row and delta_<output> = patient - WT.")
    else:
        main = safe_artifact_path(art_dir, f"cohort_{run.run_id}_profile_results.txt")
        rows = R.export_profile_txt(results, main)
        files.append(main)
        counts = results.counts()
        without_line = counts["failed"] + counts["pending"]
        notes.append(
            "As in the original, the WT line has n_profile 0 and patients are numbered 1..N in run order; "
            "Time is the last time point simulated."
        )
        if without_line:
            notes.append(f"{without_line} failed or pending patient(s) have no line.")
    payload = CohortExportResult(
        server="PROFILE",
        session_id=sess.session_id,
        cohort_run_id=run.run_id,
        format=format,
        rows=rows,
        files=[artifact_file_summary(f, session_id=sess.session_id) for f in files],
        patients_without_line=without_line,
        notes=notes,
    )
    lines = [f"Exported {rows} row(s) of run {run.run_id} ({results.state}) as {format}:"]
    lines.extend(f"  {f}" for f in files)
    lines.extend(f"NOTE: {n}" for n in notes)
    return structured_report("\n".join(lines), payload)
