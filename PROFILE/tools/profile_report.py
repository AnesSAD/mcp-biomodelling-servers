"""The validation report of a loaded profile, shared by the tools that create or show one."""
from ..outputs import (
    CoverageSummary,
    IgnoredColumn,
    MappingSummary,
    NameList,
    UnknownColumn,
)
from ..services.model import LoadedModel
from ..services.profiles import Profile

MAX_REPORTED_COLUMNS = 100


def summary(profile: Profile) -> dict:
    return {
        "name": profile.name,
        "kind": profile.kind,
        "profile_hash": profile.content_hash,
        "patient_count": len(profile.frame),
        "node_count": profile.frame.shape[1],
        "source_column_count": profile.source_column_count,
        "aggregation": profile.aggregation,
        "ignored_column_count": len(profile.ignored_columns),
        "zero_coverage_patient_count": len(profile.zero_coverage_patients),
    }


def coverage_report(profile: Profile) -> CoverageSummary:
    counts = profile.coverage
    return CoverageSummary(
        minimum=int(counts.min()),
        median=float(counts.median()),
        maximum=int(counts.max()),
        zero_coverage_patients=NameList.of(profile.zero_coverage_patients),
    )


def coverage_line(report: CoverageSummary) -> str:
    return (
        f"Coverage per patient (values that change the model): min {report.minimum}, "
        f"median {report.median:g}, max {report.maximum}."
    )


def mapping_summary(profile: Profile) -> MappingSummary | None:
    report = profile.mapping
    if report is None:
        return None
    return MappingSummary(
        mapped_nodes=report.mapped_nodes,
        nodes_not_in_model=NameList.of(report.nodes_not_in_model),
        nodes_without_profile_genes=NameList.of(report.nodes_without_profile_genes),
        nodes_with_missing_genes=NameList.of(report.nodes_with_missing_genes),
    )


def load_fields(profile: Profile, session_id: str, model: LoadedModel) -> dict:
    """The fields of ``ProfileLoadResult`` for a profile that was just added to a session."""
    return {
        **summary(profile),
        "server": "PROFILE",
        "session_id": session_id,
        "model_revision": model.revision,
        "columns": NameList.of(profile.nodes),
        "unknown_column_total": len(profile.unknown_columns),
        "unknown_columns": [
            UnknownColumn(column=column, suggestions=suggestions)
            for column, suggestions in list(profile.unknown_columns.items())[:MAX_REPORTED_COLUMNS]
        ],
        "ignored_columns": [
            IgnoredColumn(column=column, reason=reason)
            for column, reason in list(profile.ignored_columns.items())[:MAX_REPORTED_COLUMNS]
        ],
        "coverage": coverage_report(profile),
        "mapping": mapping_summary(profile),
        "warnings": profile.warnings,
    }
