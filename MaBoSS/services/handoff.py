"""Portable MaBoSS handoff metadata helpers."""

from dataclasses import dataclass, field

from mcp_biomodelling_servers.handoff import (
    HandoffArtifact,
    NeKoToMaBoSSHandoffManifest,
    handoff_artifact,
    handoff_parameters,
    load_handoff_manifest,
    maboss_package_version,
)

__all__ = ["NeKoAncestry", "handoff_parameters", "maboss_package_version", "neko_ancestry"]


@dataclass
class NeKoAncestry:
    """What a MaBoSS export inherits from the NeKo handoff the session imported."""

    parent_manifest: NeKoToMaBoSSHandoffManifest | None = None
    parent_manifest_file: HandoffArtifact | None = None
    lineage: list = field(default_factory=list)
    biological_context: str | None = None
    renamed_nodes: list[str] = field(default_factory=list)
    node_renames: dict[str, str] = field(default_factory=dict)
    duplicate_rules_removed: list[str] = field(default_factory=list)

    @property
    def source_ancestry(self) -> list:
        return (self.parent_manifest.source_ancestry or []) if self.parent_manifest else []


def neko_ancestry(manifest_path: str | None) -> NeKoAncestry:
    """Verify the session's upstream NeKo manifest and return what it hands down."""
    if manifest_path is None:
        return NeKoAncestry()
    parent = load_handoff_manifest(manifest_path, expected_handoff_type="neko-to-maboss", verify_artifacts=True)
    if not isinstance(parent, NeKoToMaBoSSHandoffManifest):
        raise ValueError("The session's upstream handoff is not a NeKo manifest.")
    return NeKoAncestry(
        parent_manifest=parent,
        parent_manifest_file=handoff_artifact(
            manifest_path, server="NeKo", session_id=parent.source.session_id, role="parent_manifest"
        ),
        lineage=[parent.source],
        biological_context=parent.biological_context,
        renamed_nodes=list(parent.network.renamed_nodes),
        node_renames=dict(parent.network.node_renames),
        duplicate_rules_removed=list(parent.network.duplicate_rules_removed),
    )
