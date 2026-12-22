"""Interpretation rules for the agent (spec 12): open a workspace, list rules.

The agent can look at rules and, in the same module, propose one and preview it. It cannot
accept a rule: acceptance is the user's (WB-5).
"""
import logging
from typing import Annotated

from mcp.types import CallToolResult
from pydantic import Field

from mcp_biomodelling_servers.structured_outputs import structured_report

from ..app import tool
from ..contracts import IDEMPOTENT, READ_ONLY, NonEmptyString
from ..locking import session_locked
from ..outputs import (
    NAME_LIST_LIMIT,
    NameList,
    RuleEntry,
    RuleListResult,
    WorkspaceResult,
)
from ..services.interpret import ONCOKB_MATCHING
from ..services.rules import Rule
from ..services.workspace import open_workspace as _open_workspace
from ..session_manager import ensure_session

logger = logging.getLogger(__name__)


def rule_entry(rule: Rule) -> RuleEntry:
    return RuleEntry(
        id=rule.id,
        name=rule.name,
        author=rule.author,
        status=rule.status,
        enabled=rule.enabled,
        value=rule.value,
        genes=NameList.of(list(rule.genes)),
        variant_classes=NameList.of(list(rule.variant_classes)),
        except_variant_classes=NameList.of(list(rule.except_variant_classes)),
        protein_changes=NameList.of(list(rule.protein_changes)),
        predictions=list(rule.predictions),
        driver_role=rule.driver_role,
        copy_number=rule.copy_number,
        request=rule.request,
    )


def _describe(rule: Rule) -> str:
    conditions = [
        f"{label}={', '.join(items)}"
        for label, items in (
            ("genes", rule.genes), ("classes", rule.variant_classes), ("not classes", rule.except_variant_classes),
            ("changes", rule.protein_changes), ("predicted", rule.predictions),
        )
        if items
    ]
    if rule.driver_role:
        conditions.append(f"driver={rule.driver_role}")
    if rule.copy_number is not None:
        conditions.append(f"copy number {rule.copy_number:+d}")
    state = "pending" if rule.status == "pending" else ("on" if rule.enabled else "off")
    return f"- {rule.id} [{state}, {rule.author}] sets {rule.value}: {rule.name} ({'; '.join(conditions) or 'any variant'})"


@tool(title="Open a workspace of interpretation rules", annotations=IDEMPOTENT, structured_output=True)
@session_locked
def open_workspace(
    path: NonEmptyString = Field(
        description=(
            "Folder for this work: rules.yaml, the record of accepted rules, and the saved data paths. Created "
            "with the ready-made rules (all switched off) when it is new."
        ),
    ),
    mutations_path: NonEmptyString | None = Field(
        default=None, description="Mutation file (MAF) the rules read. Saved for later previews."
    ),
    cna_path: NonEmptyString | None = Field(
        default=None, description="Discrete (GISTIC) copy-number matrix. Saved for later previews."
    ),
    mapping_path: NonEmptyString | None = Field(
        default=None,
        description="Gene-to-node mapping ('Node<TAB>GENE1,GENE2'). Omit only if node names are gene symbols.",
    ),
    oncokb_path: NonEmptyString | None = Field(
        default=None, description="Optional OncoKB annotated-variants table (Tier 1), supplied under its licence."
    ),
    drivers_path: NonEmptyString | None = Field(
        default=None, description="Optional cancer-driver table, needed by the driver rules."
    ),
    symbols_path: NonEmptyString | None = Field(
        default=None, description="Optional HGNC table to update old gene symbols of the copy-number file."
    ),
    oncokb_matching: Annotated[str, Field(description=f"One of: {', '.join(ONCOKB_MATCHING)}.")] | None = None,
    sample_id_length: int | None = Field(
        default=None, ge=1, description="Cut mutation sample IDs to this length (15 for TCGA barcodes)."
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session to open the workspace in. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, WorkspaceResult]:
    """Open (or create) the folder that holds the interpretation rules and the data they run on.

    Inputs given here are saved and reused by every preview; inputs left out keep their saved
    value. Reopening a folder keeps its rules. A new folder starts with the ready-made rules,
    all switched off and accepted.
    """
    sess = ensure_session(session_id)
    workspace = _open_workspace(
        path, mutations_path=mutations_path, cna_path=cna_path, mapping_path=mapping_path,
        oncokb_path=oncokb_path, drivers_path=drivers_path, symbols_path=symbols_path,
        oncokb_matching=oncokb_matching, sample_id_length=sample_id_length,
    )
    sess.set_workspace(workspace)
    rules = workspace.rules()
    pending = sum(rule.status == "pending" for rule in rules)
    logger.info("PROFILE workspace opened: %s (%d rules)", workspace.path, len(rules))
    report = WorkspaceResult(
        server="PROFILE",
        session_id=sess.session_id,
        path=str(workspace.path),
        rules_file=str(workspace.rules_path),
        rule_count=len(rules),
        pending_count=pending,
        inputs={key: value for key, value in workspace.inputs.items() if value is not None},
    )
    lines = [f"Workspace {workspace.path} open: {len(rules)} rule(s), {pending} pending."]
    if "mutations_path" not in workspace.inputs and "cna_path" not in workspace.inputs:
        lines.append("WARNING: no mutations_path or cna_path saved yet; previews need one.")
    lines.append("\nNEXT STEP: call list_rules(), then propose_rule() or preview_rules().")
    return structured_report("\n".join(lines), report)


@tool(title="List the interpretation rules", annotations=READ_ONLY, structured_output=True)
@session_locked
def list_rules(
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the workspace. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, RuleListResult]:
    """List the rules of the open workspace with their status.

    A rule is 'active' once the user accepted it and 'pending' until then (new or changed rules
    start pending); only active rules that are switched on are run.
    """
    sess = ensure_session(session_id)
    workspace = sess.require_workspace()
    rules = workspace.rules()
    active = [rule for rule in rules if rule.status == "active"]
    report = RuleListResult(
        server="PROFILE",
        session_id=sess.session_id,
        rules_file=str(workspace.rules_path),
        total=len(rules),
        active=len(active),
        pending=len(rules) - len(active),
        switched_on=sum(rule.enabled for rule in active),
        rules=[rule_entry(rule) for rule in rules[:NAME_LIST_LIMIT]],
        truncated=len(rules) > NAME_LIST_LIMIT,
    )
    lines = [f"{report.total} rule(s): {report.active} active ({report.switched_on} on), {report.pending} pending."]
    lines += [_describe(rule) for rule in rules[:NAME_LIST_LIMIT]]
    return structured_report("\n".join(lines), report)
