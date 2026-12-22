"""Interpretation rules for the agent (spec 12): open a workspace, list rules.

The agent can look at rules and, in the same module, propose one and preview it. It cannot
accept a rule: acceptance is the user's (WB-5).
"""
import logging
from dataclasses import replace
from typing import Annotated, Literal

from mcp.types import CallToolResult
from pydantic import Field

from mcp_biomodelling_servers.structured_outputs import structured_report

from ..app import tool
from ..contracts import IDEMPOTENT, NON_IDEMPOTENT, READ_ONLY, NonEmptyString
from ..locking import session_locked
from ..outputs import (
    NAME_LIST_LIMIT,
    ChangeRow,
    DisagreementRow,
    NameList,
    RuleEntry,
    RuleListResult,
    RulePreviewResult,
    RuleProposalResult,
    WorkspaceResult,
)
from ..services.interpret import ONCOKB_MATCHING
from ..services.preview import preview_rule_change
from ..services.rules import Rule
from ..services.rules import describe_rule as _describe
from ..services.workspace import open_workspace as _open_workspace
from ..services.workspace import propose_rule as _propose_rule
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
    oncokb_matching: NonEmptyString | None = Field(
        default=None,
        description=(
            f"How OncoKB entries are matched: {', '.join(ONCOKB_MATCHING)}. 'exact' reproduces the original "
            "PROFILE (exact protein changes only); the default also uses the table's general entries."
        ),
    ),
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


RuleId = Annotated[
    str,
    Field(
        pattern=r"^[a-z0-9][a-z0-9_]{0,63}$",
        description="Short id: lowercase letters, digits and '_', starting with a letter or digit. Must be unused.",
    ),
]
Names = Annotated[list[NonEmptyString], Field(max_length=NAME_LIST_LIMIT)]


@tool(title="Propose an interpretation rule", annotations=NON_IDEMPOTENT, structured_output=True)
@session_locked
def propose_rule(
    id: RuleId,  # noqa: A002  (the rule's id, as in rules.yaml)
    name: Annotated[str, Field(min_length=1, max_length=200, pattern=r".*\S.*", description="What the rule says.")],
    value: Annotated[Literal[0, 1], Field(description="The call the rule sets: 0 (loss) or 1 (gain).")],
    request: Annotated[
        str,
        Field(
            min_length=1, max_length=1000, pattern=r".*\S.*",
            description="The user's own words that led to this rule, kept next to it so they can check it.",
        ),
    ],
    genes: Names | None = Field(default=None, description="HUGO gene symbols the rule applies to. Omit for any gene."),
    variant_classes: Names | None = Field(
        default=None, description="MAF variant classes, e.g. ['Nonsense_Mutation']. Omit for any class."
    ),
    except_variant_classes: Names | None = Field(
        default=None, description="Variant classes the rule must not apply to, e.g. ['Silent']."
    ),
    protein_changes: Names | None = Field(
        default=None, description="Exact protein changes, e.g. ['V600E']; a leading 'p.' does not matter."
    ),
    predictions: Annotated[list[Literal["SIFT:deleterious", "PolyPhen:damaging"]], Field(max_length=2)] | None = Field(
        default=None, description="Predictor calls; the rule applies when any one holds."
    ),
    driver_role: Literal["oncogene", "tumour_suppressor"] | None = Field(
        default=None, description="Apply only to genes with this role in the workspace's driver table."
    ),
    copy_number: Literal[2, -2] | None = Field(
        default=None,
        description="GISTIC level: 2 (amplification) or -2 (deep deletion). Makes it a copy-number rule.",
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the workspace. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, RuleProposalResult]:
    """Propose a rule that turns variants (or copy number) into a 0 or 1 call. The user decides.

    A proposed rule is stored as 'pending': it does nothing until the user accepts it, and you
    cannot accept it. Fill the fields from the user's request; blank fields match anything and a
    list matches when any item does. If the request cannot be written with these fields, say which
    part cannot and propose the nearest thing instead of approximating silently. A rule with
    copy_number (2 amplification, -2 deep deletion) reads copy number only and takes no variant
    fields. An existing rule is never replaced: use a new id. Use preview_rules to see its effect.
    """
    sess = ensure_session(session_id)
    workspace = sess.require_workspace()
    rule = _propose_rule(
        workspace,
        Rule(
            id=id, name=name.strip(), value=value, request=request.strip(),
            genes=tuple(genes or ()), variant_classes=tuple(variant_classes or ()),
            except_variant_classes=tuple(except_variant_classes or ()), protein_changes=tuple(protein_changes or ()),
            predictions=tuple(predictions or ()), driver_role=driver_role, copy_number=copy_number,
            enabled=True, author="agent", status="pending",
        ),
    )
    accept = f"mcp-profile-server accept --workspace {workspace.path} {rule.id}"
    report = RuleProposalResult(
        server="PROFILE", session_id=sess.session_id, rule=rule_entry(rule),
        rules_file=str(workspace.rules_path), accept_command=accept,
    )
    text = "\n".join([
        f"Rule {rule.id!r} proposed and stored as PENDING: it does nothing until the user accepts it.",
        _describe(rule),
        f"To accept it the user runs: {accept}",
        "\nNEXT STEP: call preview_rules(rule_id=" + repr(rule.id) + ") to show what it would change.",
    ])
    return structured_report(text, report)


def _shown(value: float) -> str:
    return "NA" if value != value else f"{value:g}"  # NaN is the only value not equal to itself


@tool(title="Preview what a rule would change", annotations=READ_ONLY, structured_output=True)
@session_locked
def preview_rules(
    rule_id: Annotated[str, Field(min_length=1, description="The rule to preview (see list_rules).")],
    enabled: bool | None = Field(
        default=None,
        description=(
            "Omit to preview the rule as if it were accepted and switched on. True or False previews "
            "switching it on or off."
        ),
    ),
    session_id: NonEmptyString | None = Field(
        default=None, description="Session holding the model and workspace. Omit to use the active default session."
    ),
) -> Annotated[CallToolResult, RulePreviewResult]:
    """Show what one rule would change in the profile, before anything is simulated.

    Builds the profile with and without the rule, from the data files saved in the workspace, and
    reports the calls it makes, the patients and nodes whose value changes, and the nodes that
    stay missing because their genes disagree (a 0 next to a 1): the usual reason a correct rule
    seems to do nothing. A pending rule is previewed as if the user had accepted it; the preview
    never accepts, saves or simulates anything. Needs a loaded model and a workspace with data files.
    """
    sess = ensure_session(session_id)
    workspace = sess.require_workspace()
    model = sess.require_model()
    files = workspace.data_files()
    if "mutations_path" not in files and "cna_path" not in files:
        raise ValueError(
            "The workspace has no mutations_path or cna_path saved. Call open_workspace(path, "
            "mutations_path=...) first."
        )
    rules = workspace.rules()
    target = next((rule for rule in rules if rule.id == rule_id), None)
    if target is None:
        raise ValueError(f"No rule {rule_id!r} in the workspace (rules: {', '.join(rule.id for rule in rules)}).")
    pending = target.status == "pending"
    switched = True if enabled is None else enabled
    assumes = ("accepted and " if pending else "") + f"switched {'on' if switched else 'off'}"
    if target.status == "active" and target.enabled == switched:
        assumes = f"already active and {'on' if switched else 'off'}: nothing changes"
    preview = preview_rule_change(
        model, rules, replace(target, status="active", enabled=switched), mapping=workspace.mapping(), **files
    )

    node_changes = [
        ChangeRow(patient=row.patient, node=row.node, before=_shown(row.before), after=_shown(row.after))
        for row in preview.node_changes.itertuples()
    ]
    stays_na = [
        DisagreementRow(patient=row.patient, node=row.node, genes=row.genes)
        for row in preview.stays_na.itertuples()
    ]
    report = RulePreviewResult(
        server="PROFILE", session_id=sess.session_id, rule_id=rule_id, assumes=assumes,
        calls=preview.calls, applied=preview.applied, overridden=preview.overridden,
        patients=NameList.of(preview.patients), nodes=NameList.of(preview.nodes),
        node_change_total=len(node_changes), node_changes=node_changes[:NAME_LIST_LIMIT],
        stays_na_total=len(stays_na), stays_na=stays_na[:NAME_LIST_LIMIT],
    )
    lines = [f"Rule {rule_id!r} previewed as {assumes}."]
    lines.append(
        f"It makes {preview.calls} call(s): {preview.applied} used, {preview.overridden} beaten by Tier 1 "
        "or by a mutation value."
    )
    if preview.calls == 0:
        lines.append("It makes no calls on this data: check its genes, classes, protein changes and the data files.")
    lines.append(
        f"It would change {len(node_changes)} node value(s) in {report.patients.total} patient(s)"
        + (f" (nodes: {', '.join(report.nodes.names[:10])})." if node_changes else ".")
    )
    if stays_na:
        lines.append(
            f"{len(stays_na)} node value(s) stay missing because their genes disagree, e.g. "
            f"{stays_na[0].patient} {stays_na[0].node}: {stays_na[0].genes}."
        )
    lines.append("Nothing was simulated, accepted or saved.")
    return structured_report("\n".join(lines), report)
