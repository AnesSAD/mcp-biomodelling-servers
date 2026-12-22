"""Interpretation rules (spec 12): a condition on variants plus the value it sets.

A rule is data, never code: the engine only ever executes these fields. Rules live in
``rules.yaml``. A rule is **active** only once it has been accepted: acceptance is recorded
in a sidecar file as a digest of what the rule does, so a rule added or changed by editing
the YAML loads as **pending** (RU-8). This is a guard against accidents, not a security
boundary.
"""
from __future__ import annotations

import difflib
import hashlib
import json
from dataclasses import dataclass, replace
from pathlib import Path

import yaml

from .omics import TRUNCATING

PREDICTIONS = ("SIFT:deleterious", "PolyPhen:damaging")
DRIVER_ROLES = ("oncogene", "tumour_suppressor")
COPY_NUMBER_LEVELS = (2, -2)
AUTHORS = ("user", "agent", "builtin")


@dataclass(frozen=True)
class Rule:
    """One Tier 2 interpretation rule. Blank fields match anything.

    A rule with a ``copy_number`` level applies to copy-number calls and never to variants.
    A rule with a ``driver_role`` is never applied to a variant that OncoKB lists
    (even one without a Gain or Loss), as in the original.
    """

    id: str
    name: str
    value: int  # the call the rule sets: 0 or 1
    genes: tuple[str, ...] = ()
    variant_classes: tuple[str, ...] = ()
    except_variant_classes: tuple[str, ...] = ()
    protein_changes: tuple[str, ...] = ()  # exact changes, e.g. "V600E"; the "p." prefix does not matter
    predictions: tuple[str, ...] = ()  # "SIFT:deleterious", "PolyPhen:damaging": any one matches
    driver_role: str | None = None  # "oncogene" or "tumour_suppressor", from a driver table
    copy_number: int | None = None  # GISTIC level (2 or -2): the rule then reads copy number, not variants
    enabled: bool = False
    author: str = "user"
    request: str = ""  # the plain-language sentence the rule came from
    status: str = "active"  # "active" or "pending"; derived on load, never trusted from the file

    @property
    def applies(self) -> bool:
        """Switched on and accepted: the only rules the engine runs."""
        return self.enabled and self.status == "active"


def ready_made_rules() -> list[Rule]:
    """The non-OncoKB steps of ``build_mutant_profile``, as rules, all switched off."""
    return [
        Rule(
            id="truncating",
            name="Truncating variants give 0",
            value=0,
            variant_classes=tuple(sorted(TRUNCATING)),
            author="builtin",
        ),
        Rule(
            id="driver_oncogene",
            name="Predicted-damaging variants in oncogenes give 1",
            value=1,
            except_variant_classes=(*sorted(TRUNCATING), "Silent"),
            predictions=PREDICTIONS,
            driver_role="oncogene",
            author="builtin",
        ),
        Rule(
            id="driver_suppressor",
            name="Predicted-damaging variants in tumour suppressors give 0",
            value=0,
            except_variant_classes=(*sorted(TRUNCATING), "Silent"),
            predictions=PREDICTIONS,
            driver_role="tumour_suppressor",
            author="builtin",
        ),
        Rule(id="amplification", name="Amplifications (GISTIC +2) give 1", value=1, copy_number=2, author="builtin"),
        Rule(id="deep_deletion", name="Deep deletions (GISTIC -2) give 0", value=0, copy_number=-2, author="builtin"),
    ]


# ---------------------------------------------------------------------------
# What a rule does, and whether it was accepted
# ---------------------------------------------------------------------------


def rule_digest(rule: Rule) -> str:
    """A fingerprint of what the rule does. The name, request and on/off switch are left out."""
    effect = {
        "value": rule.value,
        "genes": sorted(rule.genes),
        "variant_classes": sorted(rule.variant_classes),
        "except_variant_classes": sorted(rule.except_variant_classes),
        "protein_changes": sorted(rule.protein_changes),
        "predictions": sorted(rule.predictions),
        "driver_role": rule.driver_role,
        "copy_number": rule.copy_number,
    }
    return hashlib.sha256(json.dumps(effect, sort_keys=True).encode()).hexdigest()


def _accepted_path(path: Path) -> Path:
    return path.with_name(f"{path.stem}.accepted.json")


def _read_accepted(path: Path) -> dict[str, str]:
    file = _accepted_path(path)
    if not file.exists():
        return {}
    try:
        return dict(json.loads(file.read_text(encoding="utf-8"))["accepted"])
    except (ValueError, KeyError, TypeError) as exc:
        raise ValueError(f"{file} is not a record of accepted rules: {exc}") from exc


def describe_rule(rule: Rule) -> str:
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


# ---------------------------------------------------------------------------
# Reading and checking
# ---------------------------------------------------------------------------

_FILE_FIELDS = (
    "id", "name", "value", "genes", "variant_classes", "except_variant_classes", "protein_changes",
    "predictions", "driver_role", "copy_number", "enabled", "author", "request",
)
_IGNORED_FIELDS = ("status", "tier")  # read, never trusted
_LIST_FIELDS = ("genes", "variant_classes", "except_variant_classes", "protein_changes", "predictions")


def _strings(rule_id: str, field: str, value) -> tuple[str, ...]:
    if not isinstance(value, list) or not all(isinstance(item, str) for item in value):
        raise ValueError(f"Rule {rule_id!r}: {field} must be a list of text values.")
    return tuple(item.strip() for item in value)


def _check(rule: Rule) -> None:
    where = f"Rule {rule.id!r}"
    if isinstance(rule.value, bool) or rule.value not in (0, 1):
        raise ValueError(f"{where}: value must be 0 or 1 (got {rule.value!r}).")
    if rule.author not in AUTHORS:
        raise ValueError(f"{where}: author must be one of {', '.join(AUTHORS)} (got {rule.author!r}).")
    for item in rule.predictions:
        if item not in PREDICTIONS:
            raise ValueError(f"{where}: predictions must be among {', '.join(PREDICTIONS)} (got {item!r}).")
    if rule.driver_role is not None and rule.driver_role not in DRIVER_ROLES:
        raise ValueError(f"{where}: driver_role must be {' or '.join(DRIVER_ROLES)} (got {rule.driver_role!r}).")
    if rule.copy_number is not None:
        if rule.copy_number not in COPY_NUMBER_LEVELS:
            raise ValueError(f"{where}: copy_number must be 2 or -2 (got {rule.copy_number!r}).")
        if (
            rule.variant_classes or rule.except_variant_classes or rule.protein_changes
            or rule.predictions or rule.driver_role
        ):
            raise ValueError(
                f"{where}: a copy-number rule reads copy number, so variant_classes, "
                "except_variant_classes, protein_changes, predictions and driver_role do not apply."
            )


def _rule_from_mapping(item, position: int) -> Rule:
    if not isinstance(item, dict):
        raise ValueError(f"Rule {position} of the list must be a mapping of fields, not {item!r}.")
    rule_id = str(item.get("id", f"#{position}"))
    for key in item:
        if key not in (*_FILE_FIELDS, *_IGNORED_FIELDS):
            hint = difflib.get_close_matches(str(key), _FILE_FIELDS, n=1)
            suggestion = f" (did you mean {hint[0]!r}?)" if hint else ""
            raise ValueError(f"Rule {rule_id!r}: unknown field {key!r}{suggestion}.")
    if item.get("tier", 2) != 2:
        raise ValueError(f"Rule {rule_id!r}: Tier 1 is OncoKB's, not a rule. Rules are Tier 2.")
    for required in ("id", "name"):
        if required not in item:
            raise ValueError(f"Rule {position} of the list has no {required}.")
    if "value" not in item:
        raise ValueError(f"Rule {rule_id!r} has no value (0 or 1).")
    fields = {key: item[key] for key in _FILE_FIELDS if key in item}
    for field in _LIST_FIELDS:
        if field in fields:
            fields[field] = _strings(rule_id, field, fields[field])
    if "enabled" in fields and not isinstance(fields["enabled"], bool):
        raise ValueError(f"Rule {rule_id!r}: enabled must be true or false.")
    fields["id"], fields["name"] = str(fields["id"]), str(fields["name"])
    rule = Rule(**fields)
    _check(rule)
    return rule


def _read_rules(path: Path) -> list[Rule]:
    try:
        document = yaml.safe_load(path.read_text(encoding="utf-8"))
    except yaml.YAMLError as exc:
        raise ValueError(f"{path} is not valid YAML: {exc}") from exc
    if not isinstance(document, dict):
        raise ValueError(f"{path} must hold a 'rules' list.")
    for key in document:
        if key != "rules":
            raise ValueError(f"{path} has an unknown top-level key {key!r}; only 'rules' is allowed.")
    items = document.get("rules")
    if not isinstance(items, list):
        raise ValueError(f"{path} must hold a 'rules' list.")
    rules = [_rule_from_mapping(item, position) for position, item in enumerate(items, start=1)]
    ids = [rule.id for rule in rules]
    for rule_id in dict.fromkeys(ids):
        if ids.count(rule_id) > 1:
            raise ValueError(f"Rule id {rule_id!r} appears twice in {path}.")
    return rules


def load_rules(path: str | Path) -> list[Rule]:
    """The rules of ``path`` with their status: accepted ones are active, all others pending.

    Without a file, the ready-made rules (all switched off) are returned.
    """
    path = Path(path)
    if not path.exists():
        return ready_made_rules()
    accepted = _read_accepted(path)
    shipped = {rule_digest(rule) for rule in ready_made_rules()}
    loaded = []
    for rule in _read_rules(path):
        digest = rule_digest(rule)
        known = accepted.get(rule.id) == digest or (rule.author == "builtin" and digest in shipped)
        loaded.append(replace(rule, status="active" if known else "pending"))
    return loaded


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

class _Dumper(yaml.SafeDumper):
    """Every rule is a block of fields; a short list of plain values stays on one line."""


_Dumper.add_representer(
    dict, lambda dumper, data: dumper.represent_mapping("tag:yaml.org,2002:map", data, flow_style=False)
)
_Dumper.add_representer(
    list,
    lambda dumper, data: dumper.represent_sequence(
        "tag:yaml.org,2002:seq", data, flow_style=not any(isinstance(item, (dict, list)) for item in data)
    ),
)

_HEADER = """\
# PROFILE interpretation rules (spec 12). Edit freely: blank conditions match anything.
# A new rule, or one whose conditions or value you change, loads as pending until it is
# accepted in the workbench. Switching a rule on or off needs no new acceptance.
"""


def _as_mapping(rule: Rule) -> dict:
    item: dict = {"id": rule.id, "name": rule.name, "author": rule.author, "enabled": rule.enabled}
    if rule.request:
        item["request"] = rule.request
    item["value"] = rule.value
    for field in _LIST_FIELDS:
        if getattr(rule, field):
            item[field] = list(getattr(rule, field))
    for field in ("driver_role", "copy_number"):
        if getattr(rule, field) is not None:
            item[field] = getattr(rule, field)
    return item


def save_rules(path: str | Path, rules: list[Rule]) -> None:
    """Write the rules as readable YAML. This never accepts anything: see :func:`accept_rules`."""
    ids = [rule.id for rule in rules]
    for rule in rules:
        _check(rule)
        if ids.count(rule.id) > 1:
            raise ValueError(f"Rule id {rule.id!r} appears twice.")
    body = yaml.dump(
        {"rules": [_as_mapping(rule) for rule in rules]}, Dumper=_Dumper, sort_keys=False, allow_unicode=True
    )
    Path(path).write_text(_HEADER + body, encoding="utf-8")


def accept_rules(path: str | Path, rule_ids: list[str]) -> None:
    """Record that the user accepted these rules as they are written now."""
    path = Path(path)
    current = {rule.id: rule for rule in _read_rules(path)}
    for rule_id in rule_ids:
        if rule_id not in current:
            raise ValueError(f"There is no rule {rule_id!r} in {path} (rules: {', '.join(current) or 'none'}).")
    accepted = _read_accepted(path)
    accepted.update({rule_id: rule_digest(current[rule_id]) for rule_id in rule_ids})
    _accepted_path(path).write_text(json.dumps({"accepted": accepted}, indent=2, sort_keys=True), encoding="utf-8")
