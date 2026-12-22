"""A workspace: the folder holding the interpretation rules and the data they run on (spec 12, RN-1).

This is the part of the workspace the rules tools need: ``rules.yaml``, its record of
accepted rules, and the paths of the data files, saved in ``workspace.json`` so that every
preview reads the same inputs. Run records and replay come with M2.
"""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from .interpret import ONCOKB_MATCHING
from .profiles import GeneMapping, read_mapping
from .rules import Rule, load_rules, ready_made_rules, save_rules

FILE_INPUTS = (
    "mutations_path", "cna_path", "mapping_path", "oncokb_path", "drivers_path", "symbols_path",
)
SETTINGS_FILE = "workspace.json"
RULES_FILE = "rules.yaml"


@dataclass(frozen=True)
class Workspace:
    path: Path
    inputs: dict  # saved paths (absolute) and settings

    @property
    def rules_path(self) -> Path:
        return self.path / RULES_FILE

    def rules(self) -> list[Rule]:
        return load_rules(self.rules_path)

    def mapping(self) -> GeneMapping | None:
        given = self.inputs.get("mapping_path")
        return read_mapping(given) if given else None

    def data_files(self) -> dict:
        """The arguments of :func:`~.interpret.interpret` that come from the saved inputs."""
        keys = ("mutations_path", "cna_path", "oncokb_path", "drivers_path", "symbols_path",
                "oncokb_matching", "sample_id_length")
        return {key: self.inputs[key] for key in keys if self.inputs.get(key) is not None}


def propose_rule(workspace: Workspace, rule: Rule) -> Rule:
    """Add ``rule`` to the workspace's rules file. It loads as pending until the user accepts it.

    An existing rule is never replaced: a different rule needs a new id.
    """
    existing = workspace.rules()
    if any(other.id == rule.id for other in existing):
        raise ValueError(
            f"A rule with id {rule.id!r} already exists. Propose a different id: an existing rule is "
            "never replaced or edited here."
        )
    save_rules(workspace.rules_path, [*existing, rule])
    return next(other for other in workspace.rules() if other.id == rule.id)


def open_workspace(
    path: str | Path,
    *,
    mutations_path: str | Path | None = None,
    cna_path: str | Path | None = None,
    mapping_path: str | Path | None = None,
    oncokb_path: str | Path | None = None,
    drivers_path: str | Path | None = None,
    symbols_path: str | Path | None = None,
    oncokb_matching: str | None = None,
    sample_id_length: int | None = None,
) -> Workspace:
    """Open a folder as a workspace, creating it (with the ready-made rules) when it is new.

    Inputs given here replace the saved ones; the others are kept.
    """
    folder = Path(path).expanduser().resolve()
    if folder.exists() and not folder.is_dir():
        raise ValueError(f"{str(path)!r} exists and is not a folder.")
    given: dict = {}
    for name, value in (
        ("mutations_path", mutations_path), ("cna_path", cna_path), ("mapping_path", mapping_path),
        ("oncokb_path", oncokb_path), ("drivers_path", drivers_path), ("symbols_path", symbols_path),
    ):
        if value is None:
            continue
        file = Path(value).expanduser()
        if not file.is_file():
            raise ValueError(f"{name} {str(value)!r} is not a readable file.")
        given[name] = str(file.resolve())
    if oncokb_matching is not None:
        if oncokb_matching not in ONCOKB_MATCHING:
            raise ValueError(f"oncokb_matching must be one of {', '.join(ONCOKB_MATCHING)}; got {oncokb_matching!r}.")
        given["oncokb_matching"] = oncokb_matching
    if sample_id_length is not None:
        given["sample_id_length"] = sample_id_length

    settings = folder / SETTINGS_FILE
    saved: dict = {}
    if settings.exists():
        try:
            saved = dict(json.loads(settings.read_text(encoding="utf-8"))["inputs"])
        except (ValueError, KeyError, TypeError) as exc:
            raise ValueError(f"{settings} is not a workspace settings file: {exc}") from exc
    inputs = {**saved, **given}

    folder.mkdir(parents=True, exist_ok=True)
    settings.write_text(json.dumps({"inputs": inputs}, indent=2, sort_keys=True), encoding="utf-8")
    if not (folder / RULES_FILE).exists():
        save_rules(folder / RULES_FILE, ready_made_rules())
    return Workspace(path=folder, inputs=inputs)
