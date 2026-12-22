"""The rules engine (spec 12): raw variants and rules in, a profile and its reasons out.

``build_mutant_profile`` (spec 11) stays the faithful port of the original. This
module is the editable counterpart: it reads the same files, but applies a list
of :class:`~.rules.Rule` and keeps the rule behind every call.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .model import LoadedModel
from .omics import (
    PROTEIN_CHANGE_COLUMNS,
    TRUNCATING,
    _checked,
    _comment_lines,
    _read,
    _require,
    copy_number_table,
    read_drivers,
    read_oncokb,
    read_symbols,
)
from .profiles import GeneMapping, Profile, RawTable, build_profile
from .rules import Rule

_MUTATION_COLUMNS = ("Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification")


@dataclass(frozen=True)
class Interpretation:
    profile: Profile
    calls: pd.DataFrame  # one row per candidate call: patient, gene, rule_id, tier, value, applied
    warnings: list[str]
    gene_table: pd.DataFrame  # patients x genes, 0/1/NaN, before the genes are aggregated to nodes


def _matches(
    rule: Rule, frame: pd.DataFrame, roles: dict[str, set[str]], listed: pd.Series, change: pd.Series | None
) -> pd.Series:
    hit = pd.Series(True, index=frame.index)
    variant = frame["Variant_Classification"].fillna("").str.strip()
    if rule.genes:
        hit &= frame["gene"].isin(rule.genes)
    if rule.variant_classes:
        hit &= variant.isin(rule.variant_classes)
    if rule.except_variant_classes:
        hit &= ~variant.isin(rule.except_variant_classes)
    if rule.protein_changes:
        hit &= change.isin({item.removeprefix("p.") for item in rule.protein_changes})
    if rule.predictions:
        predicted = pd.Series(False, index=frame.index)
        for item in rule.predictions:
            column, word = item.split(":")
            if column in frame:
                predicted |= frame[column].str.contains(word, regex=False, na=False).astype(bool)
        hit &= predicted
    if rule.driver_role is not None:
        hit &= frame["gene"].isin(roles[rule.driver_role]) & ~listed
    return hit


ONCOKB_MATCHING = ("exact", "with_general_entries")


def _calls(rows: pd.DataFrame, rule_id: str | pd.Series, tier: int, value: pd.Series) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "record": rows.index,
            "patient": rows["sample"].to_numpy(),
            "gene": rows["gene"].to_numpy(),
            "rule_id": rule_id if isinstance(rule_id, str) else rule_id.to_numpy(),
            "tier": tier,
            "value": value.to_numpy(dtype=float),
        }
    )


def _oncokb_calls(
    frame: pd.DataFrame, protein: str, oncokb: dict[str, str], *, general: bool
) -> tuple[pd.DataFrame, pd.Series]:
    """Tier 1 calls: Loss gives 0, Gain gives 1 (Gain wins).

    An exact ``GENE_CHANGE`` entry is looked up first. With ``general``, a variant with no
    exact entry falls back to the gene's ``Truncating Mutations`` entry (truncating
    variants) and then to its ``Oncogenic Mutations`` entry (any variant but a silent one).
    Also returns which variants OncoKB covers, whether or not they gave a call.
    """
    change = frame[protein].fillna("NA").str.strip()
    if protein == "HGVSp_Short":
        change = change.str.removeprefix("p.")
    effect = (frame["gene"] + "_" + change).map(oncokb).astype("object")
    source = pd.Series("oncokb", index=frame.index)
    if general:
        variant = frame["Variant_Classification"].fillna("").str.strip()
        for entry, rule_id, eligible in (
            ("Truncating Mutations", "oncokb_truncating", variant.isin(TRUNCATING)),
            ("Oncogenic Mutations", "oncokb_oncogenic", variant != "Silent"),
        ):
            wider = (frame["gene"] + "_" + entry).map(oncokb).astype("object").where(eligible)
            use = effect.isna() & wider.notna()
            effect = effect.where(~use, wider)
            source = source.where(~use, rule_id)
    value = pd.Series(float("nan"), index=frame.index)
    for word, number in (("Loss", 0.0), ("Gain", 1.0)):
        value[effect.str.contains(word, regex=False, na=False).astype(bool)] = number
    decided = value.notna()
    return _calls(frame[decided], source[decided], 1, value[decided]), effect.notna()


def _mutation_calls(
    mutations_path, rules, genes, *, oncokb, oncokb_matching, drivers, sample_id_length
) -> tuple[pd.DataFrame, list[str], list[str], list[str]]:
    """Calls from a MAF file: ``(calls, patients, genes seen, warnings)``.

    Tier 1 is judged variant by variant: a Tier 2 rule only fills the variants Tier 1 has
    no call for. Across the variants of one patient and gene, 0 beats 1, as in the original.
    """
    file = _checked(mutations_path, "mutations_path")
    frame = _read(file, "mutations_path", skiprows=_comment_lines(file), dtype=str)
    _require(frame, _MUTATION_COLUMNS, "The mutation file")
    protein = next((c for c in PROTEIN_CHANGE_COLUMNS if c in frame.columns), None)
    if oncokb is not None and protein is None:
        raise ValueError(
            f"The mutation file has no protein change column ({' or '.join(PROTEIN_CHANGE_COLUMNS)}), "
            "which the OncoKB table is matched on."
        )
    frame = frame.dropna(subset=["Hugo_Symbol", "Tumor_Sample_Barcode"])
    samples = frame["Tumor_Sample_Barcode"].str.strip()
    if sample_id_length is not None:
        samples = samples.str.slice(0, sample_id_length)
    frame = frame.assign(sample=samples, gene=frame["Hugo_Symbol"].str.strip())
    patients = sorted(set(frame["sample"]))
    frame = frame[frame["gene"].isin(genes)]

    change = None
    if protein is not None:
        change = frame[protein].fillna("").str.strip().str.removeprefix("p.")
    pieces = []
    listed = pd.Series(False, index=frame.index)
    if oncokb is not None:
        tier1, listed = _oncokb_calls(frame, protein, oncokb, general=oncokb_matching == "with_general_entries")
        pieces.append(tier1)
    roles = {"oncogene": drivers[0], "tumour_suppressor": drivers[1]} if drivers else {}
    warnings: list[str] = []
    for rule in rules:
        if not rule.applies or rule.copy_number is not None:
            continue
        if rule.driver_role is not None and drivers is None:
            warnings.append(f"Rule {rule.id!r} needs a driver table (drivers_path) and made no calls without one.")
            continue
        if rule.protein_changes and change is None:
            warnings.append(
                f"Rule {rule.id!r} needs a protein change column ({' or '.join(PROTEIN_CHANGE_COLUMNS)}) "
                "and made no calls without one."
            )
            continue
        hit = frame[_matches(rule, frame, roles, listed, change)]
        pieces.append(_calls(hit, rule.id, 2, pd.Series(float(rule.value), index=hit.index)))
    calls = pd.concat(pieces, ignore_index=True) if pieces else _calls(frame.iloc[0:0], "", 2, pd.Series(dtype=float))

    decided = set(calls.loc[calls["tier"] == 1, "record"])
    calls["applied"] = (calls["tier"] == 1) | ~calls["record"].isin(decided)
    return calls, patients, sorted(set(frame["gene"])), warnings


def _copy_number_calls(
    cna_path, symbols_path, rules, genes, *, oncokb, oncokb_matching
) -> tuple[pd.DataFrame, list[str], list[str], list[str]]:
    """Calls from a GISTIC matrix: ``(calls, patients, genes seen, warnings)``; ``applied`` is set later.

    Only +2 and -2 give a call, as in the original. The reader is the original's, so symbols
    and genes with several lines are handled identically.
    """
    symbols = read_symbols(symbols_path) if symbols_path is not None else None
    table, warnings = copy_number_table(cna_path, genes, symbols=symbols)
    long = (
        table.rename_axis(index="patient", columns="gene")
        .reset_index()
        .melt(id_vars="patient", var_name="gene", value_name="gistic")
        .dropna(subset=["gistic"])
    )
    long["level"] = np.where(long["gistic"] == 1.0, 2, -2)  # the reader gives 1 for +2 and 0 for -2

    pieces = []
    if oncokb is not None and oncokb_matching == "with_general_entries":
        for level, entry, rule_id in ((2, "Amplification", "oncokb_amplification"), (-2, "Deletion", "oncokb_deletion")):
            rows = long[long["level"] == level]
            effect = (rows["gene"] + "_" + entry).map(oncokb).astype("object")
            value = pd.Series(np.nan, index=rows.index)
            for word, number in (("Loss", 0.0), ("Gain", 1.0)):
                value[effect.str.contains(word, regex=False, na=False).astype(bool)] = number
            rows = rows[value.notna()]
            pieces.append(_copy_number_rows(rows, rule_id, 1, value[value.notna()]))
    for rule in rules:
        if not rule.applies or rule.copy_number is None:
            continue
        rows = long[long["level"] == rule.copy_number]
        if rule.genes:
            rows = rows[rows["gene"].isin(rule.genes)]
        pieces.append(_copy_number_rows(rows, rule.id, 2, pd.Series(float(rule.value), index=rows.index)))
    columns = ["record", "patient", "gene", "rule_id", "tier", "value"]
    calls = pd.concat(pieces, ignore_index=True) if pieces else pd.DataFrame(columns=columns)
    return calls, sorted(table.index), sorted(table.columns), warnings


def _no_values() -> pd.Series:
    """An empty (patient, gene) -> value series, so that concatenation keeps the index names."""
    return pd.Series(dtype=float, index=pd.MultiIndex.from_arrays([[], []], names=["patient", "gene"]))


def _copy_number_rows(rows: pd.DataFrame, rule_id: str, tier: int, value: pd.Series) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "record": np.nan,
            "patient": rows["patient"].to_numpy(),
            "gene": rows["gene"].to_numpy(),
            "rule_id": rule_id,
            "tier": tier,
            "value": value.to_numpy(dtype=float),
        }
    )


def interpret(
    model: LoadedModel,
    *,
    rules: Sequence[Rule],
    mutations_path: str | Path | None = None,
    cna_path: str | Path | None = None,
    mapping: GeneMapping | None = None,
    oncokb_path: str | Path | None = None,
    oncokb_matching: str = "with_general_entries",
    drivers_path: str | Path | None = None,
    symbols_path: str | Path | None = None,
    sample_id_length: int | None = None,
    name: str = "interpreted",
) -> Interpretation:
    """Build a ``mutants`` profile on the model's nodes by applying ``rules`` to a MAF file,
    a discrete copy-number matrix, or both.

    ``oncokb_matching="exact"`` reproduces the original, which only matches exact protein
    changes and has no OncoKB copy-number calls; the default also uses the table's general
    entries. Per patient and gene, the order is: a value from a mutation (Tier 1 first, then
    Tier 2), then a Tier 1 copy-number call, then a Tier 2 copy-number call. A mutation value
    always beats copy number, as in the original.
    """
    if oncokb_matching not in ONCOKB_MATCHING:
        raise ValueError(f"oncokb_matching must be one of {', '.join(ONCOKB_MATCHING)}; got {oncokb_matching!r}.")
    if mutations_path is None and cna_path is None:
        raise ValueError("Provide mutations_path, cna_path, or both.")
    genes = mapping.genes if mapping else set(model.nodes)
    oncokb = read_oncokb(oncokb_path) if oncokb_path is not None else None
    drivers = read_drivers(drivers_path) if drivers_path is not None else None

    warnings: list[str] = []
    mutation_calls = copy_calls = None
    if mutations_path is not None:
        mutation_calls, mutation_patients, mutation_genes, notes = _mutation_calls(
            mutations_path, rules, genes, oncokb=oncokb, oncokb_matching=oncokb_matching,
            drivers=drivers, sample_id_length=sample_id_length,
        )
        warnings += notes
    if cna_path is not None:
        copy_calls, copy_patients, copy_genes, notes = _copy_number_calls(
            cna_path, symbols_path, rules, genes, oncokb=oncokb, oncokb_matching=oncokb_matching
        )
        warnings += notes

    if mutation_calls is not None and copy_calls is not None:
        patients = sorted(set(mutation_patients) & set(copy_patients))
        if not patients:
            raise ValueError(
                "No patient is in both files. Sample IDs look like "
                f"{mutation_patients[:2]} (mutations) and {copy_patients[:2]} (copy number). "
                "TCGA mutation barcodes need sample_id_length=15."
            )
        columns = sorted(set(mutation_genes) | set(copy_genes))
    elif mutation_calls is not None:
        patients, columns = mutation_patients, mutation_genes
    else:
        patients, columns = copy_patients, copy_genes

    by_mutation = _no_values()
    if mutation_calls is not None:
        by_mutation = mutation_calls[mutation_calls["applied"]].groupby(["patient", "gene"])["value"].min()
    by_copy = _no_values()
    if copy_calls is not None and not copy_calls.empty:
        pair = pd.MultiIndex.from_arrays([copy_calls["patient"], copy_calls["gene"]])
        blocked = pair.isin(by_mutation.index)  # a mutation value beats copy number
        tier1 = pair[(copy_calls["tier"] == 1).to_numpy() & ~blocked]
        copy_calls["applied"] = ~blocked & ((copy_calls["tier"] == 1) | ~pair.isin(tier1))
        by_copy = copy_calls[copy_calls["applied"]].groupby(["patient", "gene"])["value"].min()
    elif copy_calls is not None:
        copy_calls["applied"] = pd.Series(dtype=bool)

    pieces = [c for c in (mutation_calls, copy_calls) if c is not None]
    calls = pd.concat(pieces, ignore_index=True)
    called = pd.concat([by_mutation, by_copy])
    table = called.unstack("gene").reindex(index=patients, columns=columns).astype(float)
    raw = RawTable(
        patients=[str(p) for p in table.index],
        columns=[str(c) for c in table.columns],
        values=table.to_numpy(dtype=float),
    )
    return Interpretation(profile=build_profile(name, "mutants", raw, model, mapping), calls=calls, warnings=warnings, gene_table=table)
