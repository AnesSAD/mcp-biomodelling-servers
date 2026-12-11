"""Mutant profiles from mutation and copy-number files (spec 11, step 1).

A port of the mutation and CNA code of the original notebooks
(``Scripts/Profiles/Fumia_*_profiles.Rmd``, commit ``87db279``). Each source is
turned into a patients x genes table of 0, 1 and missing; the two are merged per
gene, and only then mapped to model nodes by :func:`~.profiles.build_profile`.

The OncoKB and cancer-driver tables are the user's: none is shipped.
"""
from __future__ import annotations

import csv
from collections.abc import Collection
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .model import LoadedModel
from .profiles import (
    MAX_COLUMNS,
    MAX_PATIENTS,
    GeneMapping,
    Profile,
    RawTable,
    build_profile,
)

MAX_FILE_BYTES = 500 * 1024 * 1024
TRUNCATING = frozenset(
    {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site", "Translation_Start_Site"}
)
DRIVER_Q_VALUE = 0.1
PROTEIN_CHANGE_COLUMNS = ("MA:protein.change", "HGVSp_Short")
_MUTATION_COLUMNS = ("Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification")
_NA = ["", "NA"]


@dataclass(frozen=True)
class MutationCounts:
    """What became of the mutation records of the model's genes."""

    records: int
    truncating: int  # 0 because the variant truncates the protein
    oncokb: int  # value taken from OncoKB
    driver: int  # value inferred from the gene's driver role
    unassigned: int
    conflicts: int  # patient-gene pairs with both 0 and 1 (0 kept)


@dataclass(frozen=True)
class CopyNumberCounts:
    """GISTIC calls of the model's genes."""

    amplifications: int
    deep_deletions: int
    used: int  # calls that gave a value: patient in the result and gene without a mutation value


@dataclass(frozen=True)
class MutantProfile:
    profile: Profile
    sources: list[str]
    mutation_patients: int | None
    cna_patients: int | None
    only_in_mutations: list[str]
    only_in_cna: list[str]
    mutations: MutationCounts | None
    copy_number: CopyNumberCounts | None
    protein_change_column: str | None
    tables_not_supplied: list[str]
    warnings: list[str] = field(default_factory=list)


# ---------------------------------------------------------------------------
# Reading the files
# ---------------------------------------------------------------------------


def _checked(path: str | Path, label: str, *, limit: int | None = None) -> Path:
    limit = MAX_FILE_BYTES if limit is None else limit
    file = Path(path)
    if not file.is_file():
        raise ValueError(f"{label} {str(path)!r} is not a readable file.")
    if file.stat().st_size > limit:
        raise ValueError(f"{label} is larger than {limit // (1024 * 1024)} MB.")
    return file


def _read(file: Path, label: str, *, sep: str = "\t", skiprows: int = 0, **options) -> pd.DataFrame:
    try:
        return pd.read_csv(
            file, sep=sep, skiprows=skiprows, keep_default_na=False, na_values=_NA,
            encoding="utf-8-sig", low_memory=False, **options,
        )
    except (UnicodeDecodeError, pd.errors.ParserError, pd.errors.EmptyDataError, csv.Error) as exc:
        raise ValueError(f"{label} {file} could not be read as a delimited text file: {exc}") from exc


def _require(frame: pd.DataFrame, columns: tuple[str, ...], label: str) -> None:
    missing = [c for c in columns if c not in frame.columns]
    if missing:
        raise ValueError(f"{label} has no column {', '.join(map(repr, missing))}.")


def _comment_lines(file: Path) -> int:
    """Leading ``#`` lines of a cBioPortal file (version, sequenced samples)."""
    count = 0
    with file.open(encoding="utf-8-sig", errors="replace") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            count += 1
    return count


def read_oncokb(path: str | Path) -> dict[str, str]:
    """``GENE_ALTERATION`` -> mutation effect, from an OncoKB annotated-variants table."""
    frame = _read(_checked(path, "oncokb_path"), "oncokb_path", dtype=str, quoting=csv.QUOTE_NONE)
    _require(frame, ("Gene", "Alteration", "Mutation Effect"), "The OncoKB table")
    effects: dict[str, str] = {}
    for gene, alteration, effect in frame[["Gene", "Alteration", "Mutation Effect"]].fillna("").itertuples(index=False):
        effects.setdefault(f"{gene}_{alteration}", effect)  # the first line wins, as in the original
    return effects


def read_drivers(path: str | Path) -> tuple[set[str], set[str]]:
    """Return ``(oncogenes, tumour suppressors)`` from a 20/20+ table (``;``-separated)."""
    file = _checked(path, "drivers_path")
    wanted = ("gene", "oncogene q-value", "tsg q-value")
    with file.open(encoding="utf-8-sig", errors="replace") as handle:
        first = [handle.readline() for _ in range(5)]
    skip = next(
        (i for i, line in enumerate(first) if set(wanted) <= {c.strip() for c in line.split(";")}), None
    )
    if skip is None:
        raise ValueError(f"The driver table needs a ';'-separated header with the columns {', '.join(wanted)}.")
    frame = _read(file, "drivers_path", sep=";", skiprows=skip, dtype=str)
    selected = {
        column: set(frame.loc[pd.to_numeric(frame[column], errors="coerce") <= DRIVER_Q_VALUE, "gene"].dropna())
        for column in wanted[1:]
    }
    return selected["oncogene q-value"], selected["tsg q-value"]


def read_symbols(path: str | Path) -> dict[str, str]:
    """Entrez gene ID -> approved HUGO symbol."""
    frame = _read(_checked(path, "symbols_path"), "symbols_path", dtype=str, quoting=csv.QUOTE_NONE)
    _require(frame, ("Approved Symbol", "Entrez Gene ID"), "The symbol table")
    symbols: dict[str, str] = {}
    for symbol, entrez in frame.dropna()[["Approved Symbol", "Entrez Gene ID"]].itertuples(index=False):
        symbols.setdefault(entrez, symbol)
    return symbols


# ---------------------------------------------------------------------------
# Mutations -> patients x genes
# ---------------------------------------------------------------------------


def mutation_table(
    path: str | Path,
    genes: Collection[str],
    *,
    oncokb: dict[str, str] | None = None,
    drivers: tuple[set[str], set[str]] | None = None,
    sample_id_length: int | None = None,
) -> tuple[pd.DataFrame, MutationCounts, str | None, list[str]]:
    """Return ``(table, counts, protein change column, warnings)`` from a MAF file.

    Rows are every sample of the file, with or without a mutation in ``genes``;
    columns are the ``genes`` that the file mentions.
    """
    file = _checked(path, "mutations_path")
    skip = _comment_lines(file)
    header = _read(file, "mutations_path", skiprows=skip, nrows=0).columns
    protein = next((c for c in PROTEIN_CHANGE_COLUMNS if c in header), None)
    predictions = [c for c in ("SIFT", "PolyPhen") if c in header]
    usecols = [c for c in (*_MUTATION_COLUMNS, protein, *predictions) if c in header]
    frame = _read(file, "mutations_path", skiprows=skip, dtype=str, usecols=usecols)
    _require(frame, _MUTATION_COLUMNS, "The mutation file")

    warnings: list[str] = []
    if oncokb is not None:
        if protein is None:
            raise ValueError(
                f"The mutation file has no protein change column ({' or '.join(PROTEIN_CHANGE_COLUMNS)}), "
                "which the OncoKB table is matched on."
            )
        if protein == "HGVSp_Short":
            warnings.append(
                "Protein changes were read from 'HGVSp_Short' (without 'p.'); the original uses 'MA:protein.change'."
            )
    if drivers is not None and len(predictions) < 2:
        missing = " and ".join(c for c in ("SIFT", "PolyPhen") if c not in header)
        warnings.append(
            f"The mutation file has no {missing} column: fewer mutations can be assigned from the driver table."
        )

    frame = frame.dropna(subset=["Hugo_Symbol", "Tumor_Sample_Barcode"])
    samples = frame["Tumor_Sample_Barcode"].str.strip()
    if sample_id_length is not None:
        samples = samples.str.slice(0, sample_id_length)
    frame = frame.assign(sample=samples, gene=frame["Hugo_Symbol"].str.strip())
    patients = sorted(set(frame["sample"]))
    frame = frame[frame["gene"].isin(set(genes))]

    variant = frame["Variant_Classification"].fillna("").str.strip()
    truncating = variant.isin(TRUNCATING)
    value = pd.Series(np.where(truncating, 0.0, np.nan), index=frame.index)
    rule = pd.Series(np.where(truncating, "truncating", "none"), index=frame.index)

    listed = pd.Series(False, index=frame.index)
    if oncokb is not None:
        change = frame[protein].fillna("NA").str.strip()
        if protein == "HGVSp_Short":
            change = change.str.removeprefix("p.")
        effect = (frame["gene"] + "_" + change).map(oncokb)
        listed = effect.notna()
        for word, number in (("Loss", 0.0), ("Gain", 1.0)):  # "Gain" is tested first in the original
            decided = effect.str.contains(word, regex=False, na=False).astype(bool)
            value[decided] = number
            rule[decided] = "oncokb"

    if drivers is not None:
        oncogenes, suppressors = drivers
        predicted = pd.Series(False, index=frame.index)
        for column, word in (("SIFT", "deleterious"), ("PolyPhen", "damaging")):
            if column in frame:
                predicted |= frame[column].str.contains(word, regex=False, na=False).astype(bool)
        # Only variants that no earlier rule touched: not truncating, silent or listed in OncoKB.
        open_ = predicted & ~truncating & (variant != "Silent") & ~listed
        for role, number in ((oncogenes, 1.0), (suppressors, 0.0)):  # a suppressor wins
            decided = open_ & frame["gene"].isin(role)
            value[decided] = number
            rule[decided] = "driver"

    assigned = frame.assign(value=value)
    both = assigned.groupby(["sample", "gene"])["value"].agg(["min", "max"])  # 0 beats 1, any value beats none
    table = (
        both["min"].unstack("gene")
        .reindex(index=patients, columns=sorted(set(assigned["gene"])))
        .astype(float)
    )
    counts = MutationCounts(
        records=len(assigned),
        truncating=int((rule == "truncating").sum()),
        oncokb=int((rule == "oncokb").sum()),
        driver=int((rule == "driver").sum()),
        unassigned=int(value.isna().sum()),
        conflicts=int(((both["min"] == 0) & (both["max"] == 1)).sum()),
    )
    return table, counts, protein, warnings


# ---------------------------------------------------------------------------
# Copy number -> patients x genes
# ---------------------------------------------------------------------------


def copy_number_table(
    path: str | Path, genes: Collection[str], *, symbols: dict[str, str] | None = None
) -> tuple[pd.DataFrame, list[str]]:
    """Return ``(table, warnings)`` from a discrete (GISTIC) copy-number matrix.

    Only +2 (amplification, 1) and -2 (deep deletion, 0) give a value.
    """
    file = _checked(path, "cna_path")
    frame = _read(file, "cna_path", skiprows=_comment_lines(file), dtype={"Hugo_Symbol": str, "Entrez_Gene_Id": str})
    _require(frame, ("Hugo_Symbol",), "The copy-number file")
    names = frame["Hugo_Symbol"].str.strip()
    warnings: list[str] = []
    if "Entrez_Gene_Id" in frame:
        entrez = frame["Entrez_Gene_Id"]
        if symbols is not None:
            unique = ~entrez.duplicated(keep=False)
            names = entrez.where(unique).map(symbols).fillna(names)
    elif symbols is not None:
        warnings.append("The symbol table was not used: the copy-number file has no Entrez_Gene_Id column.")

    samples = [
        c for c in frame.columns
        if c not in ("Hugo_Symbol", "Entrez_Gene_Id", "Cytoband") and not str(c).startswith("Unnamed:")
    ]
    if not samples:
        raise ValueError("The copy-number file has no sample column.")

    wanted = names.isin(set(genes))
    repeated = sorted(set(names[wanted & names.duplicated(keep=False)]))
    if repeated:
        warnings.append(
            f"{len(repeated)} gene(s) have several lines in the copy-number file and were left out "
            f"(e.g. {', '.join(repeated[:3])}), as in the original."
        )
    wanted &= ~names.isin(repeated)

    calls = frame.loc[wanted, samples].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float).T
    values = np.where(calls == 2, 1.0, np.where(calls == -2, 0.0, np.nan))
    table = pd.DataFrame(values, index=samples, columns=list(names[wanted]))
    return table.sort_index().sort_index(axis=1), warnings


# ---------------------------------------------------------------------------
# The profile
# ---------------------------------------------------------------------------


def build_mutant_profile(
    name: str,
    model: LoadedModel,
    *,
    mutations_path: str | Path | None = None,
    cna_path: str | Path | None = None,
    mapping: GeneMapping | None = None,
    oncokb_path: str | Path | None = None,
    drivers_path: str | Path | None = None,
    symbols_path: str | Path | None = None,
    sample_id_length: int | None = None,
) -> MutantProfile:
    """Build a ``mutants`` profile on the model's nodes from mutations and/or copy number."""
    if mutations_path is None and cna_path is None:
        raise ValueError("Provide mutations_path, cna_path, or both.")
    genes = mapping.genes if mapping else set(model.nodes)
    warnings: list[str] = []
    missing_tables: list[str] = []
    mutations: pd.DataFrame | None = None
    copies: pd.DataFrame | None = None
    counts: MutationCounts | None = None
    protein: str | None = None

    if mutations_path is not None:
        oncokb = read_oncokb(oncokb_path) if oncokb_path is not None else None
        drivers = read_drivers(drivers_path) if drivers_path is not None else None
        missing_tables = [
            label for label, table in (("oncokb", oncokb), ("drivers", drivers)) if table is None
        ]
        mutations, counts, protein, notes = mutation_table(
            mutations_path, genes, oncokb=oncokb, drivers=drivers, sample_id_length=sample_id_length
        )
        warnings += notes
        if missing_tables:
            warnings.append(
                f"No {' and no '.join(missing_tables)} table: {counts.unassigned} of {counts.records} mutation "
                "record(s) of the model's genes have no value."
            )
    if cna_path is not None:
        symbols = read_symbols(symbols_path) if symbols_path is not None else None
        copies, notes = copy_number_table(cna_path, genes, symbols=symbols)
        warnings += notes

    only_mutations: list[str] = []
    only_cna: list[str] = []
    used = 0
    if mutations is not None and copies is not None:
        common = sorted(set(mutations.index) & set(copies.index))
        if not common:
            raise ValueError(
                "No patient is in both files. Sample IDs look like "
                f"{list(mutations.index[:2])} (mutations) and {list(copies.index[:2])} (copy number). "
                "TCGA mutation barcodes need sample_id_length=15."
            )
        only_mutations = sorted(set(mutations.index) - set(copies.index))
        only_cna = sorted(set(copies.index) - set(mutations.index))
        columns = sorted(set(mutations.columns) | set(copies.columns))
        first = mutations.reindex(index=common, columns=columns)
        second = copies.reindex(index=common, columns=columns)
        combined = first.fillna(second)  # the mutation wins over the copy number
        used = int((first.isna() & second.notna()).to_numpy().sum())
    elif mutations is not None:
        combined = mutations
    else:
        assert copies is not None  # at least one of the two files was given
        combined = copies
        used = int(copies.notna().to_numpy().sum())

    if combined.shape[1] == 0:
        raise ValueError(
            "No gene of the model appears in the files. "
            + ("Check the mapping." if mapping else "Node names are not gene symbols: give mapping_path.")
        )
    if len(combined) > MAX_PATIENTS or combined.shape[1] > MAX_COLUMNS:
        raise ValueError(
            f"{len(combined)} patients x {combined.shape[1]} genes exceeds the limit of "
            f"{MAX_PATIENTS} patients and {MAX_COLUMNS} columns."
        )
    table = RawTable(
        patients=[str(p) for p in combined.index],
        columns=[str(c) for c in combined.columns],
        values=combined.to_numpy(dtype=float),
    )
    profile = build_profile(name, "mutants", table, model, mapping)

    return MutantProfile(
        profile=profile,
        sources=[label for label, table in (("mutations", mutations), ("cna", copies)) if table is not None],
        mutation_patients=None if mutations is None else len(mutations),
        cna_patients=None if copies is None else len(copies),
        only_in_mutations=only_mutations,
        only_in_cna=only_cna,
        mutations=counts,
        copy_number=None if copies is None else CopyNumberCounts(
            amplifications=int((copies == 1).to_numpy().sum()),
            deep_deletions=int((copies == 0).to_numpy().sum()),
            used=used,
        ),
        protein_change_column=protein,
        tables_not_supplied=missing_tables,
        warnings=[*warnings, *profile.warnings],
    )


def write_profile_csv(profile: Profile, path: Path) -> None:
    """Write the node table in the original's format (R ``write.csv``)."""
    with path.open("w", encoding="utf-8", newline="") as handle:
        handle.write(",".join(['""', *(f'"{node}"' for node in profile.nodes)]) + "\n")
        for patient, row in zip(profile.patients, profile.frame.to_numpy(dtype=float), strict=True):
            quoted = patient.replace('"', '""')
            handle.write(",".join([f'"{quoted}"', *(_csv_number(v) for v in row)]) + "\n")


def _csv_number(value: float) -> str:
    """As R's ``write.csv``: NA, integers without a decimal point, else 15 significant digits."""
    if np.isnan(value):
        return "NA"
    if value == int(value):
        return str(int(value))
    return f"{value:.15g}"
