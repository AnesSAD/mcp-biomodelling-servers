"""Look up directed interactions in OmniPath and SIGNOR and judge their sign.

Both databases are queried through the clients NeKo itself builds networks from,
and signs are read the way NeKo reads them (consensus first). A database that
cannot be reached is reported as unavailable, never as "not found".
"""

from __future__ import annotations

import logging
import re
from collections.abc import Iterable
from dataclasses import dataclass, field
from threading import Lock
from typing import Any

import pandas as pd

logger = logging.getLogger(__name__)

DATABASES = ("omnipath", "signor")
_OMNIPATH_CHUNK = 100
_signor_lock = Lock()
_signor_table: pd.DataFrame | None = None


@dataclass(frozen=True)
class Record:
    """What one database says about one directed pair."""

    database: str
    sign: str  # stimulation, inhibition, bimodal, form complex or undefined
    resources: tuple[str, ...] = ()
    pmids: tuple[str, ...] = ()
    direct: bool | None = None


@dataclass
class PairReport:
    source: str
    target: str
    records: list[Record] = field(default_factory=list)
    reverse: list[Record] = field(default_factory=list)
    unavailable: list[str] = field(default_factory=list)

    def pmids(self) -> list[str]:
        return list(dict.fromkeys(p for record in self.records for p in record.pmids))


@dataclass
class LookupCache:
    """Rows already fetched in one session."""

    omnipath: dict[str, pd.DataFrame] = field(default_factory=dict)  # by partner ID


def query_omnipath(identifiers: list[str]) -> pd.DataFrame:
    """Post-translational interactions that touch any of *identifiers*."""
    import omnipath as op

    return op.interactions.PostTranslational.get(
        partners=identifiers, genesymbols=True,
        fields=["sources", "references", "curation_effort"],
    )


def query_signor() -> pd.DataFrame:
    """NeKo's managed SIGNOR table, loaded once per process."""
    global _signor_table
    with _signor_lock:
        if _signor_table is None:
            from neko.inputs import signor

            _signor_table = signor().interactions
        return _signor_table


def _flag(row: Any, name: str) -> bool:
    value = row.get(name)
    return bool(value) if value is not None and not pd.isna(value) else False


def row_sign(row: Any) -> str:
    """The sign NeKo would give this row: consensus first, then the raw flags."""
    for prefix in ("consensus_", "is_"):
        stimulation, inhibition = _flag(row, f"{prefix}stimulation"), _flag(row, f"{prefix}inhibition")
        if stimulation and inhibition:
            return "bimodal"
        if stimulation:
            return "stimulation"
        if inhibition:
            return "inhibition"
    return "form complex" if _flag(row, "form_complex") else "undefined"


def parse_pmids(value: Any) -> list[str]:
    """PMIDs from "123; 456" (SIGNOR) or "Resource:123;Other:456" (OmniPath)."""
    if value is None or (not isinstance(value, str) and pd.isna(value)):
        return []
    found = (token.rsplit(":", 1)[-1].strip() for token in re.split(r"[;,|]", str(value)))
    return list(dict.fromkeys(p for p in found if re.fullmatch(r"[1-9][0-9]{0,15}", p)))


def _resources(value: Any) -> list[str]:
    if value is None or (not isinstance(value, str) and pd.isna(value)):
        return []
    return list(dict.fromkeys(t.strip() for t in str(value).split(";") if t.strip()))


def _record(database: str, rows: pd.DataFrame) -> Record:
    signs = {row_sign(row) for _, row in rows.iterrows()} - {"undefined"}
    if {"stimulation", "inhibition"} <= signs or "bimodal" in signs:
        sign = "bimodal"
    else:
        sign = sorted(signs, key=lambda s: s == "form complex")[0] if signs else "undefined"
    resources: list[str] = []
    pmids: list[str] = []
    direct = None
    for _, row in rows.iterrows():
        # SIGNOR's "sources" are its own record IDs, not resource names.
        if database == "omnipath":
            resources += _resources(row.get("sources"))
        pmids += parse_pmids(row.get("references"))
        if "is_direct" in rows.columns and not pd.isna(row.get("is_direct")):
            direct = bool(direct) or bool(row.get("is_direct"))
    return Record(
        database=database, sign=sign,
        resources=tuple(dict.fromkeys(resources)) or (("SIGNOR",) if database == "signor" else ()),
        pmids=tuple(dict.fromkeys(pmids)), direct=direct,
    )


def _omnipath_rows(identifiers: Iterable[str], cache: LookupCache) -> pd.DataFrame:
    wanted = sorted(set(identifiers))
    missing = [i for i in wanted if i not in cache.omnipath]
    for start in range(0, len(missing), _OMNIPATH_CHUNK):
        chunk = missing[start:start + _OMNIPATH_CHUNK]
        table = query_omnipath(chunk)
        for identifier in chunk:
            cache.omnipath[identifier] = table[
                (table["source"] == identifier) | (table["target"] == identifier)
            ]
    frames = [cache.omnipath[i] for i in wanted]
    if not frames:
        return pd.DataFrame(columns=["source", "target"])
    table = pd.concat(frames)
    # A row between two queried partners is stored under both.
    return table.drop_duplicates()


def _load(database: str, identifiers: set[str], cache: LookupCache) -> pd.DataFrame | None:
    try:
        if database == "omnipath":
            return _omnipath_rows(identifiers, cache)
        table = query_signor()
        return table[table["source"].isin(identifiers) | table["target"].isin(identifiers)]
    except Exception:  # noqa: BLE001 - any client or network failure
        logger.warning("%s is unavailable", database, exc_info=True)
        return None


def lookup(
    pairs: list[tuple[str, str]], databases: Iterable[str], cache: LookupCache,
) -> list[PairReport]:
    """Report each directed (source ID, target ID) pair in each database."""
    reports = [PairReport(source, target) for source, target in pairs]
    identifiers = {i for pair in pairs for i in pair}
    for database in databases:
        table = _load(database, identifiers, cache)
        for report in reports:
            if table is None:
                report.unavailable.append(database)
                continue
            for source, target, bucket in (
                (report.source, report.target, report.records),
                (report.target, report.source, report.reverse),
            ):
                rows = table[(table["source"] == source) & (table["target"] == target)]
                if not rows.empty:
                    bucket.append(_record(database, rows))
    return reports


def neighbours(
    identifier: str, others: set[str], databases: Iterable[str], cache: LookupCache,
) -> tuple[list[PairReport], bool, list[str]]:
    """Database edges between *identifier* and *others*, in both directions.

    Also returns whether any database knows *identifier* at all, and the
    databases that could not be reached.
    """
    found: dict[tuple[str, str], PairReport] = {}
    known = False
    unavailable: list[str] = []
    for database in databases:
        table = _load(database, {identifier}, cache)
        if table is None:
            unavailable.append(database)
            continue
        known = known or not table.empty
        touching = table[
            ((table["source"] == identifier) & table["target"].isin(others))
            | ((table["target"] == identifier) & table["source"].isin(others))
        ]
        for (source, target), rows in touching.groupby(["source", "target"], sort=True):
            report = found.setdefault((source, target), PairReport(source, target))
            report.records.append(_record(database, rows))
    for report in found.values():
        report.unavailable = list(unavailable)
    return [found[key] for key in sorted(found)], known, unavailable


def consensus_sign(report: PairReport) -> str:
    """The one sign the databases agree on, else bimodal or undefined."""
    signs = {record.sign for record in report.records} - {"undefined"}
    if {"stimulation", "inhibition"} <= signs or "bimodal" in signs:
        return "bimodal"
    for sign in ("stimulation", "inhibition", "form complex"):
        if sign in signs:
            return sign
    return "undefined"


def verdict(report: PairReport, effect: str | None) -> str:
    """Judge *effect* against the report; ``None`` asks only whether the pair exists.

    Returns supported, sign_conflict, contested, not_found or unavailable.
    """
    if not report.records:
        return "unavailable" if report.unavailable else "not_found"
    if effect in (None, "undefined"):
        return "supported"
    agreed = consensus_sign(report)
    if effect == "form complex":
        found = any(record.sign == "form complex" for record in report.records)
        return "supported" if found else "sign_conflict"
    if effect == "bimodal":
        return "supported" if agreed == "bimodal" else "sign_conflict"
    if agreed == "bimodal":
        return "contested"
    return "supported" if agreed == effect else "sign_conflict"
