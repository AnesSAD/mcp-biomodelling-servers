"""Check that PMIDs exist, and get their titles, through NCBI E-utilities.

Only PMIDs and a generic client name are sent.
"""

from __future__ import annotations

import json
import logging
import urllib.parse
import urllib.request

logger = logging.getLogger(__name__)

ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
CLIENT_NAME = "mcp-biomodelling-servers"
_BATCH = 200
_TIMEOUT = 20


def fetch_summaries(pmids: list[str]) -> dict:
    """One esummary request; returns its ``result`` object."""
    body = urllib.parse.urlencode(
        {"db": "pubmed", "retmode": "json", "tool": CLIENT_NAME, "id": ",".join(pmids)}
    ).encode()
    request = urllib.request.Request(ESUMMARY_URL, data=body, headers={"User-Agent": CLIENT_NAME})
    with urllib.request.urlopen(request, timeout=_TIMEOUT) as response:  # noqa: S310 - fixed https URL
        return json.load(response)["result"]


def check_pmids(pmids: list[str], cache: dict[str, dict]) -> dict[str, dict]:
    """Return ``{pmid: {"status": found|missing|unchecked, "title": str|None}}``."""
    wanted = list(dict.fromkeys(pmids))
    missing = [p for p in wanted if p not in cache]
    for start in range(0, len(missing), _BATCH):
        batch = missing[start:start + _BATCH]
        try:
            result = fetch_summaries(batch)
        except Exception:  # noqa: BLE001 - offline or NCBI error is not a failure
            logger.warning("PubMed is unavailable", exc_info=True)
            break
        for pmid in batch:
            entry = result.get(pmid)
            if entry is None:
                continue
            found = "error" not in entry
            cache[pmid] = {
                "status": "found" if found else "missing",
                "title": entry.get("title") if found else None,
            }
    return {p: cache.get(p, {"status": "unchecked", "title": None}) for p in wanted}
