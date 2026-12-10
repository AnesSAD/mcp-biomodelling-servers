"""Mutant profiles built from mutation and copy-number files (spec 11, step 1).

The ``expected_*.csv`` tables in ``tests/data/profile/omics`` were produced by
the original PROFILE's own R code on the invented inputs next to them (see the
README there), one case per rule.
"""
from pathlib import Path

import pandas as pd
import pytest

from PROFILE.services import omics
from PROFILE.services.model import load_model
from PROFILE.services.omics import build_mutant_profile
from PROFILE.services.profiles import read_mapping
from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    error_text,
    session,
)

DATA = Path(__file__).parent / "data" / "profile"
OMICS = DATA / "omics"
MUTATIONS = {"mutations_path": OMICS / "mutations.txt", "sample_id_length": 15}
CNA = {"cna_path": OMICS / "cna.txt", "symbols_path": OMICS / "symbols.txt"}
TABLES = {"oncokb_path": OMICS / "oncokb.txt", "drivers_path": OMICS / "drivers.csv"}


@pytest.fixture(scope="module")
def model():
    return load_model(DATA / "Fumia2013.bnd", DATA / "Fumia2013.cfg")


@pytest.fixture(scope="module")
def mapping():
    return read_mapping(OMICS / "mapping.txt")


def build(model, mapping, **inputs):
    return build_mutant_profile("p", model, mapping=mapping, **inputs)


def rewrite(source: str, tmp_path: Path, change) -> Path:
    """A copy of an invented input with ``change`` applied to its table."""
    path = tmp_path / source
    lines = (OMICS / source).read_text().splitlines()
    comments = [line for line in lines if line.startswith("#")]
    rows = change([line.split("\t") for line in lines if not line.startswith("#")])
    path.write_text("".join(f"{line}\n" for line in [*comments, *("\t".join(row) for row in rows)]))
    return path


def without_column(name: str):
    return lambda rows: [[v for i, v in enumerate(row) if i != rows[0].index(name)] for row in rows]


@pytest.mark.parametrize(
    ("expected", "inputs"),
    [
        ("mutations", {**MUTATIONS, **TABLES}),
        ("CNA", CNA),
        ("mutCNA", {**MUTATIONS, **CNA, **TABLES}),
    ],
)
def test_the_profile_equals_the_originals(model, mapping, expected, inputs):
    original = pd.read_csv(OMICS / f"expected_{expected}.csv", index_col=0)
    frame = build(model, mapping, **inputs).profile.frame
    assert sorted(frame.index) == sorted(original.index)
    assert sorted(frame.columns) == sorted(original.columns)
    pd.testing.assert_frame_equal(
        frame.loc[original.index, original.columns], original.astype(float), check_names=False
    )


def test_the_report_counts_what_each_rule_did(model, mapping):
    result = build(model, mapping, **MUTATIONS, **CNA, **TABLES)
    assert result.sources == ["mutations", "cna"]
    assert vars(result.mutations) == {
        "records": 24, "truncating": 6, "oncokb": 8, "driver": 4, "unassigned": 6, "conflicts": 1,
    }
    assert (result.copy_number.amplifications, result.copy_number.deep_deletions) == (8, 5)
    assert result.only_in_mutations == ["TCGA-ZZ-0009-01"]
    assert result.only_in_cna == ["TCGA-ZZ-0010-01", "TCGA-ZZ-0012-01"]
    assert result.protein_change_column == "MA:protein.change"
    assert result.tables_not_supplied == []


def test_without_the_tables_only_truncating_mutations_get_a_value(model, mapping):
    result = build(model, mapping, **MUTATIONS)
    assert result.tables_not_supplied == ["oncokb", "drivers"]
    assert (result.mutations.truncating, result.mutations.oncokb, result.mutations.driver) == (7, 0, 0)  # PTEN R130* too
    assert set(result.profile.frame.stack().dropna()) == {0.0}
    assert "No oncokb and no drivers table" in " ".join(result.warnings)


def test_old_gene_symbols_are_lost_without_the_symbol_table(model, mapping):
    # VEGFD's amplification is listed under its old symbol, FIGF.
    assert build(model, mapping, **CNA).profile.frame.loc["TCGA-ZZ-0003-01", "VEGF"] == 1
    frame = build(model, mapping, cna_path=OMICS / "cna.txt").profile.frame
    assert pd.isna(frame.loc["TCGA-ZZ-0003-01", "VEGF"])


def test_hgvsp_short_stands_in_for_the_original_protein_column(model, mapping, tmp_path):
    def rename(rows):
        i = rows[0].index("MA:protein.change")
        return [[*row[:i], "HGVSp_Short" if row is rows[0] else f"p.{row[i]}" if row[i] else "", *row[i + 1:]]
                for row in rows]

    other = rewrite("mutations.txt", tmp_path, rename)
    result = build(model, mapping, mutations_path=other, sample_id_length=15, **TABLES)
    assert result.protein_change_column == "HGVSp_Short"
    assert "HGVSp_Short" in " ".join(result.warnings)
    pd.testing.assert_frame_equal(result.profile.frame, build(model, mapping, **MUTATIONS, **TABLES).profile.frame)


def test_missing_predictions_are_reported(model, mapping, tmp_path):
    path = rewrite("mutations.txt", tmp_path, without_column("SIFT"))
    result = build(model, mapping, mutations_path=path, **TABLES)
    assert "no SIFT column" in " ".join(result.warnings)


@pytest.mark.parametrize(
    ("column", "message"),
    [("Hugo_Symbol", "no column 'Hugo_Symbol'"), ("MA:protein.change", "no protein change column")],
)
def test_a_missing_column_is_named(model, mapping, tmp_path, column, message):
    path = rewrite("mutations.txt", tmp_path, without_column(column))
    with pytest.raises(ValueError, match=message):
        build(model, mapping, mutations_path=path, **TABLES)


def test_sample_ids_that_do_not_match_are_explained(model, mapping):
    with pytest.raises(ValueError, match="sample_id_length"):
        build(model, mapping, mutations_path=OMICS / "mutations.txt", **CNA)


def test_sequenced_samples_header_is_skipped(model, mapping, tmp_path):
    path = tmp_path / "maf.txt"
    path.write_text("#Sequenced_Samples: a b\n" + (OMICS / "mutations.txt").read_text())
    pd.testing.assert_frame_equal(
        build(model, mapping, mutations_path=path).profile.frame,
        build(model, mapping, mutations_path=OMICS / "mutations.txt").profile.frame,
    )


def test_a_gene_listed_twice_in_the_copy_numbers_is_left_out(model, mapping, tmp_path):
    path = rewrite("cna.txt", tmp_path, lambda rows: [*rows, next(r for r in rows if r[0] == "PTEN")])
    result = build(model, mapping, cna_path=path)
    assert "PTEN" not in result.profile.frame
    assert "several lines" in " ".join(result.warnings)


def test_copy_numbers_complete_a_mutation_file_without_model_genes(model, mapping, tmp_path):
    path = rewrite("mutations.txt", tmp_path, lambda rows: [rows[0], *(r for r in rows if r[0] == "OTHERGENE")])
    result = build(model, mapping, mutations_path=path, sample_id_length=15, **CNA)
    assert result.mutations.records == 0
    assert result.profile.patients == ["TCGA-ZZ-0007-01"]


def test_unusable_requests_are_refused(model, mapping, tmp_path, monkeypatch):
    with pytest.raises(ValueError, match="mutations_path, cna_path, or both"):
        build(model, mapping)
    with pytest.raises(ValueError, match="not a readable file"):
        build(model, mapping, cna_path=tmp_path / "absent.txt")
    path = rewrite("cna.txt", tmp_path, lambda rows: [rows[0], *(r for r in rows if r[0] == "OTHERGENE")])
    with pytest.raises(ValueError, match="give mapping_path"):
        build(model, None, cna_path=path)
    monkeypatch.setattr(omics, "MAX_FILE_BYTES", 10)
    with pytest.raises(ValueError, match="larger than"):
        build(model, mapping, **CNA)


def load_fumia() -> str:
    sid = session("omics")
    assert not call("load_model", {
        "session_id": sid, "bnd_path": str(DATA / "Fumia2013.bnd"), "cfg_path": str(DATA / "Fumia2013.cfg"),
    }).is_error
    return sid


def arguments(sid: str, name: str = "genomic") -> dict:
    paths = {k: str(v) for k, v in {**MUTATIONS, **CNA, **TABLES}.items() if k != "sample_id_length"}
    return {"session_id": sid, "name": name, "mapping_path": str(OMICS / "mapping.txt"), "sample_id_length": 15, **paths}


def test_the_built_profile_is_loaded_and_written_in_the_profile_format():
    sid = load_fumia()
    result = call("build_mutant_profile", arguments(sid))
    assert not result.is_error, result.content[0].text
    report = result.structured_content
    assert report["kind"] == "mutants" and report["patient_count"] == 9
    assert report["sources"] == ["mutations", "cna"]
    assert report["patients_only_in_cna"]["names"] == ["TCGA-ZZ-0010-01", "TCGA-ZZ-0012-01"]
    assert "24 (6 truncating, 8 OncoKB, 4 driver gene, 6 unassigned" in result.content[0].text

    preview = call("preview_personalization", {
        "session_id": sid, "patient_id": "TCGA-ZZ-0001-01", "profiles": ["genomic"],
    })
    assert not preview.is_error and "$u_p53" in preview.content[0].text

    reloaded = call("load_profile", {
        "session_id": sid, "name": "copy", "kind": "mutants", "csv_path": report["csv_file"]["path"],
    })
    assert reloaded.structured_content["profile_hash"] == report["profile_hash"]

    assert "already loaded" in error_text(call("build_mutant_profile", arguments(sid)))


def test_building_a_profile_needs_a_model():
    sid = session("empty")
    assert "load_model" in error_text(call("build_mutant_profile", arguments(sid)))
