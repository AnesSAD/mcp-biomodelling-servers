"""RNA profiles built from an expression matrix (spec 11, step 2).

The ``expected_*.csv`` tables in ``tests/data/profile/rna`` were produced by the
original PROFILE's own R functions on the invented inputs next to them (see the
README there): one gene per rule of the classification.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from PROFILE.services import rna_stats
from PROFILE.services.model import load_model
from PROFILE.services.omics import read_symbols
from PROFILE.services.profiles import parse_mapping
from PROFILE.services.rna import build_rna_profiles, read_expression, score_genes
from tests.test_profile_mcp import (  # noqa: F401  (fixtures)
    call,
    clean_sessions,
    error_text,
    session,
)

RNA = Path(__file__).parent / "data" / "profile" / "rna"
CASES = {"self": (None, "none"), "reference_log": ("reference.txt", "log2p1")}
NODES = ("BIMODAL", "BIMSKEW", "UNIMODAL", "ZEROINF", "DROPOUT", "PAIR", "OUT")


# ---------------------------------------------------------------------------
# Statistics, against values R gives
# ---------------------------------------------------------------------------


def test_statistics_match_r_on_one_to_ten():
    x = np.arange(1.0, 11.0)
    assert rna_stats.mad(x) == pytest.approx(3.7065)  # mad(1:10)
    assert rna_stats.kurtosis(x) == pytest.approx(1.7757575758, abs=1e-9)  # moments::kurtosis(1:10)
    assert rna_stats.bw_nrd0(x) == pytest.approx(1.7192864047, abs=1e-9)  # bw.nrd0(1:10)
    assert rna_stats.quantile(x, 0.25) == 3.25  # quantile(1:10, .25), type 7


def test_density_peak_is_the_kernel_density_maximum_on_r_grid():
    rng = np.random.default_rng(3)
    x = np.r_[rng.normal(0, 1, 200), rng.normal(6, 0.5, 100)]
    bw = rna_stats.bw_nrd0(x)
    grid = np.linspace(x.min() - 3 * bw, x.max() + 3 * bw, 512)
    exact = np.exp(-0.5 * ((grid[:, None] - x) / bw) ** 2).sum(axis=1)
    # The binned FFT estimate of R may pick a neighbour of the exact maximum.
    assert abs(rna_stats.density_peak(x) - grid[np.argmax(exact)]) <= 2 * (grid[1] - grid[0])


def test_qclass_splits_at_the_median_and_survives_ties():
    assert list(rna_stats.qclass(np.array([1.0, 2, 3, 4, 5, 6]))) == [0, 0, 0, 1, 1, 1]
    groups = rna_stats.qclass(np.r_[np.zeros(8), [1.0, 2.0, 3.0]])
    assert set(groups) == {0, 1}


def test_mixture_recovers_two_modes_and_is_none_without_spread():
    rng = np.random.default_rng(5)
    x = np.r_[rng.normal(2, 0.5, 300), rng.normal(8, 0.5, 100)]
    fit = rna_stats.fit_mixture(x)
    assert fit is not None
    assert sorted(fit.means) == pytest.approx([2, 8], abs=0.15)
    assert sorted(fit.proportions) == pytest.approx([0.25, 0.75], abs=0.03)
    assert fit.bimodality_index > 1.5
    assert rna_stats.fit_mixture(np.full(10, 4.0)) is None


# ---------------------------------------------------------------------------
# Gene by gene, against the original R code
# ---------------------------------------------------------------------------


def scores(case: str):
    reference_file, transform = CASES[case]
    symbols = read_symbols(RNA / "symbols.txt")
    patients, _ = read_expression(RNA / "expression.txt", None, label="e", symbols=symbols, transform=transform)
    reference = patients
    if reference_file:
        reference, _ = read_expression(RNA / reference_file, None, label="r", symbols=symbols, transform=transform)
    return score_genes(patients, reference, ("normalized", "binary"))


@pytest.mark.parametrize("case", CASES)
def test_categories_and_statistics_match_the_original(case):
    result = scores(case)
    expected = pd.read_csv(RNA / f"expected_{case}_criteria.csv").set_index("Gene")
    mine = {c.gene: c for c in result.criteria}
    # The original keeps TWICE's two lines as TWICE-9100 and TWICE-9101; we leave them out.
    assert set(expected.index) - set(mine) == {"TWICE-9100", "TWICE-9101"}
    assert set(mine) <= set(expected.index)
    assert "NEWNAME" in mine and "OLDNAME" not in mine
    for gene, criteria in mine.items():
        row = expected.loc[gene]
        assert criteria.category == row["Category"], gene
        for column, value in (("BI", criteria.bimodality_index), ("Dip", criteria.dip_p_value),
                              ("DenPeak", criteria.density_peak), ("Kurtosis", criteria.excess_kurtosis)):
            if value is not None and not pd.isna(row[column]):
                assert value == pytest.approx(row[column], rel=1e-9, abs=1e-12), (gene, column)


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize(("output", "suffix", "tolerance"), [("normalized", "norm", 1e-12), ("binary", "bin", 0)])
def test_values_match_the_original(case, output, suffix, tolerance):
    table = scores(case).tables[output]
    expected = pd.read_csv(RNA / f"expected_{case}_{suffix}.csv", index_col=0).reindex(index=table.index)
    genes = list(table.columns)
    a, b = expected[genes].to_numpy(dtype=float), table.to_numpy(dtype=float)
    assert np.array_equal(np.isnan(a), np.isnan(b))
    assert np.nanmax(np.abs(a - b)) <= tolerance


# ---------------------------------------------------------------------------
# Profiles on model nodes
# ---------------------------------------------------------------------------


@pytest.fixture
def model(tmp_path):
    rules = {n: n for n in NODES}
    rules["OUT"] = "BIMODAL & UNIMODAL"
    bnd = "".join(
        f"Node {n} {{\n  logic = ({r});\n  rate_up = @logic ? $u_{n} : 0;\n  rate_down = @logic ? 0 : $d_{n};\n}}\n"
        for n, r in rules.items()
    )
    (tmp_path / "m.bnd").write_text(bnd)
    (tmp_path / "m.cfg").write_text("sample_count = 10;\n" + "".join(f"$u_{n} = 1;\n$d_{n} = 1;\n" for n in NODES))
    return load_model(tmp_path / "m.bnd", tmp_path / "m.cfg")


MAPPING = "Node\tHGNC.symbols\n" + "".join(
    f"{n}\t{n}\n" for n in ("BIMODAL", "BIMSKEW", "UNIMODAL", "ZEROINF", "DROPOUT")
) + "PAIR\tBIMODAL,BIMSKEW\nMISSING\tNOSUCHGENE\n"


def test_profiles_map_genes_to_nodes_with_the_original_rules(model):
    result = build_rna_profiles("rna", model, RNA / "expression.txt", mapping=parse_mapping(MAPPING))
    genes = scores("self").tables
    norm, binary = result.profiles["normalized"], result.profiles["binary"]
    assert (norm.name, norm.kind, norm.aggregation) == ("rna_norm", "rates_basic", "mean")
    assert (binary.name, binary.kind, binary.aggregation) == ("rna_bin", "init_cond", "agreement")

    pair = genes["normalized"][["BIMODAL", "BIMSKEW"]].mean(axis=1)
    assert np.allclose(norm.frame["PAIR"], pair)
    both = genes["binary"][["BIMODAL", "BIMSKEW"]]
    agree = both.mean(axis=1).where(lambda v: (v == 0) | (v == 1))
    assert agree.notna().any() and agree.isna().any()  # the case covers agreement and disagreement
    assert np.array_equal(binary.frame["PAIR"].to_numpy(), agree.to_numpy(), equal_nan=True)
    assert binary.frame["DROPOUT"].isna().all()  # discarded gene
    assert {c.gene: c.category for c in result.criteria}["DROPOUT"] == "Discarded"
    assert result.genes_not_in_matrix == ["NOSUCHGENE"]


def test_one_output_and_other_kinds(model):
    result = build_rna_profiles(
        "r", model, RNA / "expression.txt", outputs=["binary"], binary_kind="mutants",
        mapping=parse_mapping(MAPPING),
    )
    assert list(result.profiles) == ["binary"]
    assert result.profiles["binary"].kind == "mutants"
    with pytest.raises(ValueError, match="normalized_kind"):
        build_rna_profiles("r", model, RNA / "expression.txt", normalized_kind="mutants")
    with pytest.raises(ValueError, match="at least one output"):
        build_rna_profiles("r", model, RNA / "expression.txt", outputs=[])


def test_reference_genes_missing_and_no_gene_found(model, tmp_path):
    lines = (RNA / "reference.txt").read_text().splitlines()
    (tmp_path / "ref.txt").write_text("\n".join(line for line in lines if not line.startswith("UNIMODAL")) + "\n")
    result = build_rna_profiles(
        "r", model, RNA / "expression.txt", reference_path=tmp_path / "ref.txt", mapping=parse_mapping(MAPPING)
    )
    assert result.genes_not_in_reference == ["UNIMODAL"]
    assert result.profiles["normalized"].frame["UNIMODAL"].isna().all()
    assert result.reference_sample_count == 60

    (tmp_path / "logged.txt").write_text("Hugo_Symbol\tS1\tS2\nBIMODAL\t-2.5\t3\n")
    _, warnings = read_expression(tmp_path / "logged.txt", ["BIMODAL"], label="e", transform="log2p1")
    assert any("log scale already" in w for w in warnings)

    (tmp_path / "other.txt").write_text("Hugo_Symbol\tS1\tS2\nAAA\t1\t2\n")
    with pytest.raises(ValueError, match="No gene of the model"):
        build_rna_profiles("r", model, tmp_path / "other.txt")


def test_expression_matrices_have_their_own_size_limit(model, monkeypatch):
    from PROFILE.services import omics, rna

    monkeypatch.setattr(omics, "MAX_FILE_BYTES", 10)  # the limit of the other omics files
    assert build_rna_profiles("r", model, RNA / "expression.txt", mapping=parse_mapping(MAPPING)).profiles
    monkeypatch.setattr(rna, "MAX_EXPRESSION_BYTES", 10)
    with pytest.raises(ValueError, match="larger than"):
        build_rna_profiles("r", model, RNA / "expression.txt")


# ---------------------------------------------------------------------------
# The MCP tool
# ---------------------------------------------------------------------------


def test_the_tool_loads_both_profiles_and_writes_them(tmp_path, model):
    sid = session("rna")
    assert not call("load_model", {
        "session_id": sid, "bnd_text": (tmp_path / "m.bnd").read_text(), "cfg_text": (tmp_path / "m.cfg").read_text(),
    }).is_error
    (tmp_path / "mapping.txt").write_text(MAPPING)
    arguments = {
        "session_id": sid, "name": "rna", "expression_path": str(RNA / "expression.txt"),
        "mapping_path": str(tmp_path / "mapping.txt"), "symbols_path": str(RNA / "symbols.txt"),
    }
    result = call("build_rna_profile", arguments)
    assert not result.is_error, result.content[0].text
    report = result.structured_content
    assert [p["name"] for p in report["profiles"]] == ["rna_norm", "rna_bin"]
    assert report["category_counts"]["Bimodal"] == 2
    assert report["genes_not_in_matrix"]["names"] == ["NOSUCHGENE"]
    assert {g["gene"]: g["category"] for g in report["genes"]}["DROPOUT"] == "Discarded"

    norm = report["profiles"][0]
    reloaded = call("load_profile", {
        "session_id": sid, "name": "copy", "kind": "rates_basic", "csv_path": norm["csv_file"]["path"],
    })
    assert not reloaded.is_error, reloaded.content[0].text
    loaded = call("inspect_profile", {"session_id": sid, "name": "copy", "patients": ["P-000"]})
    original = call("inspect_profile", {"session_id": sid, "name": "rna_norm", "patients": ["P-000"]})
    mine = original.structured_content["patients"][0]["values"]
    assert loaded.structured_content["patients"][0]["values"] == pytest.approx(mine, abs=1e-12)

    preview = call("preview_personalization", {
        "session_id": sid, "patient_id": "P-000", "profiles": ["rna_norm"], "rate_factor": 100,
    })
    assert not preview.is_error and "$u_BIMODAL" in preview.content[0].text
    assert "already loaded" in error_text(call("build_rna_profile", arguments))
