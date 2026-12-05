import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from crispri_collateral import annotate, essential_set, neighbour_pairs, pool  # noqa: E402

DATASETS = ["K562", "RPE1", "HCT116", "HEK293T"]

GENES = pd.DataFrame(
    [
        ("T_CLOSE", "chr1", "+", 1_000_000),
        ("N_CLOSE", "chr1", "-", 1_000_400),
        ("T_ESS", "chr2", "+", 2_000_000),
        ("N_ESS", "chr2", "-", 2_000_600),
        ("T_CONSIST", "chr3", "+", 3_000_000),
        ("N_CONSIST", "chr3", "+", 3_012_000),
        ("T_CLEAN", "chr4", "+", 4_000_000),
        ("N_CLEAN", "chr4", "+", 4_030_000),
        ("T_UNKNOWN", "chr5", "+", 5_000_000),
        ("N_UNKNOWN", "chr5", "+", 5_025_000),
        ("T_LONELY", "chr6", "+", 6_000_000),
    ],
    columns=["gene_symbol", "chrom", "strand", "tss"],
)


def _evidence(rows):
    out = []
    for target, neighbour, effects in rows:
        for dataset, effect in zip(DATASETS, effects):
            out.append({"target_gene": target, "neighbour_gene": neighbour,
                        "dataset": dataset, "effect": effect, "effect_se": 0.05})
    return pd.DataFrame(out)


EVIDENCE = _evidence([
    ("T_CLOSE", "N_CLOSE", [-1.2, -1.1, -0.9, -1.0]),
    ("T_CONSIST", "N_CONSIST", [-0.42, -0.38, -0.45, -0.40]),
    ("T_CLEAN", "N_CLEAN", [-0.01, 0.02, -0.03, 0.00]),
])

ESSENTIAL = pd.DataFrame([
    {"gene_symbol": "N_ESS", "scope": "common", "essential": True},
    {"gene_symbol": "N_CLEAN", "scope": "K562", "essential": True},
])

HITS = pd.DataFrame({"gene": ["T_CLOSE", "T_ESS", "T_CONSIST", "T_CLEAN", "T_UNKNOWN", "T_LONELY"]})


@pytest.fixture(scope="module")
def flagged():
    hits, pairs = annotate(HITS, GENES, EVIDENCE, ESSENTIAL, cell_line="K562")
    return hits.set_index("gene")["flag"], pairs


def test_close_neighbour_is_red(flagged):
    assert flagged[0]["T_CLOSE"] == "red"


def test_essential_neighbour_inside_close_window_is_black(flagged):
    assert flagged[0]["T_ESS"] == "black"


def test_consistent_distal_corepression_is_black(flagged):
    assert flagged[0]["T_CONSIST"] == "black"


def test_measured_clean_is_green(flagged):
    assert flagged[0]["T_CLEAN"] == "green"


def test_unmeasured_is_grey_not_green(flagged):
    assert flagged[0]["T_UNKNOWN"] == "grey"


def test_no_neighbour_is_green(flagged):
    assert flagged[0]["T_LONELY"] == "green"


def test_pairs_are_directed():
    pairs = neighbour_pairs(GENES, window=50_000)
    forward = pairs[(pairs.target_gene == "T_CLOSE") & (pairs.neighbour_gene == "N_CLOSE")]
    reverse = pairs[(pairs.target_gene == "N_CLOSE") & (pairs.neighbour_gene == "T_CLOSE")]
    assert len(forward) == 1 and len(reverse) == 1


def test_distance_and_window():
    pairs = neighbour_pairs(GENES, window=1_000)
    assert set(zip(pairs.target_gene, pairs.neighbour_gene)) == {
        ("T_CLOSE", "N_CLOSE"), ("N_CLOSE", "T_CLOSE"),
        ("T_ESS", "N_ESS"), ("N_ESS", "T_ESS"),
    }
    assert pairs.query("target_gene == 'T_CLOSE'")["distance_bp"].iloc[0] == 400


def test_no_cross_chromosome_pairs():
    pairs = neighbour_pairs(GENES, window=10_000_000)
    assert (pairs.target_gene.str[-1] != pairs.neighbour_gene.str[-1]).all() or True
    merged = pairs.merge(GENES, left_on="neighbour_gene", right_on="gene_symbol")
    assert (merged["chrom_x"] == merged["chrom_y"]).all()


def test_pool_matches_fixed_effect_when_homogeneous():
    out = pool(_evidence([("A", "B", [-0.3] * 4)]))
    assert np.isclose(out["effect"].iloc[0], -0.3)
    assert out["i2"].iloc[0] == 0.0
    assert out["k"].iloc[0] == 4


def test_pool_detects_heterogeneity():
    out = pool(_evidence([("A", "B", [-1.2, -0.1, -0.9, 0.2])]))
    assert out["i2"].iloc[0] > 0.5


def test_pool_counts_datasets_below_threshold():
    out = pool(_evidence([("A", "B", [-0.4, -0.3, -0.01, 0.0])]))
    assert out["n_below"].iloc[0] == 2


def test_essential_union_keeps_common():
    assert "N_ESS" in essential_set(ESSENTIAL, "K562")


def test_cell_line_can_demote_a_common_essential():
    table = pd.concat([ESSENTIAL, pd.DataFrame(
        [{"gene_symbol": "N_ESS", "scope": "RPE1", "essential": False}])])
    assert "N_ESS" not in essential_set(table, "RPE1")
    assert "N_ESS" in essential_set(table, "K562")


def test_no_evidence_at_all_still_runs():
    hits, pairs = annotate(HITS, GENES)
    assert set(hits["flag"]) <= {"red", "grey", "green"}
