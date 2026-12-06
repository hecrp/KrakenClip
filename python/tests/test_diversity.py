"""Known values (scikit-bio 0.7.4; also asserted in the Rust tests)."""

from __future__ import annotations

import pytest

import krakenclip as kc
from conftest import KRAKENTOOLS, REPORT

S1 = KRAKENTOOLS / "sample1.bracken"
S2 = KRAKENTOOLS / "sample2.bracken"


@pytest.mark.parametrize(
    ("path", "metric", "expected"),
    [
        (S1, "observed", 5.0),
        (S1, "pielou", 0.9208461759659322),
        (S2, "pielou", 0.745378049869148),
        (S2, "chao1", 6.0),
    ],
)
def test_alpha_bracken_known_values(path, metric, expected):
    assert kc.alpha_diversity_bracken(path, metric) == pytest.approx(expected, abs=1e-9)


@pytest.mark.parametrize(
    ("counts", "expected"),
    [([1, 1, 1, 2, 5, 10], 7.5), ([1, 1, 1, 5, 10], 8.0), ([1, 3, 3, 2, 2, 1, 1, 7], 9.0)],
)
def test_chao1_on_counts(counts, expected):
    assert kc.alpha_diversity(counts, "chao1") == pytest.approx(expected, abs=1e-9)


def test_counts_accept_mappings_and_aliases():
    counts = [10, 20, 30]
    mapping = {562: 10, 28901: 20, 1280: 30}
    assert kc.alpha_diversity(mapping) == kc.alpha_diversity(counts, "shannon")
    assert kc.alpha_diversity(counts, "sh") == kc.alpha_diversity(counts, "Shannon")
    assert kc.alpha_diversity(iter(counts), "obs") == 3.0
    assert kc.alpha_diversity([], "shannon") == 0.0


def test_beta_known_values():
    names, aitchison = kc.beta_diversity([S1, S2], metric="aitchison", pseudocount=1)
    assert names == ["sample1", "sample2"]
    assert aitchison[0][1] == pytest.approx(3.3563728784785196, abs=1e-9)
    assert aitchison[0][0] == aitchison[1][1] == 0.0
    jaccard = kc.beta_diversity([S1, S2], metric="jaccard")[1]
    assert jaccard[0][1] == pytest.approx(0.16666666666666666, abs=1e-9)
    for alias in ("bc", "braycurtis"):
        matrix = kc.beta_diversity([S1, S2], metric=alias)[1]
        assert matrix[0][1] == matrix[1][0]


def test_beta_kreport_and_names():
    names, matrix = kc.beta_diversity(
        [REPORT, REPORT], input_type="kreport", level="S", sample_names=["a", "b"]
    )
    assert names == ["a", "b"]
    assert matrix == [[0.0, 0.0], [0.0, 0.0]]
