"""File-to-file commands."""

from __future__ import annotations

import pytest

import krakenclip as kc
from conftest import KRAKEN2

CASES = [("single", [0.1, 0.35, 0.8]), ("paired", [0.2, 0.5, 1]), ("names", [0.3])]


def test_reclassify_matches_kraken2(taxonomy, tmp_path):
    out = tmp_path / "out.kraken"
    summary = kc.reclassify(KRAKEN2 / "single_c0.kraken", taxonomy, out, 0.35)
    assert out.read_bytes() == (KRAKEN2 / "single_c0.35.kraken").read_bytes()
    assert set(summary) == {
        "reads", "classified_before", "classified_after",
        "changed", "malformed", "unknown_taxa",
    }  # fmt: skip
    assert summary["reads"] > 0
    assert summary["classified_after"] <= summary["classified_before"]


@pytest.mark.parametrize(("mode", "thresholds"), CASES)
def test_reclassify_every_fixture(taxonomy, tmp_path, mode, thresholds):
    for confidence in thresholds:
        out = tmp_path / f"{mode}_{confidence}.kraken"
        kc.reclassify(KRAKEN2 / f"{mode}_c0.kraken", taxonomy, out, confidence)
        expected = KRAKEN2 / f"{mode}_c{confidence}.kraken"
        assert out.read_bytes() == expected.read_bytes()


def test_reclassify_report_and_scores(taxonomy, tmp_path):
    kc.reclassify(
        str(KRAKEN2 / "single_c0.kraken"), str(taxonomy), str(tmp_path / "o"), 0.1,
        report=tmp_path / "r.kreport", scores=tmp_path / "s.tsv",
    )  # fmt: skip
    assert (tmp_path / "r.kreport").read_text().strip()
    assert (tmp_path / "s.tsv").read_text().startswith("read_id\t")


def test_make_kreport_matches_cli(cli, taxonomy, tmp_path):
    log = KRAKEN2 / "single_c0.kraken"
    expected = tmp_path / "cli.kreport"
    cli("make-kreport", "-k", log, "-t", taxonomy, "-o", expected)
    out = tmp_path / "py.kreport"
    assert kc.make_kreport(log, taxonomy, out) is None
    assert out.read_bytes() == expected.read_bytes()
    kc.make_kreport(log, taxonomy, out, use_read_len=True)
    assert out.read_text().strip()


def test_raw_ranks_roundtrip(cli):
    # Process-wide switch: turn it off and on again; the fixtures read the same.
    before = kc.read_report(KRAKEN2 / "report.kreport")
    kc.set_raw_ranks(True)
    try:
        raw = kc.read_report(KRAKEN2 / "report.kreport")
    finally:
        kc.set_raw_ranks(False)
    assert [row.taxid for row in raw] == [row.taxid for row in before]
    assert kc.read_report(KRAKEN2 / "report.kreport") == before
