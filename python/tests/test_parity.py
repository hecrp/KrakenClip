"""The bindings return what the CLI writes for the same inputs."""

from __future__ import annotations

import csv

import pytest

import krakenclip as kc
from conftest import FIXTURES, PARITY_REPORTS, REPORT, KRAKENUNIQ


def _cli_long(cli, tmp_path, paths, *extra):
    out = tmp_path / "long.tsv"
    cli("abundance-matrix", *paths, "--format", "long", "-o", out, *extra)
    with open(out, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.mark.parametrize("level", [None, "S", "G", "K"])
def test_long_table_matches_cli(cli, tmp_path, level):
    extra = ["--level", level] if level else []
    expected = _cli_long(cli, tmp_path, PARITY_REPORTS, *extra)
    table = kc.long_table(PARITY_REPORTS, level=level)

    assert list(table) == [
        "sample", "taxid", "parent_taxid", "rank", "name",
        "clade_reads", "direct_reads", "percentage",
    ]  # fmt: skip
    assert len({len(column) for column in table.values()}) == 1
    assert len(table["taxid"]) == len(expected) > 0
    for index, row in enumerate(expected):
        assert table["sample"][index] == row["sample"]
        assert table["taxid"][index] == int(row["taxid"])
        parent = table["parent_taxid"][index]
        assert parent == (int(row["parent_taxid"]) if row["parent_taxid"] else None)
        assert table["rank"][index] == row["rank"]
        assert table["name"][index] == row["name"]
        assert table["clade_reads"][index] == int(row["clade_reads"])
        assert table["direct_reads"][index] == int(row["direct_reads"])
        # The CLI prints at most six decimals; the bindings keep the float.
        assert table["percentage"][index] == pytest.approx(
            float(row["percentage"]), abs=5e-7
        )


def test_long_table_names_samples_like_the_cli(tmp_path, cli):
    # Repeated stems get `_<n>`; explicit names win.
    other = tmp_path / "x" / REPORT.name
    other.parent.mkdir()
    other.write_bytes(REPORT.read_bytes())
    table = kc.long_table([REPORT, other])
    assert sorted(set(table["sample"])) == ["report", "report_2"]
    assert set(kc.long_table([REPORT, other], sample_names=["a", "b"])["sample"]) == {
        "a",
        "b",
    }


@pytest.mark.parametrize("paths", [PARITY_REPORTS, [REPORT]])
@pytest.mark.parametrize("level", ["S", "G"])
def test_abundance_matrix_matches_cli_tsv(cli, tmp_path, paths, level):
    out = tmp_path / "matrix.tsv"
    cli("abundance-matrix", *paths, "--level", level, "-o", out)
    lines = out.read_text().splitlines()
    header = lines[0].split("\t")
    result = kc.abundance_matrix(paths, level=level)

    assert header[0] == "Taxon" and header[1:] == result["samples"]
    assert len(lines) - 1 == len(result["values"]) == len(result["taxid"])
    for line, name, values in zip(lines[1:], result["name"], result["values"]):
        cells = line.split("\t")
        assert cells[0] == name
        assert [f"{value:.6f}" for value in values] == cells[1:]


def test_abundance_matrix_counts_and_unclassified(cli, tmp_path):
    out = tmp_path / "matrix.tsv"
    cli(
        "abundance-matrix", REPORT, KRAKENUNIQ, "--absolute-counts",
        "--include-unclassified", "--min-abundance", "5", "-o", out,
    )  # fmt: skip
    result = kc.abundance_matrix(
        [REPORT, KRAKENUNIQ],
        proportions=False,
        include_unclassified=True,
        min_abundance=5,
    )
    lines = out.read_text().splitlines()[1:]
    assert result["name"][0] == "Unclassified"
    assert [line.split("\t")[0] for line in lines] == result["name"]
    for line, values in zip(lines, result["values"]):
        assert line.split("\t")[1:] == [f"{value:.6f}" for value in values]


@pytest.mark.parametrize("paths", [[REPORT], [KRAKENUNIQ], PARITY_REPORTS])
@pytest.mark.parametrize("include_unclassified", [False, True])
def test_cami_profile_matches_cli(cli, tmp_path, paths, include_unclassified):
    out = tmp_path / "profile.cami"
    extra = ["--include-unclassified"] if include_unclassified else []
    cli("abundance-matrix", *paths, "--format", "cami", "-o", out, *extra)
    profile = kc.cami_profile(paths, include_unclassified=include_unclassified)
    assert profile == out.read_text()


def test_cami_profile_matches_the_fixture_byte_for_byte():
    expected = (FIXTURES / "cami" / "report_sample1.cami").read_bytes()
    assert kc.cami_profile([REPORT, KRAKENUNIQ]).encode() == expected


def test_cami_min_percentage_and_names(cli, tmp_path):
    out = tmp_path / "profile.cami"
    cli("abundance-matrix", REPORT, "--format", "cami", "--min-abundance", "10", "-o", out)
    assert kc.cami_profile([REPORT], min_percentage=10) == out.read_text()
    assert kc.cami_profile([REPORT], sample_names=["mine"]).startswith("@SampleID:mine\n")


def test_read_report_rows(cli):
    rows = kc.read_report(REPORT)
    assert rows[0].taxid == 0 and rows[0].rank == "U" and rows[0].parent_taxid is None
    assert rows[1].rank == "R" and rows[1].parent_taxid is None
    # Every other row's parent is an earlier, shallower row.
    seen = {}
    for row in rows:
        if row.parent_taxid is not None:
            assert seen[row.parent_taxid].depth < row.depth
        seen[row.taxid] = row
    long = kc.long_table([REPORT])
    assert [row.parent_taxid for row in rows] == long["parent_taxid"]
    assert [row.clade_reads for row in rows] == long["clade_reads"]
    assert "ReportRow(taxid=0" in repr(rows[0])
    with pytest.raises(AttributeError):
        rows[0].taxid = 5  # frozen
    assert kc.read_report(KRAKENUNIQ)[1].rank == "R"
