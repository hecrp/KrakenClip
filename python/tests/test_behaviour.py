"""Errors, threads, pathlib, pandas helpers and the type stubs."""

from __future__ import annotations

import ast
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest

import krakenclip as kc
from krakenclip import _krakenclip
from conftest import KRAKEN2, KRAKENTOOLS, PARITY_REPORTS, REPORT

S1 = KRAKENTOOLS / "sample1.bracken"


# --- errors ----------------------------------------------------------------


@pytest.mark.parametrize(
    "call",
    [
        lambda: kc.read_report("/no/such/report"),
        lambda: kc.long_table(["/no/such/report"]),
        lambda: kc.abundance_matrix(["/no/such/report"]),
        lambda: kc.cami_profile(["/no/such/report"]),
        lambda: kc.alpha_diversity_bracken("/no/such/file"),
        lambda: kc.beta_diversity(["/no/such/file"]),
        lambda: kc.beta_diversity(["/no/such/file"], input_type="kreport"),
        lambda: kc.reclassify("/no/log", "/no/tax", "/tmp/out", 0.5),
        lambda: kc.make_kreport("/no/log", "/no/tax", "/tmp/out"),
    ],
)
def test_missing_file_is_file_not_found(call):
    with pytest.raises(FileNotFoundError):
        call()


def test_unreadable_output_is_an_os_error(tmp_path, taxonomy):
    with pytest.raises(OSError):
        kc.reclassify(KRAKEN2 / "single_c0.kraken", taxonomy, tmp_path / "no" / "out", 0.5)


@pytest.mark.parametrize(
    "call",
    [
        lambda: kc.alpha_diversity([1, 2], "nope"),
        lambda: kc.alpha_diversity_bracken(S1, "nope"),
        lambda: kc.alpha_diversity([-1, 2]),
        lambda: kc.beta_diversity([S1, S1], metric="nope"),
        lambda: kc.beta_diversity([S1, S1], input_type="nope"),
        lambda: kc.beta_diversity([S1, S1], input_type="tsv"),
        lambda: kc.beta_diversity([S1, S1], metric="aitchison", pseudocount=0),
        lambda: kc.beta_diversity([S1, S1], sample_names=["only-one"]),
        lambda: kc.long_table([REPORT], sample_names=["a", "b"]),
        lambda: kc.long_table([REPORT], level="X"),
        lambda: kc.long_table([]),
        lambda: kc.cami_profile([REPORT], sample_names=[]),
        lambda: kc.cami_profile([REPORT], min_percentage=-1),
        lambda: kc.abundance_matrix([REPORT], level="X"),
        lambda: kc.abundance_matrix([REPORT], min_abundance=-1),
        lambda: kc.abundance_matrix([REPORT], min_abundance=float("nan")),
    ],
)
def test_bad_arguments_are_value_errors(call):
    with pytest.raises(ValueError):
        call()


@pytest.mark.parametrize("confidence", [1.5, -0.1, float("nan")])
def test_bad_confidence_is_a_value_error(taxonomy, tmp_path, confidence):
    with pytest.raises(ValueError, match="confidence"):
        kc.reclassify(
            KRAKEN2 / "single_c0.kraken", taxonomy, tmp_path / "out", confidence
        )
    assert not (tmp_path / "out").exists()


def test_metric_errors_list_the_valid_names():
    with pytest.raises(ValueError, match="shannon.*chao1"):
        kc.alpha_diversity([1], "nope")
    with pytest.raises(ValueError, match="braycurtis.*jaccard.*aitchison"):
        kc.beta_diversity([S1], metric="nope")


def test_malformed_inputs_are_krakenclip_errors(tmp_path):
    assert issubclass(kc.KrakenClipError, ValueError)
    bad_bracken = tmp_path / "bad.bracken"
    bad_bracken.write_text(
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads"
        "\tnew_est_reads\tfraction_total_reads\nA\tnot-a-number\tS\t1\t1\t2\t1.0\n"
    )
    with pytest.raises(kc.KrakenClipError):
        kc.alpha_diversity_bracken(bad_bracken)
    with pytest.raises(kc.KrakenClipError):
        kc.beta_diversity([bad_bracken])
    corrupt = tmp_path / "corrupt.kreport.gz"
    corrupt.write_bytes(b"\x1f\x8b\x08\x00" + b"definitely not gzip data" * 4)
    with pytest.raises(kc.KrakenClipError):
        kc.read_report(corrupt)
    with pytest.raises(kc.KrakenClipError):
        kc.long_table([corrupt])


def test_empty_and_garbage_reports_do_not_crash(tmp_path):
    empty = tmp_path / "empty.kreport"
    empty.write_text("")
    assert kc.read_report(empty) == []
    assert kc.long_table([empty])["taxid"] == []
    assert kc.abundance_matrix([empty])["values"] == []


# --- threads and pathlib ---------------------------------------------------


def test_threads_get_the_single_threaded_result():
    expected = kc.long_table(PARITY_REPORTS)
    with ThreadPoolExecutor(8) as pool:
        results = list(pool.map(lambda _: kc.long_table(PARITY_REPORTS), range(32)))
    assert all(result == expected for result in results)
    with ThreadPoolExecutor(4) as pool:
        mixed = list(
            pool.map(
                lambda index: (
                    kc.beta_diversity([S1, S1])[1] if index % 2 else kc.read_report(REPORT)
                ),
                range(16),
            )
        )
    assert mixed[1] == kc.beta_diversity([S1, S1])[1]


class _PathLike:
    def __init__(self, path):
        self.path = path

    def __fspath__(self):
        return str(self.path)


@pytest.mark.parametrize("wrap", [Path, str, _PathLike, os.fspath])
def test_every_path_argument_accepts_path_likes(wrap, taxonomy, tmp_path):
    report, bracken = wrap(REPORT), wrap(S1)
    assert kc.read_report(report) == kc.read_report(REPORT)
    assert kc.long_table([report]) == kc.long_table([REPORT])
    assert kc.long_table(report) == kc.long_table([REPORT])  # a single path
    assert kc.abundance_matrix([report]) == kc.abundance_matrix([REPORT])
    assert kc.cami_profile([report]) == kc.cami_profile([REPORT])
    assert kc.alpha_diversity_bracken(bracken) == kc.alpha_diversity_bracken(S1)
    assert kc.beta_diversity([bracken, bracken]) == kc.beta_diversity([S1, S1])
    out = wrap(tmp_path / "out.kraken")
    kc.reclassify(wrap(KRAKEN2 / "single_c0.kraken"), wrap(taxonomy), out, 0.35)
    kc.make_kreport(
        wrap(KRAKEN2 / "single_c0.kraken"), wrap(taxonomy), wrap(tmp_path / "k.kreport")
    )
    assert Path(os.fspath(out)).stat().st_size > 0


def test_generators_of_paths_are_accepted():
    assert kc.long_table(iter([REPORT])) == kc.long_table([REPORT])


@pytest.mark.skipif(os.name == "nt", reason="needs a non-UTF-8 path")
def test_non_utf8_paths_are_value_errors():
    bad = os.fsdecode(b"/tmp/\xff\xfe-report")
    with pytest.raises(ValueError, match="UTF-8"):
        kc.read_report(bad)
    with pytest.raises(ValueError, match="UTF-8"):
        kc.long_table([bad])


# --- pandas ----------------------------------------------------------------


def test_pandas_helpers():
    pd = pytest.importorskip("pandas")

    table = kc.long_table(PARITY_REPORTS)
    frame = kc.long_table_df(PARITY_REPORTS)
    assert frame.shape == (len(table["taxid"]), 8)
    assert list(frame.columns) == list(table)
    assert frame["parent_taxid"].dtype == pd.Int64Dtype()
    assert frame["parent_taxid"].isna().sum() == table["parent_taxid"].count(None)
    assert frame["clade_reads"].tolist() == table["clade_reads"]
    assert frame["percentage"].tolist() == table["percentage"]
    species = kc.long_table_df(REPORT, level="S")
    assert set(species["rank"]) == {"S"}

    matrix = kc.abundance_matrix(PARITY_REPORTS)
    wide = kc.abundance_matrix_df(PARITY_REPORTS)
    assert wide.shape == (len(matrix["name"]), len(matrix["samples"]))
    assert list(wide.columns) == matrix["samples"]
    assert wide.index.names == ["taxid", "name", "rank"]
    assert wide.to_numpy().tolist() == matrix["values"]
    assert kc.abundance_matrix_df(REPORT, proportions=False).to_numpy().max() > 100

    names, distances = kc.beta_diversity([S1, S1, KRAKENTOOLS / "sample2.bracken"])
    beta = kc.beta_diversity_df([S1, S1, KRAKENTOOLS / "sample2.bracken"])
    assert beta.shape == (3, 3)
    assert list(beta.index) == list(beta.columns) == names
    assert beta.to_numpy().tolist() == distances


# --- stubs -----------------------------------------------------------------


def _stub_names() -> set[str]:
    stub = Path(kc.__file__).with_name("__init__.pyi")
    tree = ast.parse(stub.read_text())
    return {
        node.name
        for node in tree.body
        if isinstance(node, (ast.FunctionDef, ast.ClassDef))
    }


def test_stubs_match_the_native_module():
    native = {name for name in dir(_krakenclip) if not name.startswith("_")}
    stub = _stub_names()
    assert native <= stub
    assert stub - native == {"long_table_df", "abundance_matrix_df", "beta_diversity_df"}
    assert set(kc.__all__) == stub
    for name in kc.__all__:
        assert getattr(kc, name).__doc__, f"{name} has no docstring"


def test_py_typed_marker_ships():
    assert Path(kc.__file__).with_name("py.typed").is_file()


# --- GIL -------------------------------------------------------------------


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="needs named pipes")
def test_calls_release_the_gil_while_blocked_on_io(tmp_path):
    """A call blocked reading a pipe must not stop other Python threads."""
    import subprocess
    import threading
    import time

    fifo = tmp_path / "report.fifo"
    os.mkfifo(fifo)
    # Opens the pipe for writing after 0.5 s, so the reader blocks until then.
    writer = subprocess.Popen(
        ["sh", "-c", f"sleep 0.5; cat '{REPORT}' > '{fifo}'"]
    )
    result = {}
    reader = threading.Thread(target=lambda: result.update(rows=kc.read_report(fifo)))
    reader.start()
    ticks = 0
    while reader.is_alive():
        time.sleep(0.01)  # needs the GIL after every sleep
        ticks += 1
    writer.wait()
    assert result["rows"] == kc.read_report(REPORT)
    assert ticks >= 10
