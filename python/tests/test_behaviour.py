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


# --- review round: error kinds, levels, names, counts ----------------------


@pytest.mark.parametrize(
    "call",
    [
        lambda path: kc.read_report(path),
        lambda path: kc.long_table([path]),
        lambda path: kc.abundance_matrix([path]),
        lambda path: kc.cami_profile([path]),
        lambda path: kc.alpha_diversity_bracken(path),
        lambda path: kc.beta_diversity([path]),
    ],
)
def test_a_directory_is_an_is_a_directory_error(tmp_path, call):
    with pytest.raises(IsADirectoryError):
        call(tmp_path)


def test_directory_errors_are_os_errors_not_malformed_input(tmp_path):
    with pytest.raises(OSError) as raised:
        kc.long_table([tmp_path])
    assert not isinstance(raised.value, kc.KrakenClipError)


def test_truncated_gzip_is_malformed_input(tmp_path):
    import gzip

    text = REPORT.read_bytes() * 50
    whole = gzip.compress(text)
    assert kc.read_report(_write(tmp_path / "whole.kreport.gz", whole))
    cut = _write(tmp_path / "cut.kreport.gz", whole[: len(whole) // 2])
    for call in (
        lambda: kc.read_report(cut),
        lambda: kc.long_table([cut]),
        lambda: kc.abundance_matrix([cut]),
        lambda: kc.beta_diversity([cut], input_type="kreport"),
    ):
        with pytest.raises(kc.KrakenClipError):
            call()


def _write(path, data):
    path.write_bytes(data)
    return path


@pytest.mark.parametrize("level", ["X", "s", "Species", ""])
@pytest.mark.parametrize("input_type", ["bracken", "kreport"])
def test_beta_level_must_be_a_rank_code(level, input_type):
    path = S1 if input_type == "bracken" else REPORT
    with pytest.raises(ValueError, match="taxonomic level"):
        kc.beta_diversity([path, path], input_type=input_type, level=level)


@pytest.mark.parametrize("input_type", ["bracken", "kreport"])
def test_beta_level_all_and_none_are_the_same(input_type):
    path = S1 if input_type == "bracken" else REPORT
    other = KRAKENTOOLS / "sample2.bracken" if input_type == "bracken" else KRAKENTOOLS / "sample1.krakenuniq"
    pair = [path, other]
    expected = kc.beta_diversity(pair, input_type=input_type, metric="jaccard")
    for level in (None, "all", "ALL", "All"):
        assert kc.beta_diversity(pair, input_type=input_type, metric="jaccard", level=level) == expected


def test_beta_kreport_level_k_is_the_domain_alias():
    pair = [REPORT, KRAKENTOOLS / "sample1.krakenuniq"]
    by_k = kc.beta_diversity(pair, input_type="kreport", metric="jaccard", level="K")
    by_d = kc.beta_diversity(pair, input_type="kreport", metric="jaccard", level="D")
    assert by_k == by_d


def test_duplicate_sample_names_are_rejected(tmp_path):
    with pytest.raises(ValueError, match="'a'.*more than once"):
        kc.long_table([REPORT, REPORT], sample_names=["a", "a"])
    with pytest.raises(ValueError, match="'a'"):
        kc.cami_profile([REPORT, REPORT], sample_names=["a", "a"])
    with pytest.raises(ValueError, match="'a'"):
        kc.beta_diversity([S1, S1], sample_names=["a", "a"])
    # Distinct names that become the same CAMI SampleID name both originals.
    with pytest.raises(ValueError, match="'a b'.*'a\\?b'.*a_b"):
        kc.cami_profile([REPORT, REPORT], sample_names=["a b", "a?b"])
    assert kc.cami_profile([REPORT, REPORT], sample_names=["a b", "a.b"])


def test_default_beta_names_are_unique(tmp_path):
    for sub in ("x", "y"):
        (tmp_path / sub).mkdir()
        (tmp_path / sub / "r.bracken").write_bytes(S1.read_bytes())
    pair = [tmp_path / "x" / "r.bracken", tmp_path / "y" / "r.bracken"]
    names, matrix = kc.beta_diversity(pair)
    assert names == ["r", "r_2"]
    assert matrix[0][1] == 0.0


def test_default_table_names_are_unique(tmp_path):
    (tmp_path / "x").mkdir()
    copy = tmp_path / "x" / REPORT.name
    copy.write_bytes(REPORT.read_bytes())
    assert sorted(set(kc.long_table([REPORT, copy])["sample"])) == ["report", "report_2"]
    sections = kc.cami_profile([REPORT, copy]).count("@SampleID:")
    assert sections == 2


@pytest.mark.parametrize("name", ["min_abundance", "min_percentage"])
def test_infinite_thresholds_are_rejected(name):
    function = kc.abundance_matrix if name == "min_abundance" else kc.cami_profile
    for bad in (float("inf"), float("-inf"), float("nan"), -1):
        with pytest.raises(ValueError, match="finite, non-negative"):
            function([REPORT], **{name: bad})
    function([REPORT], **{name: 0})


def test_alpha_diversity_accepts_integral_floats():
    ints = kc.alpha_diversity([1, 2, 3, 10], "shannon")
    assert kc.alpha_diversity([1.0, 2.0, 3.0, 10.0], "shannon") == ints
    assert kc.alpha_diversity({1: 1.0, 2: 2.0, 3: 3.0, 4: 10.0}) == ints
    assert kc.alpha_diversity(iter([True, 2, 3.0]), "observed") == 3.0
    pd = pytest.importorskip("pandas")
    series = pd.Series([1, 2, 3, 10], dtype="float64")
    assert kc.alpha_diversity(series) == ints
    assert kc.alpha_diversity(pd.Series([1, 2, 3, 10])) == ints
    frame = kc.long_table_df(REPORT)
    assert kc.alpha_diversity(frame["clade_reads"].astype("float64")) == kc.alpha_diversity(
        frame["clade_reads"]
    )


@pytest.mark.parametrize("bad", [2.5, -1.0, float("nan"), float("inf"), -3])
def test_alpha_diversity_rejects_non_counts(bad):
    with pytest.raises(ValueError, match="non-negative integers"):
        kc.alpha_diversity([1, bad])


@pytest.mark.parametrize("bad", ["abc", b"abc", bytearray(b"abc")])
def test_alpha_diversity_rejects_strings_and_bytes(bad):
    with pytest.raises(TypeError):
        kc.alpha_diversity(bad)
    with pytest.raises(TypeError):
        kc.alpha_diversity(["x"])


# --- review round 2: one naming rule ---------------------------------------


def _colliding(tmp_path, source, names):
    paths = []
    for name in names:
        path = tmp_path / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(source.read_bytes())
        paths.append(path)
    return paths


def test_default_names_never_repeat_when_suffixed_names_collide(tmp_path):
    expected = ["r", "r_2", "r_2_3"]
    reports = _colliding(tmp_path, REPORT, ["a/r.kreport", "b/r.kreport", "c/r_2.kreport"])
    assert sorted(set(kc.long_table(reports)["sample"])) == sorted(expected)
    matrix = kc.abundance_matrix(reports)
    assert matrix["samples"] == sorted(expected)
    assert len(matrix["values"][0]) == 3
    sections = [
        line.removeprefix("@SampleID:")
        for line in kc.cami_profile(reports).splitlines()
        if line.startswith("@SampleID:")
    ]
    assert sections == expected
    brackens = _colliding(tmp_path, S1, ["a/r.bracken", "b/r.bracken", "c/r_2.bracken"])
    assert kc.beta_diversity(brackens)[0] == expected
    assert kc.beta_diversity(reports, input_type="kreport")[0] == expected


_OTHER = KRAKENTOOLS / "sample1.krakenuniq"


@pytest.mark.parametrize(
    ("call", "stdin", "expected"),
    [
        ("sorted(set(kc.long_table(['-', P])['sample']))", REPORT, ["sample1", "sample_1"]),
        ("kc.abundance_matrix([P, '-'])['samples']", REPORT, ["sample1", "sample_2"]),
        (
            "[l[len('@SampleID:'):] for l in kc.cami_profile(['-', P]).splitlines()"
            " if l.startswith('@SampleID')]",
            REPORT,
            ["sample_1", "sample1"],
        ),
        ("kc.beta_diversity([B, '-'])[0]", S1, ["sample1", "sample_2"]),
    ],
)
def test_stdin_samples_are_named_by_position_everywhere(call, stdin, expected):
    """`-` reads the process's stdin, so each case runs in its own process."""
    import subprocess
    import sys

    program = (
        f"import krakenclip as kc\nP, B = {str(_OTHER)!r}, {str(S1)!r}\nprint({call})\n"
    )
    result = subprocess.run(
        [sys.executable, "-I", "-c", program],
        input=stdin.read_bytes(),
        capture_output=True,
    )
    assert result.returncode == 0, result.stderr.decode()
    assert result.stdout.decode().strip() == str(expected)


def test_numpy_float_counts_take_the_float_path():
    np = pytest.importorskip("numpy")
    counts = np.array([1.0, 2.0, 3.0, 10.0])
    assert kc.alpha_diversity(counts) == kc.alpha_diversity([1, 2, 3, 10])
    assert kc.alpha_diversity(np.array([1, 2, 3, 10], dtype=np.int64)) == kc.alpha_diversity(
        [1, 2, 3, 10]
    )
    with pytest.raises(ValueError, match="non-negative integers"):
        kc.alpha_diversity(np.array([1.0, 2.5]))
    with pytest.raises(TypeError):
        kc.alpha_diversity([object()])
