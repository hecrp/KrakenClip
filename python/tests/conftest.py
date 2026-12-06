"""Shared fixtures: repository fixture paths and the built CLI binary."""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "tests" / "fixtures"
KRAKEN2 = FIXTURES / "kraken2"
KRAKENTOOLS = FIXTURES / "krakentools"

REPORT = KRAKEN2 / "report.kreport"
KRAKENUNIQ = KRAKENTOOLS / "sample1.krakenuniq"
MINIMIZER = KRAKENTOOLS / "sample2_minimizer.kreport"
PARITY_REPORTS = [REPORT, KRAKENUNIQ, MINIMIZER]


def _find_cli() -> Path | None:
    candidates = []
    if os.environ.get("KRAKENCLIP_BIN"):
        candidates.append(Path(os.environ["KRAKENCLIP_BIN"]))
    candidates += [
        ROOT / "target" / "debug" / "krakenclip",
        ROOT / "target" / "release" / "krakenclip",
    ]
    return next((path for path in candidates if path.is_file()), None)


@pytest.fixture(scope="session")
def cli():
    """Run the CLI: ``cli("abundance-matrix", ...)`` returns the completed process."""
    binary = _find_cli()
    if binary is None:
        pytest.skip(
            "CLI binary not found: run `cargo build` at the repository root "
            "or set KRAKENCLIP_BIN"
        )

    def run(*args):
        result = subprocess.run(
            [str(binary), *map(str, args)], capture_output=True, text=True
        )
        assert result.returncode == 0, result.stderr
        return result

    return run


@pytest.fixture(scope="session")
def taxonomy(cli, tmp_path_factory) -> Path:
    """The Kraken2 fixture database taxonomy, built with ``make-ktaxonomy``."""
    path = tmp_path_factory.mktemp("taxonomy") / "db.ktaxonomy"
    ncbi = KRAKENTOOLS / "ncbi"
    cli(
        "make-ktaxonomy",
        "--nodes", ncbi / "nodes.dmp",
        "--names", ncbi / "names.dmp",
        "--seqid2taxid", KRAKEN2 / "seqid2taxid.map",
        "-o", path,
    )  # fmt: skip
    return path
