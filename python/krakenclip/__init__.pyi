import os
from collections.abc import Iterable, Mapping, Sequence
from typing import Any, Literal

import pandas

_Path = str | os.PathLike[str]
_Paths = _Path | Iterable[_Path]

class KrakenClipError(ValueError): ...

class ReportRow:
    @property
    def taxid(self) -> int: ...
    @property
    def parent_taxid(self) -> int | None: ...
    @property
    def rank(self) -> str: ...
    @property
    def name(self) -> str: ...
    @property
    def depth(self) -> int: ...
    @property
    def clade_reads(self) -> int: ...
    @property
    def direct_reads(self) -> int: ...
    @property
    def percentage(self) -> float: ...

def read_report(path: _Path) -> list[ReportRow]: ...
def long_table(
    paths: _Paths,
    sample_names: Sequence[str] | None = None,
    level: str | None = None,
) -> dict[str, list[Any]]: ...
def abundance_matrix(
    paths: _Paths,
    level: str = "S",
    proportions: bool = True,
    min_abundance: float = 0.0,
    include_unclassified: bool = False,
) -> dict[str, Any]: ...
def cami_profile(
    paths: _Paths,
    sample_names: Sequence[str] | None = None,
    include_unclassified: bool = False,
    min_percentage: float = 0.0,
) -> str: ...
def alpha_diversity(
    counts: Mapping[int, int] | Iterable[int], metric: str = "shannon"
) -> float: ...
def alpha_diversity_bracken(path: _Path, metric: str = "shannon") -> float: ...
def beta_diversity(
    paths: _Paths,
    input_type: Literal["bracken", "kreport"] = "bracken",
    metric: str = "braycurtis",
    pseudocount: float = 1.0,
    level: str | None = None,
    sample_names: Sequence[str] | None = None,
) -> tuple[list[str], list[list[float]]]: ...
def set_raw_ranks(raw: bool) -> None: ...
def reclassify(
    log: _Path,
    taxonomy: _Path,
    output: _Path,
    confidence: float,
    report: _Path | None = None,
    scores: _Path | None = None,
) -> dict[str, int]: ...
def make_kreport(
    log: _Path,
    taxonomy: _Path,
    output: _Path,
    use_read_len: bool = False,
) -> None: ...
def long_table_df(paths: _Paths, **kwargs: Any) -> pandas.DataFrame: ...
def abundance_matrix_df(paths: _Paths, **kwargs: Any) -> pandas.DataFrame: ...
def beta_diversity_df(paths: _Paths, **kwargs: Any) -> pandas.DataFrame: ...
