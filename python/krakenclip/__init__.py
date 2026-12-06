"""KrakenClip in Python: Kraken2 report, diversity and reclassification tools.

The functions run the same Rust code as the ``krakenclip`` command line and
release the GIL while they work. Paths may be ``str`` or ``os.PathLike``;
``"-"`` means standard input/output only where the command line accepts it.

Rank recoding is process-wide: see :func:`set_raw_ranks`.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from ._krakenclip import (
    KrakenClipError,
    ReportRow,
    abundance_matrix,
    alpha_diversity,
    alpha_diversity_bracken,
    beta_diversity,
    cami_profile,
    long_table,
    make_kreport,
    read_report,
    reclassify,
    set_raw_ranks,
)

if TYPE_CHECKING:  # pragma: no cover
    import pandas

__all__ = [
    "KrakenClipError",
    "ReportRow",
    "abundance_matrix",
    "abundance_matrix_df",
    "alpha_diversity",
    "alpha_diversity_bracken",
    "beta_diversity",
    "beta_diversity_df",
    "cami_profile",
    "long_table",
    "long_table_df",
    "make_kreport",
    "read_report",
    "reclassify",
    "set_raw_ranks",
]


def _pandas() -> Any:
    try:
        import pandas
    except ImportError as error:  # pragma: no cover - depends on the environment
        raise ImportError(
            "this function needs pandas; install it with `pip install krakenclip[pandas]`"
        ) from error
    return pandas


def long_table_df(paths: Any, **kwargs: Any) -> pandas.DataFrame:
    """:func:`long_table` as a ``pandas.DataFrame``.

    ``parent_taxid`` has the nullable ``Int64`` dtype (missing for top-level
    rows). Keyword arguments are those of :func:`long_table`.
    """
    pd = _pandas()
    frame = pd.DataFrame(long_table(paths, **kwargs))
    frame["parent_taxid"] = frame["parent_taxid"].astype("Int64")
    return frame


def abundance_matrix_df(paths: Any, **kwargs: Any) -> pandas.DataFrame:
    """:func:`abundance_matrix` as a taxa x samples ``pandas.DataFrame``.

    The index is a ``MultiIndex`` of ``taxid``, ``name`` and ``rank``; the
    columns are the sample names. Keyword arguments are those of
    :func:`abundance_matrix`.
    """
    pd = _pandas()
    result = abundance_matrix(paths, **kwargs)
    index = pd.MultiIndex.from_arrays(
        [result["taxid"], result["name"], result["rank"]],
        names=["taxid", "name", "rank"],
    )
    return pd.DataFrame(result["values"], index=index, columns=result["samples"])


def beta_diversity_df(paths: Any, **kwargs: Any) -> pandas.DataFrame:
    """:func:`beta_diversity` as a samples x samples ``pandas.DataFrame``.

    Keyword arguments are those of :func:`beta_diversity`.
    """
    pd = _pandas()
    names, matrix = beta_diversity(paths, **kwargs)
    return pd.DataFrame(matrix, index=names, columns=names)
