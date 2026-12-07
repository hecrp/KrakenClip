//! Python bindings for KrakenClip (`import krakenclip`).
//!
//! The logic lives in the `krakenclip` crate; this module only converts
//! arguments and results. Every call that reads files or computes over many
//! rows releases the GIL while the Rust code runs, after converting its
//! arguments to owned Rust values.
//!
//! This crate does not inherit the root crate's `forbid(unsafe_code)`: PyO3's
//! macros expand to code that lint rejects, and `forbid` cannot be relaxed.
//! `deny` works with this PyO3 version, and no `unsafe` is written by hand.

#![deny(unsafe_code)]

// A panic in an aborting build would kill the interpreter instead of raising
// `PanicException`. `[profile.release]` aborts, so release wheels must use
// the `release-python` profile (the default in `pyproject.toml`); the dev
// profile unwinds.
#[cfg(panic = "abort")]
compile_error!(
    "the Python extension must unwind on panic: build with \
     `--profile release-python` (wheels) or the dev profile"
);

use std::collections::{HashMap, HashSet};
use std::error::Error;
use std::io;
use std::path::PathBuf;

use pyo3::exceptions::{
    PyFileNotFoundError, PyIsADirectoryError, PyOSError, PyPermissionError, PyTypeError,
    PyValueError,
};
use pyo3::prelude::*;
use pyo3::types::{PyAny, PyByteArray, PyBytes, PyDict, PyFloat, PyString};

use krakenclip::abundance_matrix::{
    build_matrix, load_sample_rows, sample_jobs, sample_names as default_sample_names,
    validate_taxonomic_level, AbundanceMatrixError,
};
use krakenclip::bracken::{parse_bracken_file, BrackenError};
use krakenclip::cami::{sample_id, write_cami_to, CamiOptions};
use krakenclip::confidence::{self, ReclassifyOptions};
use krakenclip::diversity::{
    alpha_from_bracken, alpha_from_counts, beta_matrix_with, load_samples, AlphaMetric, BetaMetric,
};
use krakenclip::kreport_builder;
use krakenclip::krk_parser::{collect_flat_taxons, parent_taxids};
use krakenclip::logkrk_parser::KrakenParseError;
use krakenclip::long_table::long_table_rows;
use krakenclip::ranks;

pyo3::create_exception!(
    _krakenclip,
    KrakenClipError,
    PyValueError,
    "A malformed input file (report, Bracken table, Kraken output or taxonomy).\n\nSubclass of ``ValueError``."
);

const ALPHA_METRICS: &str = "shannon (sh), berger-parker (bp), simpson (si), \
inverse-simpson (isi), fisher (f), observed (obs), pielou (j), chao1";
const BETA_METRICS: &str = "braycurtis (bc), jaccard, aitchison (clr)";

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

/// Map by [`io::ErrorKind`], which the core keeps when it adds context to an
/// error (the operating-system code is lost then, so it cannot be used).
/// Decoding errors (a corrupt or truncated gzip stream, invalid data) mean the
/// input is malformed.
fn io_error(error: &io::Error) -> PyErr {
    let message = error.to_string();
    match error.kind() {
        io::ErrorKind::NotFound => PyFileNotFoundError::new_err(message),
        io::ErrorKind::PermissionDenied => PyPermissionError::new_err(message),
        io::ErrorKind::IsADirectory => PyIsADirectoryError::new_err(message),
        io::ErrorKind::InvalidData | io::ErrorKind::InvalidInput | io::ErrorKind::UnexpectedEof => {
            KrakenClipError::new_err(message)
        }
        _ => PyOSError::new_err(message),
    }
}

/// The one place where Rust errors become Python exceptions.
fn to_py_err(error: &(dyn Error + 'static)) -> PyErr {
    if let Some(error) = error.downcast_ref::<io::Error>() {
        return io_error(error);
    }
    if let Some(BrackenError::Io(error)) = error.downcast_ref::<BrackenError>() {
        return io_error(error);
    }
    if let Some(KrakenParseError::IoError(error)) = error.downcast_ref::<KrakenParseError>() {
        return io_error(error);
    }
    match error.downcast_ref::<AbundanceMatrixError>() {
        Some(AbundanceMatrixError::IoError(error)) => io_error(error),
        Some(AbundanceMatrixError::InvalidLevel(_)) => PyValueError::new_err(error.to_string()),
        None => KrakenClipError::new_err(error.to_string()),
    }
}

fn value_error(message: impl Into<String>) -> PyErr {
    PyValueError::new_err(message.into())
}

// ---------------------------------------------------------------------------
// Argument conversion and validation
// ---------------------------------------------------------------------------

/// A `str` or `os.PathLike` as a UTF-8 path.
fn path_arg(object: &Bound<'_, PyAny>) -> PyResult<String> {
    let path: PathBuf = object.extract()?;
    path.into_os_string()
        .into_string()
        .map_err(|path| value_error(format!("path is not valid UTF-8: {path:?}")))
}

/// One path or a non-empty iterable of paths.
fn paths_arg(object: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    if object.is_instance_of::<PyString>() || object.hasattr("__fspath__")? {
        return Ok(vec![path_arg(object)?]);
    }
    let paths = object
        .try_iter()?
        .map(|item| path_arg(&item?))
        .collect::<PyResult<Vec<_>>>()?;
    if paths.is_empty() {
        return Err(value_error("at least one path is required"));
    }
    Ok(paths)
}

/// `(path, sample name)` pairs named as the CLI does, or with `names`.
fn jobs_arg(paths: &[String], names: Option<Vec<String>>) -> PyResult<Vec<(String, String)>> {
    let mut jobs = sample_jobs(paths);
    if let Some(names) = names {
        check_unique_names(&names)?;
        if names.len() != paths.len() {
            return Err(value_error(format!(
                "sample_names has {} entries for {} paths",
                names.len(),
                paths.len()
            )));
        }
        for (job, name) in jobs.iter_mut().zip(names) {
            job.1 = name;
        }
    }
    Ok(jobs)
}

/// Samples are told apart by name: reject a name used twice.
fn check_unique_names(names: &[String]) -> PyResult<()> {
    let mut seen = HashSet::new();
    match names.iter().find(|name| !seen.insert(name.as_str())) {
        Some(name) => Err(value_error(format!(
            "sample_names must be unique, but '{name}' is used more than once"
        ))),
        None => Ok(()),
    }
}

fn check_level(level: &str) -> PyResult<()> {
    if validate_taxonomic_level(level) {
        Ok(())
    } else {
        Err(value_error(format!(
            "The taxonomic level '{level}' is not valid. Use D/K, P, C, O, F, G or S."
        )))
    }
}

/// `None` and `all` (any case) keep every row; otherwise a rank code. For
/// kreports `K` is the alias of `D`, as everywhere else.
fn beta_level(level: Option<String>, kreport: bool) -> PyResult<Option<String>> {
    match level {
        None => Ok(None),
        Some(level) if level.eq_ignore_ascii_case("all") => Ok(None),
        Some(level) => {
            check_level(&level)?;
            Ok(Some(if kreport && level == "K" {
                "D".to_string()
            } else {
                level
            }))
        }
    }
}

fn check_non_negative(value: f64, what: &str) -> PyResult<()> {
    // Written so that NaN is rejected too.
    if value.is_finite() && value >= 0.0 {
        Ok(())
    } else {
        Err(value_error(format!(
            "{what} must be a finite, non-negative number, got {value}"
        )))
    }
}

fn alpha_metric(name: &str) -> PyResult<AlphaMetric> {
    AlphaMetric::parse(name).ok_or_else(|| {
        value_error(format!(
            "unknown alpha metric '{name}'; use {ALPHA_METRICS}"
        ))
    })
}

fn counts_arg(counts: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
    // Iterating bytes yields small ints and a str yields characters: neither
    // is a list of counts.
    if counts.is_instance_of::<PyString>()
        || counts.is_instance_of::<PyBytes>()
        || counts.is_instance_of::<PyByteArray>()
    {
        return Err(PyTypeError::new_err(
            "counts must be a mapping or an iterable of integers, not str or bytes",
        ));
    }
    let mapping = counts.py().import("collections.abc")?.getattr("Mapping")?;
    let iterable = if counts.is_instance(&mapping)? {
        counts.call_method0("values")?
    } else {
        counts.clone()
    };
    let mut values = Vec::new();
    for item in iterable.try_iter()? {
        let item = item?;
        // Floats (numpy.float64 subclasses float) are accepted when integral,
        // as pandas columns often become float64 after a merge or `fillna`.
        // Check for them first: trying an integer extraction on a float
        // builds and drops a Python exception per element.
        let count = if item.is_instance_of::<PyFloat>() {
            item.extract::<f64>()?
        } else {
            item.extract::<i64>()? as f64
        };
        if !(count.is_finite() && count >= 0.0 && count == count.trunc()) {
            return Err(value_error(format!(
                "counts must be non-negative integers, got {count}"
            )));
        }
        values.push(count);
    }
    Ok(values)
}

// ---------------------------------------------------------------------------
// Reports
// ---------------------------------------------------------------------------

/// One row of a Kraken report.
#[pyclass(frozen, get_all, eq, module = "krakenclip")]
#[derive(Clone, Debug, PartialEq)]
struct ReportRow {
    /// NCBI taxonomy id (0 for unclassified reads).
    taxid: u32,
    /// Taxid of the parent row; ``None`` for the unclassified and root rows.
    parent_taxid: Option<u32>,
    /// Kraken rank code (``D``, ``P``, ``S``, ``S1``, ``R``, ``U``, ...),
    /// normalized as every KrakenClip command sees it.
    rank: String,
    name: String,
    /// Indentation depth of the row in the report (0 for the root).
    depth: usize,
    /// Reads in the clade rooted at this taxon.
    clade_reads: u64,
    /// Reads assigned directly to this taxon.
    direct_reads: u64,
    /// The report's percentage column.
    percentage: f64,
}

#[pymethods]
impl ReportRow {
    fn __repr__(&self) -> String {
        format!(
            "ReportRow(taxid={}, parent_taxid={}, rank={:?}, name={:?}, depth={}, \
             clade_reads={}, direct_reads={}, percentage={})",
            self.taxid,
            self.parent_taxid
                .map_or_else(|| "None".to_string(), |parent| parent.to_string()),
            self.rank,
            self.name,
            self.depth,
            self.clade_reads,
            self.direct_reads,
            self.percentage
        )
    }
}

/// Read a Kraken2 (6 or 8 columns) or KrakenUniq report, plain or gzip.
///
/// Returns one ``ReportRow`` per report line, in file order. ``"-"`` reads
/// standard input.
#[pyfunction]
fn read_report(py: Python<'_>, path: &Bound<'_, PyAny>) -> PyResult<Vec<ReportRow>> {
    let path = path_arg(path)?;
    py.detach(move || {
        let rows = collect_flat_taxons(&path, None)
            .map_err(|error| io_error(&io::Error::new(error.kind(), format!("{path}: {error}"))))?;
        let parents = parent_taxids(&rows);
        Ok(rows
            .into_iter()
            .zip(parents)
            .map(|(row, parent_taxid)| ReportRow {
                taxid: row.taxid,
                parent_taxid,
                rank: row.rank,
                name: row.name,
                depth: row.depth,
                clade_reads: row.clade_reads,
                direct_reads: row.direct_reads,
                percentage: row.percentage,
            })
            .collect())
    })
}

// ---------------------------------------------------------------------------
// Tables
// ---------------------------------------------------------------------------

/// A long (tidy) table of one or more reports, column-oriented.
///
/// Returns a dict of equally long lists with the columns of
/// ``krakenclip abundance-matrix --format long``: ``sample``, ``taxid``,
/// ``parent_taxid`` (``None`` for top-level rows), ``rank``, ``name``,
/// ``clade_reads``, ``direct_reads`` and ``percentage`` (the clade's share of
/// all the sample's reads, unrounded). ``pandas.DataFrame(result)`` and
/// ``polars.DataFrame(result)`` accept it directly.
///
/// ``paths`` is one path or a list of paths. ``sample_names`` defaults to the
/// CLI's naming: the file stem, ``sample_<n>`` for stdin, and ``_<n>`` added
/// to repeated stems; given names must be unique. ``level`` keeps only taxa
/// of that exact rank code (``D``/``K``, ``P``, ``C``, ``O``, ``F``, ``G``,
/// ``S``).
#[pyfunction]
#[pyo3(signature = (paths, sample_names=None, level=None))]
fn long_table<'py>(
    py: Python<'py>,
    paths: &Bound<'py, PyAny>,
    sample_names: Option<Vec<String>>,
    level: Option<String>,
) -> PyResult<Bound<'py, PyDict>> {
    let jobs = jobs_arg(&paths_arg(paths)?, sample_names)?;
    if let Some(level) = &level {
        check_level(level)?;
    }
    let rows = py.detach(move || {
        let samples = load_sample_rows(&jobs).map_err(|error| io_error(&error))?;
        Ok::<_, PyErr>(long_table_rows(&samples, level.as_deref()))
    })?;

    let mut sample = Vec::with_capacity(rows.len());
    let mut taxid = Vec::with_capacity(rows.len());
    let mut parent_taxid = Vec::with_capacity(rows.len());
    let mut rank = Vec::with_capacity(rows.len());
    let mut name = Vec::with_capacity(rows.len());
    let mut clade_reads = Vec::with_capacity(rows.len());
    let mut direct_reads = Vec::with_capacity(rows.len());
    let mut percentage = Vec::with_capacity(rows.len());
    for row in rows {
        sample.push(row.sample);
        taxid.push(row.taxid);
        parent_taxid.push(row.parent_taxid);
        rank.push(row.rank);
        name.push(row.name);
        clade_reads.push(row.clade_reads);
        direct_reads.push(row.direct_reads);
        percentage.push(row.percentage);
    }
    let table = PyDict::new(py);
    table.set_item("sample", sample)?;
    table.set_item("taxid", taxid)?;
    table.set_item("parent_taxid", parent_taxid)?;
    table.set_item("rank", rank)?;
    table.set_item("name", name)?;
    table.set_item("clade_reads", clade_reads)?;
    table.set_item("direct_reads", direct_reads)?;
    table.set_item("percentage", percentage)?;
    Ok(table)
}

/// Taxa of one rank across samples, as ``krakenclip abundance-matrix`` (TSV).
///
/// Returns ``{"taxid": [...], "name": [...], "rank": [...], "samples": [...],
/// "values": [[...]]}`` where ``values[i][j]`` is taxon ``i`` in sample ``j``.
/// Samples are sorted by name; taxa are listed with Unclassified first, then
/// by name and taxid, as in the TSV.
///
/// ``level`` is one of ``D``/``K``, ``P``, ``C``, ``O``, ``F``, ``G``, ``S``.
/// With ``proportions=True`` (default) values and ``min_abundance`` are
/// percentages of all reads; otherwise read counts.
#[pyfunction]
#[pyo3(signature = (
    paths,
    level="S".to_string(),
    proportions=true,
    min_abundance=0.0,
    include_unclassified=false
))]
fn abundance_matrix<'py>(
    py: Python<'py>,
    paths: &Bound<'py, PyAny>,
    level: String,
    proportions: bool,
    min_abundance: f64,
    include_unclassified: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let jobs = jobs_arg(&paths_arg(paths)?, None)?;
    check_level(&level)?;
    check_non_negative(min_abundance, "min_abundance")?;
    let (samples, rows) = py.detach(move || {
        let matrix = build_matrix(
            &jobs,
            &level,
            min_abundance,
            proportions,
            include_unclassified,
        )
        .map_err(|error| io_error(&error))?;
        Ok::<_, PyErr>(matrix.into_parts())
    })?;

    let mut taxid = Vec::with_capacity(rows.len());
    let mut name = Vec::with_capacity(rows.len());
    let mut rank = Vec::with_capacity(rows.len());
    let mut values = Vec::with_capacity(rows.len());
    for row in rows {
        taxid.push(row.taxid);
        name.push(row.name);
        rank.push(row.rank);
        values.push(row.values);
    }
    let result = PyDict::new(py);
    result.set_item("taxid", taxid)?;
    result.set_item("name", name)?;
    result.set_item("rank", rank)?;
    result.set_item("samples", samples)?;
    result.set_item("values", values)?;
    Ok(result)
}

/// A CAMI profile (OPAL / CAMI binning format) of one or more reports.
///
/// Returns the text of ``krakenclip abundance-matrix --format cami``: one
/// section per report, separated by blank lines. Percentages are of classified
/// reads, or of all reads with ``include_unclassified=True``; taxa below
/// ``min_percentage`` are left out. Sample names must be unique and must stay
/// unique as CAMI SampleIDs (only ``A-Za-z0-9._`` are kept), since OPAL keys
/// profiles by SampleID.
#[pyfunction]
#[pyo3(signature = (paths, sample_names=None, include_unclassified=false, min_percentage=0.0))]
fn cami_profile(
    py: Python<'_>,
    paths: &Bound<'_, PyAny>,
    sample_names: Option<Vec<String>>,
    include_unclassified: bool,
    min_percentage: f64,
) -> PyResult<String> {
    let jobs = jobs_arg(&paths_arg(paths)?, sample_names)?;
    check_non_negative(min_percentage, "min_percentage")?;
    // OPAL keys profiles by SampleID, which drops characters from the name.
    let mut ids = HashMap::new();
    for (_, name) in &jobs {
        let id = sample_id(name);
        if let Some(first) = ids.insert(id.clone(), name.as_str()) {
            return Err(value_error(format!(
                "sample names '{first}' and '{name}' both become the CAMI SampleID '{id}'"
            )));
        }
    }
    py.detach(move || {
        let samples = load_sample_rows(&jobs).map_err(|error| io_error(&error))?;
        let options = CamiOptions {
            include_unclassified,
            min_percentage,
        };
        let mut buffer = Vec::new();
        write_cami_to(&samples, &mut buffer, options).map_err(|error| io_error(&error))?;
        String::from_utf8(buffer).map_err(|error| KrakenClipError::new_err(error.to_string()))
    })
}

// ---------------------------------------------------------------------------
// Diversity
// ---------------------------------------------------------------------------

/// Alpha diversity of a vector of counts.
///
/// ``counts`` is a mapping (its values are used) or an iterable of
/// non-negative integers; integral floats (``3.0``) are accepted, as pandas
/// columns often become ``float64``. A ``str`` or ``bytes`` is not a list of
/// counts (``TypeError``). ``metric`` is one of shannon (sh), berger-parker
/// (bp), simpson (si), inverse-simpson (isi), fisher (f), observed (obs),
/// pielou (j) or chao1, as in ``krakenclip alpha-diversity --type``.
#[pyfunction]
#[pyo3(signature = (counts, metric="shannon"))]
fn alpha_diversity(py: Python<'_>, counts: &Bound<'_, PyAny>, metric: &str) -> PyResult<f64> {
    let metric = alpha_metric(metric)?;
    let counts = counts_arg(counts)?;
    Ok(py.detach(move || alpha_from_counts(counts, metric)))
}

/// Alpha diversity of a Bracken table (``new_est_reads``).
///
/// Same metrics as ``alpha_diversity``. ``"-"`` reads standard input.
#[pyfunction]
#[pyo3(signature = (path, metric="shannon"))]
fn alpha_diversity_bracken(py: Python<'_>, path: &Bound<'_, PyAny>, metric: &str) -> PyResult<f64> {
    let metric = alpha_metric(metric)?;
    let path = path_arg(path)?;
    py.detach(move || {
        let records = parse_bracken_file(&path).map_err(|error| to_py_err(&error))?;
        Ok(alpha_from_bracken(&records, metric))
    })
}

/// Pairwise beta diversity between samples.
///
/// Returns ``(sample_names, matrix)`` with a symmetric ``matrix`` of
/// distances. ``input_type`` is ``"bracken"`` (``new_est_reads``) or
/// ``"kreport"`` (direct reads); ``level`` is ``None`` or ``"all"`` (every
/// row) or one of ``D``/``K``, ``P``, ``C``, ``O``, ``F``, ``G``, ``S``, which
/// keeps the rows whose rank code starts with it (``S`` also keeps ``S1``);
/// anything else raises ``ValueError``. ``metric`` is braycurtis (bc),
/// jaccard or aitchison (clr); ``pseudocount`` only applies to aitchison.
/// Sample names default to the file stems, with ``_<n>`` added to a repeated
/// stem; given names must be unique.
#[pyfunction]
#[pyo3(signature = (
    paths,
    input_type="bracken",
    metric="braycurtis",
    pseudocount=1.0,
    level=None,
    sample_names=None
))]
fn beta_diversity(
    py: Python<'_>,
    paths: &Bound<'_, PyAny>,
    input_type: &str,
    metric: &str,
    pseudocount: f64,
    level: Option<String>,
    sample_names: Option<Vec<String>>,
) -> PyResult<(Vec<String>, Vec<Vec<f64>>)> {
    let paths = paths_arg(paths)?;
    if !(pseudocount > 0.0 && pseudocount.is_finite()) {
        return Err(value_error("pseudocount must be a positive number"));
    }
    let metric = BetaMetric::parse(metric, pseudocount).ok_or_else(|| {
        value_error(format!(
            "unknown beta metric '{metric}'; use {BETA_METRICS}"
        ))
    })?;
    let kreport = match input_type {
        "bracken" => false,
        "kreport" => true,
        "tsv" => {
            return Err(value_error(
                "input_type 'tsv' is not available in the Python bindings yet; \
                 use 'bracken' or 'kreport'",
            ))
        }
        other => {
            return Err(value_error(format!(
                "unknown input_type '{other}'; use 'bracken' or 'kreport'"
            )))
        }
    };
    let level = beta_level(level, kreport)?;
    let names = match sample_names {
        Some(names) => {
            check_unique_names(&names)?;
            if names.len() != paths.len() {
                return Err(value_error(format!(
                    "sample_names has {} entries for {} paths",
                    names.len(),
                    paths.len()
                )));
            }
            names
        }
        None => default_sample_names(&paths),
    };
    py.detach(move || {
        let samples = load_samples(&paths, &names, kreport, level.as_deref())
            .map_err(|error| to_py_err(&*error))?;
        let matrix = beta_matrix_with(&samples, metric);
        Ok((names, matrix))
    })
}

// ---------------------------------------------------------------------------
// Rank recoding
// ---------------------------------------------------------------------------

/// Turn off (``True``) or on (``False``) the recoding of NCBI-2025 domains.
///
/// By default, domains that Kraken2 <= 2.1.6 wrote as unranked (``R2``) are
/// read as ``D``. ``set_raw_ranks(True)`` keeps the ranks as written, like the
/// CLI's ``--raw-ranks``. The setting is process-wide: do not change it while
/// other threads are calling this module.
#[pyfunction]
fn set_raw_ranks(raw: bool) {
    ranks::set_domain_recoding(!raw);
}

// ---------------------------------------------------------------------------
// File-to-file commands
// ---------------------------------------------------------------------------

/// Re-call Kraken2 per-read output at a new confidence, offline.
///
/// ``log`` is Kraken2's ``--output`` file (with its k-mer hit lists),
/// ``taxonomy`` the database taxonomy in ``make-ktaxonomy`` format and
/// ``confidence`` a value in [0, 1]. Writes the re-called output to
/// ``output`` and, if given, a Kraken report to ``report`` and per-read scores
/// to ``scores``. Returns the summary counts as a dict (``reads``,
/// ``classified_before``, ``classified_after``, ``changed``, ``malformed``,
/// ``unknown_taxa``).
#[pyfunction]
#[pyo3(signature = (log, taxonomy, output, confidence, report=None, scores=None))]
fn reclassify<'py>(
    py: Python<'py>,
    log: &Bound<'py, PyAny>,
    taxonomy: &Bound<'py, PyAny>,
    output: &Bound<'py, PyAny>,
    confidence: f64,
    report: Option<&Bound<'py, PyAny>>,
    scores: Option<&Bound<'py, PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let (log, taxonomy, output) = (path_arg(log)?, path_arg(taxonomy)?, path_arg(output)?);
    let report = report.map(path_arg).transpose()?;
    let scores = scores.map(path_arg).transpose()?;
    if !(0.0..=1.0).contains(&confidence) {
        return Err(value_error(format!(
            "confidence must be between 0 and 1, got {confidence}"
        )));
    }
    let summary = py.detach(move || {
        let options = ReclassifyOptions {
            confidence,
            report: report.as_deref(),
            scores: scores.as_deref(),
        };
        confidence::reclassify(&log, &taxonomy, &output, &options)
            .map_err(|error| to_py_err(&*error))
    })?;
    let result = PyDict::new(py);
    result.set_item("reads", summary.reads)?;
    result.set_item("classified_before", summary.classified_before)?;
    result.set_item("classified_after", summary.classified_after)?;
    result.set_item("changed", summary.changed)?;
    result.set_item("malformed", summary.malformed)?;
    result.set_item("unknown_taxa", summary.unknown_taxa)?;
    Ok(result)
}

/// Build a Kraken report from Kraken2 per-read output and a taxonomy.
///
/// Equivalent to KrakenTools' ``make_kreport.py`` (``krakenclip
/// make-kreport``). ``taxonomy`` is in ``make-ktaxonomy`` format. With
/// ``use_read_len=True`` percentages are relative to the total read length.
#[pyfunction]
#[pyo3(signature = (log, taxonomy, output, use_read_len=false))]
fn make_kreport(
    py: Python<'_>,
    log: &Bound<'_, PyAny>,
    taxonomy: &Bound<'_, PyAny>,
    output: &Bound<'_, PyAny>,
    use_read_len: bool,
) -> PyResult<()> {
    let (log, taxonomy, output) = (path_arg(log)?, path_arg(taxonomy)?, path_arg(output)?);
    py.detach(move || {
        kreport_builder::make_kreport(&log, &taxonomy, &output, use_read_len)
            .map_err(|error| to_py_err(&*error))
    })
}

#[pymodule]
fn _krakenclip(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("KrakenClipError", m.py().get_type::<KrakenClipError>())?;
    m.add_class::<ReportRow>()?;
    m.add_function(wrap_pyfunction!(read_report, m)?)?;
    m.add_function(wrap_pyfunction!(long_table, m)?)?;
    m.add_function(wrap_pyfunction!(abundance_matrix, m)?)?;
    m.add_function(wrap_pyfunction!(cami_profile, m)?)?;
    m.add_function(wrap_pyfunction!(alpha_diversity, m)?)?;
    m.add_function(wrap_pyfunction!(alpha_diversity_bracken, m)?)?;
    m.add_function(wrap_pyfunction!(beta_diversity, m)?)?;
    m.add_function(wrap_pyfunction!(set_raw_ranks, m)?)?;
    m.add_function(wrap_pyfunction!(reclassify, m)?)?;
    m.add_function(wrap_pyfunction!(make_kreport, m)?)?;
    Ok(())
}
