use crate::hash::FastMap;
use crate::io_util::{open_buf_writer, push_decimal, STDIO_PATH};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::error::Error;
use std::io::Write;
use std::path::Path;
use std::sync::OnceLock;

use crate::krk_parser::{self, FlatTaxon, KrakenReport};
use crate::par::for_each_in_order;

const TAXON_LEVELS: &[(&str, &str)] = &[
    ("D", "domain"),
    ("K", "domain (compatibility alias)"),
    ("P", "phylum"),
    ("C", "class"),
    ("O", "order"),
    ("F", "family"),
    ("G", "genus"),
    ("S", "species"),
];
const UNCLASSIFIED_NAME: &str = "Unclassified";

#[derive(Debug)]
pub enum AbundanceMatrixError {
    IoError(std::io::Error),
    InvalidLevel(String),
}

impl std::fmt::Display for AbundanceMatrixError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::IoError(error) => write!(f, "I/O error: {error}"),
            Self::InvalidLevel(level) => write!(f, "invalid taxonomic level: {level}"),
        }
    }
}

impl Error for AbundanceMatrixError {}

impl From<std::io::Error> for AbundanceMatrixError {
    fn from(error: std::io::Error) -> Self {
        Self::IoError(error)
    }
}

pub type AbundanceResult<T> = Result<T, AbundanceMatrixError>;

/// One taxon's values, as (sample index, value) sorted by sample index.
/// Reports are added one sample at a time, so inserts are appends.
#[derive(Clone, Debug)]
struct TaxonCells {
    name: String,
    rank: String,
    values: Vec<(usize, f64)>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MatrixRow {
    pub taxid: u32,
    pub name: String,
    pub rank: String,
    pub values: Vec<f64>,
}

#[derive(Default)]
pub struct AbundanceMatrix {
    taxa: FastMap<u32, TaxonCells>,
    /// Sample names in insertion order; cells refer to them by index.
    samples: Vec<String>,
    sample_index: HashMap<String, usize>,
    level: String,
    force_include_unclassified: bool,
    cached_sample_names: OnceLock<Vec<String>>,
    cached_rows: OnceLock<Vec<MatrixRow>>,
}

impl AbundanceMatrix {
    pub fn new(level: &str) -> Self {
        Self {
            level: canonical_level(level).to_string(),
            ..Self::default()
        }
    }

    pub fn set_force_include_unclassified(&mut self, include: bool) {
        self.force_include_unclassified = include;
        self.invalidate_cache();
    }

    fn invalidate_cache(&mut self) {
        self.cached_sample_names = OnceLock::new();
        self.cached_rows = OnceLock::new();
    }

    /// Add a sample. When `proportional` is true, values and the threshold are
    /// percentages; otherwise both are absolute read counts. Adding a sample
    /// name again overwrites its values.
    pub fn add_sample(
        &mut self,
        report: &KrakenReport,
        sample_name: &str,
        min_abundance: f64,
        proportional: bool,
    ) {
        let cells = sample_cells(
            report,
            &self.level,
            min_abundance,
            proportional,
            self.force_include_unclassified,
        );
        self.add_cells(sample_name, cells);
    }

    /// Add a sample from the cells [`sample_cells`] picked out of its report.
    fn add_cells(&mut self, sample_name: &str, cells: Vec<Cell>) {
        self.invalidate_cache();
        let sample = match self.sample_index.get(sample_name) {
            Some(&index) => index,
            None => {
                let index = self.samples.len();
                self.samples.push(sample_name.to_string());
                self.sample_index.insert(sample_name.to_string(), index);
                index
            }
        };
        for cell in cells {
            self.insert(cell.taxid, cell.name, cell.rank, sample, cell.abundance);
        }
    }

    fn insert(&mut self, taxid: u32, name: String, rank: String, sample: usize, abundance: f64) {
        let cells = self.taxa.entry(taxid).or_insert_with(|| TaxonCells {
            name,
            rank,
            values: Vec::new(),
        });
        match cells.values.last_mut() {
            Some(last) if last.0 == sample => last.1 = abundance,
            Some(last) if last.0 < sample => cells.values.push((sample, abundance)),
            None => cells.values.push((sample, abundance)),
            Some(_) => match cells.values.binary_search_by_key(&sample, |cell| cell.0) {
                Ok(position) => cells.values[position].1 = abundance,
                Err(position) => cells.values.insert(position, (sample, abundance)),
            },
        }
    }

    /// Sample names, sorted.
    pub fn sample_names(&self) -> &[String] {
        self.cached_sample_names.get_or_init(|| {
            let mut samples = self.samples.clone();
            samples.sort();
            samples
        })
    }

    /// Rows with one value per sample (in `sample_names` order), Unclassified
    /// first, then by name and taxid.
    pub fn rows(&self) -> &[MatrixRow] {
        self.cached_rows.get_or_init(|| {
            let column = self.sample_columns();
            self.sorted_taxa()
                .into_iter()
                .map(|(taxid, cells)| {
                    let mut values = vec![0.0; column.len()];
                    for &(sample, value) in &cells.values {
                        values[column[sample]] = value;
                    }
                    MatrixRow {
                        taxid,
                        name: cells.name.clone(),
                        rank: cells.rank.clone(),
                        values,
                    }
                })
                .collect()
        })
    }

    /// Column of each sample index in the sorted sample order.
    fn sample_columns(&self) -> Vec<usize> {
        let sorted = self.sample_names();
        self.samples
            .iter()
            .map(|name| sorted.binary_search(name).expect("sample is listed"))
            .collect()
    }

    /// Taxa in row order: Unclassified first, then by name and taxid.
    fn sorted_taxa(&self) -> Vec<(u32, &TaxonCells)> {
        let mut taxa: Vec<_> = self
            .taxa
            .iter()
            .map(|(&taxid, cells)| (taxid, cells))
            .collect();
        taxa.sort_unstable_by(|(left_taxid, left), (right_taxid, right)| {
            let left_unclassified = left.name == UNCLASSIFIED_NAME;
            let right_unclassified = right.name == UNCLASSIFIED_NAME;
            right_unclassified
                .cmp(&left_unclassified)
                .then_with(|| left.name.cmp(&right.name))
                .then_with(|| left_taxid.cmp(right_taxid))
        });
        taxa
    }

    /// The sample names and rows of [`sample_names`](Self::sample_names) and
    /// [`rows`](Self::rows), moved out instead of copied.
    pub fn into_parts(self) -> (Vec<String>, Vec<MatrixRow>) {
        // Fill the caches, then take them.
        self.rows();
        let Self {
            cached_sample_names,
            cached_rows,
            ..
        } = self;
        (
            cached_sample_names.into_inner().unwrap_or_default(),
            cached_rows.into_inner().unwrap_or_default(),
        )
    }

    pub fn write_matrix(&self, output_file: &str) -> AbundanceResult<()> {
        let mut writer = open_buf_writer(output_file)?;

        write!(writer, "Taxon")?;
        for sample in self.sample_names() {
            write!(writer, "\t{sample}")?;
        }
        writeln!(writer)?;

        // Rows are written from the sparse cells through one reused line and
        // one reused row of values: most cells of a large matrix are zero.
        let column = self.sample_columns();
        let mut values = vec![0.0; column.len()];
        let mut line = Vec::new();
        for (_, cells) in self.sorted_taxa() {
            for &(sample, value) in &cells.values {
                values[column[sample]] = value;
            }
            line.clear();
            line.extend_from_slice(cells.name.as_bytes());
            for &abundance in &values {
                line.push(b'\t');
                push_fixed6(&mut line, abundance);
            }
            line.push(b'\n');
            writer.write_all(&line)?;
            for &(sample, _) in &cells.values {
                values[column[sample]] = 0.0;
            }
        }

        writer.finish()?;
        Ok(())
    }
}

/// Sample names for input paths: the file stem, `sample_<n>` for stdin (`-`)
/// or a path without a UTF-8 stem (`n` is the 1-based position), and `_<n>`
/// added to a name an earlier path already has, repeated until the name is
/// free (`a/r b/r c/r_2` give `r`, `r_2`, `r_2_3`). Every command and the
/// Python bindings name samples with this rule, so names are always unique.
pub fn sample_names<S: AsRef<str>>(paths: &[S]) -> Vec<String> {
    let mut used = HashSet::new();
    paths
        .iter()
        .enumerate()
        .map(|(index, path)| {
            let path = path.as_ref();
            let mut name = Path::new(path)
                .file_stem()
                .and_then(|name| name.to_str())
                .filter(|_| path != STDIO_PATH)
                .map_or_else(|| format!("sample_{}", index + 1), str::to_string);
            while !used.insert(name.clone()) {
                name = format!("{name}_{}", index + 1);
            }
            name
        })
        .collect()
}

/// `(input path, sample name)` pairs named by [`sample_names`].
pub fn sample_jobs<S: AsRef<str>>(inputs: &[S]) -> Vec<(String, String)> {
    inputs
        .iter()
        .map(|path| path.as_ref().to_string())
        .zip(sample_names(inputs))
        .collect()
}

/// Samples are told apart by name, and a repeated name would overwrite or
/// merge two reports: refuse it.
fn check_unique_names(jobs: &[(String, String)]) -> std::io::Result<()> {
    let mut seen = HashSet::new();
    match jobs.iter().find(|(_, name)| !seen.insert(name.as_str())) {
        Some((_, name)) => Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("sample name '{name}' is used more than once"),
        )),
        None => Ok(()),
    }
}

/// Read the rows of the `(path, sample name)` reports in parallel, in order.
/// A read error keeps its [`std::io::ErrorKind`] and names the failing file.
pub fn load_sample_rows(
    jobs: &[(String, String)],
) -> std::io::Result<Vec<(String, Vec<FlatTaxon>)>> {
    check_unique_names(jobs)?;
    jobs.par_iter()
        .map(|(file, sample_name)| {
            let rows = krk_parser::collect_flat_taxons(file, None).map_err(|error| {
                std::io::Error::new(
                    error.kind(),
                    format!("Error parsing Kraken2 report file '{file}': {error}"),
                )
            })?;
            Ok((sample_name.clone(), rows))
        })
        .collect()
}

/// Parse the `(path, sample name)` reports in parallel and build the matrix
/// of their `level` taxa. A read error keeps its [`std::io::ErrorKind`] and
/// names the failing file.
pub fn build_matrix(
    jobs: &[(String, String)],
    level: &str,
    min_abundance: f64,
    proportional: bool,
    include_unclassified: bool,
) -> std::io::Result<AbundanceMatrix> {
    check_unique_names(jobs)?;
    let mut matrix = AbundanceMatrix::new(level);
    matrix.set_force_include_unclassified(include_unclassified);
    // Parsed in parallel a batch at a time and added in input order, so only
    // one batch of report trees is in memory at once.
    // The cells are picked out on the parsing threads, so the report trees are
    // freed there too.
    let level = matrix.level.clone();
    let mut names = jobs.iter().map(|(_, name)| name);
    for_each_in_order(
        jobs,
        |(file, _)| {
            krk_parser::parse_kraken2_report(file)
                .map(|(report, _)| {
                    sample_cells(
                        &report,
                        &level,
                        min_abundance,
                        proportional,
                        include_unclassified,
                    )
                })
                .map_err(|error| {
                    std::io::Error::new(
                        error.kind(),
                        format!("Error parsing Kraken2 report file '{file}': {error}"),
                    )
                })
        },
        |cells| {
            let name = names.next().expect("one report per job");
            matrix.add_cells(name, cells);
            Ok(())
        },
    )?;
    Ok(matrix)
}

/// One value of a sample, with the taxon's name and rank.
struct Cell {
    taxid: u32,
    name: String,
    rank: String,
    abundance: f64,
}

/// The cells of one report at `level` (a canonical rank code), in report
/// order: Unclassified first when `include_unclassified`, then the taxa of the
/// root's tree at that rank with an abundance of at least `min_abundance`.
fn sample_cells(
    report: &KrakenReport,
    level: &str,
    min_abundance: f64,
    proportional: bool,
    include_unclassified: bool,
) -> Vec<Cell> {
    let total_reads = report.root.clade_reads as f64
        + report
            .unclassified
            .as_ref()
            .map_or(0.0, |entry| entry.clade_reads as f64);
    let mut cells = Vec::new();
    if include_unclassified {
        if let Some(unclassified) = &report.unclassified {
            let abundance = abundance_value(unclassified.clade_reads, total_reads, proportional);
            if abundance >= min_abundance {
                cells.push(Cell {
                    taxid: unclassified.taxid,
                    name: UNCLASSIFIED_NAME.to_string(),
                    rank: unclassified.rank.clone(),
                    abundance,
                });
            }
        }
    }
    // Iterative walk: report trees can be deep.
    let mut stack = vec![&report.root];
    while let Some(node) = stack.pop() {
        if node.rank == level {
            let abundance = abundance_value(node.clade_reads, total_reads, proportional);
            if abundance >= min_abundance {
                cells.push(Cell {
                    taxid: node.taxid,
                    name: node.name.clone(),
                    rank: node.rank.clone(),
                    abundance,
                });
            }
        }
        stack.extend(node.children.iter().rev());
    }
    cells
}

/// Append `value` as `format!("{value:.6}")` does, without the formatter
/// for the common cases: zero and whole read counts.
fn push_fixed6(out: &mut Vec<u8>, value: f64) {
    // Every whole number below 2^53 is exact, so its six decimals are zeros.
    if (0.0..9_007_199_254_740_992.0).contains(&value)
        && value.fract() == 0.0
        && value.is_sign_positive()
    {
        push_decimal(out, value as u64);
        out.extend_from_slice(b".000000");
    } else {
        write!(out, "{value:.6}").expect("writing to a Vec cannot fail");
    }
}

fn abundance_value(reads: u64, total_reads: f64, proportional: bool) -> f64 {
    if proportional {
        if total_reads > 0.0 {
            (reads as f64 / total_reads) * 100.0
        } else {
            0.0
        }
    } else {
        reads as f64
    }
}

fn canonical_level(level: &str) -> &str {
    if level == "K" {
        "D"
    } else {
        level
    }
}

pub fn validate_taxonomic_level(level: &str) -> bool {
    TAXON_LEVELS.iter().any(|(code, _)| *code == level)
}

pub fn get_taxonomic_level_name(level: &str) -> Option<&str> {
    TAXON_LEVELS
        .iter()
        .find(|(code, _)| *code == level)
        .map(|(_, name)| *name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::krk_parser::{TaxonEntry, TaxonIndex};

    #[test]
    fn push_fixed6_matches_the_formatter() {
        let values = [
            0.0,
            -0.0,
            1.0,
            42.0,
            1e15,
            9_007_199_254_740_991.0,
            9_007_199_254_740_992.0,
            1e300,
            0.5,
            0.0000005,
            0.0000015,
            12.3456789,
            -3.0,
            -0.25,
            f64::MIN_POSITIVE,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ];
        for value in values {
            let mut out = Vec::new();
            push_fixed6(&mut out, value);
            assert_eq!(
                String::from_utf8(out).unwrap(),
                format!("{value:.6}"),
                "{value:e}"
            );
        }
    }

    fn report(species: &[(u32, &str, u64)]) -> KrakenReport {
        let total = species.iter().map(|(_, _, reads)| reads).sum();
        let mut root = TaxonEntry::new(100.0, total, 0, "R".into(), 1, "root".into(), 0);
        for &(taxid, name, reads) in species {
            root.children.push(TaxonEntry::new(
                0.0,
                reads,
                reads,
                "S".into(),
                taxid,
                name.into(),
                1,
            ));
        }
        let index = TaxonIndex::from_tree(&root, None);
        KrakenReport {
            root,
            unclassified: None,
            index,
        }
    }

    #[test]
    fn sample_names_are_unique_stems() {
        let names = sample_names(&["a/r.kreport", "b/r.kreport", "-", "c/x.txt.gz", "d/r.x"]);
        assert_eq!(names, ["r", "r_2", "sample_3", "x.txt", "r_5"]);
        // A suffixed name that is already taken gets another suffix.
        assert_eq!(
            sample_names(&["a/r", "b/r", "c/r_2"]),
            ["r", "r_2", "r_2_3"]
        );
        assert_eq!(sample_names(&["a/r", "b/r_2", "c/r"]), ["r", "r_2", "r_3"]);
        // Stdin and paths without a stem are `sample_<n>`, even repeated.
        assert_eq!(
            sample_names(&["-", "/", "-"]),
            ["sample_1", "sample_2", "sample_3"]
        );
        assert_eq!(
            sample_names(&["a/sample_2", "-"]),
            ["sample_2", "sample_2_2"]
        );
        assert!(sample_names::<&str>(&[]).is_empty());
    }

    #[test]
    fn sample_jobs_pair_paths_with_names() {
        let jobs = sample_jobs(&["a/report.kreport", "b/report.kreport"]);
        assert_eq!(
            jobs,
            [
                ("a/report.kreport".to_string(), "report".to_string()),
                ("b/report.kreport".to_string(), "report_2".to_string())
            ]
        );
    }

    #[test]
    fn repeated_sample_names_are_refused() {
        let jobs = [
            ("a".to_string(), "x".to_string()),
            ("b".to_string(), "x".to_string()),
        ];
        let error = load_sample_rows(&jobs).unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::InvalidInput);
        assert!(error.to_string().contains("'x'"));
        assert!(build_matrix(&jobs, "S", 0.0, true, false).is_err());
    }

    #[test]
    fn load_sample_rows_keeps_order_and_error_kinds() {
        let mut file = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(&mut file, b"100.00\t5\t5\tR\t1\troot\n").unwrap();
        let path = file.path().to_str().unwrap().to_string();
        let jobs = [(path.clone(), "b".to_string()), (path, "a".to_string())];
        let samples = load_sample_rows(&jobs).unwrap();
        assert_eq!(samples[0].0, "b");
        assert_eq!(samples[1].1[0].taxid, 1);
        let missing = [("/no/such/report".to_string(), "x".to_string())];
        let error = load_sample_rows(&missing).unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::NotFound);
    }

    #[test]
    fn build_matrix_reads_reports_and_keeps_error_kinds() {
        let mut file = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(
            &mut file,
            b"10.00\t10\t10\tU\t0\tunclassified\n90.00\t90\t0\tR\t1\troot\n90.00\t90\t90\tS\t3\t  A\n",
        )
        .unwrap();
        let path = file.path().to_str().unwrap().to_string();
        let matrix = build_matrix(&[(path, "x".to_string())], "S", 0.0, true, true).unwrap();
        assert_eq!(matrix.sample_names(), ["x"]);
        let rows: Vec<_> = matrix
            .rows()
            .iter()
            .map(|row| (row.name.as_str(), row.values[0]))
            .collect();
        assert_eq!(rows, [("Unclassified", 10.0), ("A", 90.0)]);

        let jobs = [("/no/such/report".to_string(), "y".to_string())];
        let error = build_matrix(&jobs, "S", 0.0, true, false).err().unwrap();
        assert_eq!(error.kind(), std::io::ErrorKind::NotFound);
        assert!(error.to_string().contains("/no/such/report"));
    }

    #[test]
    fn into_parts_equals_the_borrowed_views() {
        let mut matrix = AbundanceMatrix::new("S");
        matrix.add_sample(
            &report(&[(3, "alpha", 5), (4, "beta", 1)]),
            "zeta",
            0.0,
            false,
        );
        matrix.add_sample(&report(&[(4, "beta", 2)]), "beta", 0.0, false);
        let expected = (matrix.sample_names().to_vec(), matrix.rows().to_vec());
        assert_eq!(matrix.into_parts(), expected);
        // Without any sample the parts are empty, not a panic.
        assert_eq!(
            AbundanceMatrix::new("S").into_parts(),
            (Vec::new(), Vec::new())
        );
    }

    #[test]
    fn columns_are_sorted_and_repeated_samples_overwrite() {
        let mut matrix = AbundanceMatrix::new("S");
        matrix.add_sample(&report(&[(3, "alpha", 5)]), "zeta", 0.0, false);
        matrix.add_sample(
            &report(&[(3, "alpha", 1), (4, "beta", 2)]),
            "beta",
            0.0,
            false,
        );
        matrix.add_sample(&report(&[(3, "alpha", 7)]), "zeta", 0.0, false);

        assert_eq!(matrix.sample_names(), ["beta", "zeta"]);
        let rows = matrix.rows();
        assert_eq!(rows.len(), 2);
        assert_eq!(
            (rows[0].name.as_str(), &rows[0].values),
            ("alpha", &vec![1.0, 7.0])
        );
        assert_eq!(
            (rows[1].name.as_str(), &rows[1].values),
            ("beta", &vec![2.0, 0.0])
        );
    }
}
