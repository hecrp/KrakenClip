use crate::io_util::{open_buf_writer, STDIO_PATH};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::error::Error;
use std::io::Write;
use std::path::Path;
use std::sync::OnceLock;

use crate::krk_parser::{self, FlatTaxon, KrakenReport};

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
    taxa: HashMap<u32, TaxonCells>,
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
        let total_reads = report.root.clade_reads as f64
            + report
                .unclassified
                .as_ref()
                .map_or(0.0, |entry| entry.clade_reads as f64);

        if self.force_include_unclassified {
            if let Some(unclassified) = &report.unclassified {
                let abundance =
                    abundance_value(unclassified.clade_reads, total_reads, proportional);
                if abundance >= min_abundance {
                    self.insert(
                        unclassified.taxid,
                        UNCLASSIFIED_NAME,
                        &unclassified.rank,
                        sample,
                        abundance,
                    );
                }
            }
        }

        // Iterative walk: report trees can be deep.
        let mut stack = vec![&report.root];
        while let Some(node) = stack.pop() {
            if node.rank == self.level {
                let abundance = abundance_value(node.clade_reads, total_reads, proportional);
                if abundance >= min_abundance {
                    self.insert(node.taxid, &node.name, &node.rank, sample, abundance);
                }
            }
            stack.extend(node.children.iter().rev());
        }
    }

    fn insert(&mut self, taxid: u32, name: &str, rank: &str, sample: usize, abundance: f64) {
        let cells = self.taxa.entry(taxid).or_insert_with(|| TaxonCells {
            name: name.to_string(),
            rank: rank.to_string(),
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
            // Column of each sample index in the sorted sample order.
            let sorted = self.sample_names();
            let column: Vec<usize> = self
                .samples
                .iter()
                .map(|name| sorted.binary_search(name).expect("sample is listed"))
                .collect();
            let mut rows: Vec<_> = self
                .taxa
                .iter()
                .map(|(&taxid, cells)| {
                    let mut values = vec![0.0; sorted.len()];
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
                .collect();
            rows.sort_by(|left, right| {
                let left_unclassified = left.name == UNCLASSIFIED_NAME;
                let right_unclassified = right.name == UNCLASSIFIED_NAME;
                right_unclassified
                    .cmp(&left_unclassified)
                    .then_with(|| left.name.cmp(&right.name))
                    .then_with(|| left.taxid.cmp(&right.taxid))
            });
            rows
        })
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

        for row in self.rows() {
            write!(writer, "{}", row.name)?;
            for abundance in &row.values {
                write!(writer, "\t{abundance:.6}")?;
            }
            writeln!(writer)?;
        }

        writer.finish()?;
        Ok(())
    }
}

/// `(input path, sample name)` pairs: samples are named after the file stem
/// (`sample_<n>` for stdin), with `_<n>` added to repeated names.
pub fn sample_jobs<S: AsRef<str>>(inputs: &[S]) -> Vec<(String, String)> {
    let mut used_sample_names = HashSet::new();
    inputs
        .iter()
        .enumerate()
        .map(|(index, file)| {
            let file = file.as_ref();
            let default_name = format!("sample_{}", index + 1);
            let base_name = Path::new(file)
                .file_stem()
                .and_then(|name| name.to_str())
                .filter(|_| file != STDIO_PATH)
                .unwrap_or(&default_name);
            let sample_name = if used_sample_names.insert(base_name.to_string()) {
                base_name.to_string()
            } else {
                format!("{base_name}_{}", index + 1)
            };
            (file.to_string(), sample_name)
        })
        .collect()
}

/// Read the rows of the `(path, sample name)` reports in parallel, in order.
/// A read error keeps its [`std::io::ErrorKind`] and names the failing file.
pub fn load_sample_rows(
    jobs: &[(String, String)],
) -> std::io::Result<Vec<(String, Vec<FlatTaxon>)>> {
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
    let reports: std::io::Result<Vec<_>> = jobs
        .par_iter()
        .map(|(file, sample_name)| {
            let (report, _) = krk_parser::parse_kraken2_report(file).map_err(|error| {
                std::io::Error::new(
                    error.kind(),
                    format!("Error parsing Kraken2 report file '{file}': {error}"),
                )
            })?;
            Ok((sample_name, report))
        })
        .collect();
    let mut matrix = AbundanceMatrix::new(level);
    matrix.set_force_include_unclassified(include_unclassified);
    for (sample_name, report) in &reports? {
        matrix.add_sample(report, sample_name, min_abundance, proportional);
    }
    Ok(matrix)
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
    fn sample_jobs_name_samples_like_the_cli() {
        let jobs = sample_jobs(&["a/report.kreport", "b/report.kreport", "-", "c/x.txt.gz"]);
        let names: Vec<&str> = jobs.iter().map(|(_, name)| name.as_str()).collect();
        assert_eq!(names, ["report", "report_2", "sample_3", "x.txt"]);
        assert_eq!(jobs[1].0, "b/report.kreport");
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
