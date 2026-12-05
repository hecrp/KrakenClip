use std::collections::HashMap;
use std::error::Error;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use rayon::prelude::*;

use crate::bracken::{parse_bracken_file, BrackenRecord};
use crate::io_util::open_buf_reader;
use crate::krk_parser::iter_flat_taxons;
use crate::tabular::trim_line_ending;

const BUFFER_SIZE: usize = 256 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlphaMetric {
    Shannon,
    BergerParker,
    Simpson,
    InverseSimpson,
    Fisher,
}

impl AlphaMetric {
    pub fn parse(name: &str) -> Option<Self> {
        match name.to_ascii_lowercase().as_str() {
            "sh" | "shannon" => Some(Self::Shannon),
            "bp" | "berger-parker" | "berger_parker" => Some(Self::BergerParker),
            "si" | "simpson" => Some(Self::Simpson),
            "isi" | "inverse-simpson" | "inverse_simpson" => Some(Self::InverseSimpson),
            "f" | "fisher" | "fisher-alpha" | "fisher_alpha" => Some(Self::Fisher),
            _ => None,
        }
    }
}

#[derive(Debug, Default, Clone)]
struct AlphaAccumulators {
    total: f64,
    richness: u64,
    shannon_term: f64,
    max_count: f64,
    simpson_num: f64,
}

impl AlphaAccumulators {
    fn observe(&mut self, count: f64) {
        if count <= 0.0 {
            return;
        }
        self.total += count;
        self.richness += 1;
        self.shannon_term += count * count.ln();
        self.max_count = self.max_count.max(count);
        self.simpson_num += count * (count - 1.0);
    }

    fn finish(self, metric: AlphaMetric) -> f64 {
        if self.total <= 0.0 {
            return 0.0;
        }
        match metric {
            AlphaMetric::Shannon => {
                let h = self.shannon_term / self.total - self.total.ln();
                -h
            }
            AlphaMetric::BergerParker => self.max_count / self.total,
            AlphaMetric::Simpson => {
                let denom = self.total * (self.total - 1.0);
                if denom <= 0.0 {
                    0.0
                } else {
                    1.0 - (self.simpson_num / denom)
                }
            }
            AlphaMetric::InverseSimpson => {
                let denom = self.total * (self.total - 1.0);
                if denom <= 0.0 {
                    0.0
                } else {
                    let d = self.simpson_num / denom;
                    if d <= 0.0 {
                        0.0
                    } else {
                        1.0 / d
                    }
                }
            }
            AlphaMetric::Fisher => fisher_alpha(self.total, self.richness as f64),
        }
    }
}

/// Fisher's alpha via bounded Newton / bisection on S = alpha * ln(1 + N/alpha).
fn fisher_alpha(n: f64, s: f64) -> f64 {
    if n <= 0.0 || s <= 0.0 {
        return 0.0;
    }
    if s >= n {
        return s;
    }

    let f = |alpha: f64| alpha * (1.0 + n / alpha).ln() - s;
    let mut lo = 1e-12;
    let mut hi = n.max(s);
    while f(hi) < 0.0 {
        hi *= 2.0;
        if hi > 1e18 {
            return hi;
        }
    }

    let mut alpha = ((lo + hi) / 2.0).max(1e-12);
    for _ in 0..64 {
        let value = f(alpha);
        if value.abs() < 1e-10 {
            break;
        }
        let derivative = (1.0 + n / alpha).ln() - (n / (alpha + n));
        if derivative.abs() < 1e-18 {
            break;
        }
        let next = alpha - value / derivative;
        if next <= lo || next >= hi || !next.is_finite() {
            if value > 0.0 {
                hi = alpha;
            } else {
                lo = alpha;
            }
            alpha = (lo + hi) / 2.0;
        } else {
            if value > 0.0 {
                hi = alpha;
            } else {
                lo = alpha;
            }
            alpha = next;
        }
    }
    alpha
}

pub fn alpha_from_counts<I>(counts: I, metric: AlphaMetric) -> f64
where
    I: IntoIterator<Item = f64>,
{
    let mut acc = AlphaAccumulators::default();
    for count in counts {
        acc.observe(count);
    }
    acc.finish(metric)
}

pub fn alpha_from_bracken(records: &[BrackenRecord], metric: AlphaMetric) -> f64 {
    alpha_from_counts(
        records.iter().map(|record| record.new_est_reads as f64),
        metric,
    )
}

/// Per-taxon read counts of one sample, sorted by taxid so two samples can be
/// compared with a linear merge.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleCounts {
    pub name: String,
    /// (taxid, reads), sorted by taxid, taxids unique, reads non-zero.
    counts: Vec<(u32, u64)>,
    pub total: u64,
}

impl SampleCounts {
    /// Build from (taxid, reads) pairs; repeated taxids are summed and
    /// zero counts dropped.
    pub fn new<I>(name: &str, counts: I) -> Self
    where
        I: IntoIterator<Item = (u32, u64)>,
    {
        let mut counts: Vec<(u32, u64)> =
            counts.into_iter().filter(|(_, reads)| *reads > 0).collect();
        counts.sort_unstable_by_key(|(taxid, _)| *taxid);
        counts.dedup_by(|next, kept| {
            let same = next.0 == kept.0;
            if same {
                kept.1 = kept.1.saturating_add(next.1);
            }
            same
        });
        let total = counts
            .iter()
            .fold(0_u64, |total, (_, reads)| total.saturating_add(*reads));
        Self {
            name: name.to_string(),
            counts,
            total,
        }
    }

    /// (taxid, reads) sorted by taxid.
    pub fn counts(&self) -> &[(u32, u64)] {
        &self.counts
    }
}

/// Normalize a beta-diversity level: `None` and `all` keep every rank.
fn level_prefix(level: Option<&str>) -> Option<&str> {
    level.filter(|level| !level.eq_ignore_ascii_case("all"))
}

/// Load per-taxon `new_est_reads` from a Bracken table for beta diversity.
///
/// As in KrakenTools `beta_diversity.py`, a `level` keeps the rows whose
/// `taxonomy_lvl` starts with it, and rows without reads are ignored.
pub fn load_sample_counts_bracken(
    path: &str,
    sample_name: &str,
    level: Option<&str>,
) -> Result<SampleCounts, Box<dyn Error>> {
    let level = level_prefix(level);
    let records = parse_bracken_file(path)?;
    Ok(SampleCounts::new(
        sample_name,
        records
            .iter()
            .filter(|record| level.is_none_or(|level| record.taxonomy_lvl.starts_with(level)))
            .map(|record| (record.taxonomy_id, record.new_est_reads)),
    ))
}

/// Load per-taxon counts from a Kraken report for beta diversity.
///
/// Follows KrakenTools `beta_diversity.py --type kreport`: every taxon
/// contributes its direct reads (so each read is counted once), and a `level`
/// keeps the taxa whose rank code starts with it (`S` also keeps `S1`, `S2`).
/// Without a level (or with `all`), every row is used, unclassified included.
pub fn load_sample_counts_kreport(
    path: &str,
    sample_name: &str,
    level: Option<&str>,
) -> Result<SampleCounts, Box<dyn Error>> {
    let level = level_prefix(level);
    let mut counts = Vec::new();
    iter_flat_taxons(path, None, |row| {
        if level.is_none_or(|level| row.rank.starts_with(level)) {
            counts.push((row.taxid, row.direct_reads));
        }
    })?;
    Ok(SampleCounts::new(sample_name, counts))
}

/// Counts per category read from a generic TSV, keyed by the category text.
#[derive(Debug, Clone, PartialEq)]
pub struct CategoryCounts {
    pub name: String,
    pub counts: HashMap<String, u64>,
}

/// Read `category<TAB>count` style rows from a generic TSV (any columns).
/// Header (`name`), comment (`#`) and zero-count rows are skipped; counts
/// may be integers or floats (rounded).
pub fn load_category_counts_tsv(
    path: &str,
    sample_name: &str,
    category_col: usize,
    count_col: usize,
) -> Result<CategoryCounts, Box<dyn Error>> {
    let mut reader = open_buf_reader(path)?;
    let mut line = Vec::new();
    let mut counts: HashMap<String, u64> = HashMap::new();
    let last_col = category_col.max(count_col);

    loop {
        line.clear();
        let bytes = std::io::BufRead::read_until(&mut reader, b'\n', &mut line)?;
        if bytes == 0 {
            break;
        }
        if line.iter().all(u8::is_ascii_whitespace) {
            continue;
        }
        let (mut category, mut count_field) = (None, None);
        for (index, field) in trim_line_ending(&line)
            .split(|&byte| byte == b'\t')
            .enumerate()
            .take(last_col + 1)
        {
            if index == category_col {
                category = Some(field);
            }
            if index == count_col {
                count_field = Some(field);
            }
        }
        let (Some(category), Some(count_field)) = (category, count_field) else {
            continue;
        };
        let category = String::from_utf8_lossy(category);
        if category.is_empty() || category.starts_with('#') || category.eq_ignore_ascii_case("name")
        {
            continue;
        }
        let count_field = String::from_utf8_lossy(count_field);
        let count = count_field
            .parse::<u64>()
            .ok()
            .or_else(|| count_field.parse::<f64>().ok().map(|v| v.round() as u64))
            .unwrap_or(0);
        if count == 0 {
            continue;
        }
        match counts.get_mut(category.as_ref()) {
            Some(total) => *total = total.saturating_add(count),
            None => {
                counts.insert(category.into_owned(), count);
            }
        }
    }

    Ok(CategoryCounts {
        name: sample_name.to_string(),
        counts,
    })
}

/// Turn TSV category counts into [`SampleCounts`], giving each distinct
/// category one id shared by all samples, so the same category is compared
/// across files.
pub fn intern_categories(samples: &[CategoryCounts]) -> Vec<SampleCounts> {
    let mut categories: Vec<&str> = samples
        .iter()
        .flat_map(|sample| sample.counts.keys().map(String::as_str))
        .collect();
    categories.sort_unstable();
    categories.dedup();
    samples
        .iter()
        .map(|sample| {
            SampleCounts::new(
                &sample.name,
                sample.counts.iter().map(|(category, &count)| {
                    let id = categories
                        .binary_search(&category.as_str())
                        .expect("category was collected");
                    (id as u32, count)
                }),
            )
        })
        .collect()
}

pub fn bray_curtis(left: &SampleCounts, right: &SampleCounts) -> f64 {
    if left.total == 0 && right.total == 0 {
        return 0.0;
    }
    // Both lists are sorted by taxid: merge them.
    let (mut i, mut j) = (0, 0);
    let mut shared = 0_u64;
    while let (Some(&(left_taxid, left_count)), Some(&(right_taxid, right_count))) =
        (left.counts.get(i), right.counts.get(j))
    {
        match left_taxid.cmp(&right_taxid) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                shared += left_count.min(right_count);
                i += 1;
                j += 1;
            }
        }
    }
    let denom = (left.total + right.total) as f64;
    if denom <= 0.0 {
        0.0
    } else {
        1.0 - ((2.0 * shared as f64) / denom)
    }
}

pub fn beta_matrix(samples: &[SampleCounts]) -> Vec<Vec<f64>> {
    let n = samples.len();
    let mut matrix = vec![vec![0.0; n]; n];
    let pairs: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .collect();
    let values: Vec<(usize, usize, f64)> = pairs
        .par_iter()
        .map(|&(i, j)| (i, j, bray_curtis(&samples[i], &samples[j])))
        .collect();
    for (i, j, value) in values {
        matrix[i][j] = value;
        matrix[j][i] = value;
    }
    matrix
}

pub fn write_beta_matrix(
    samples: &[SampleCounts],
    matrix: &[Vec<f64>],
    output_file: &str,
) -> Result<(), Box<dyn Error>> {
    let file = File::create(output_file)?;
    let mut writer = BufWriter::with_capacity(BUFFER_SIZE, file);
    write!(writer, "sample")?;
    for sample in samples {
        write!(writer, "\t{}", sample.name)?;
    }
    writeln!(writer)?;
    for (i, sample) in samples.iter().enumerate() {
        write!(writer, "{}", sample.name)?;
        for value in &matrix[i] {
            write!(writer, "\t{value:.3}")?;
        }
        writeln!(writer)?;
    }
    writer.flush()?;
    Ok(())
}

pub fn default_sample_name(path: &str, index: usize) -> String {
    Path::new(path)
        .file_stem()
        .and_then(|name| name.to_str())
        .map(|name| name.to_string())
        .unwrap_or_else(|| format!("sample_{}", index + 1))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shannon_of_even_two_species() {
        let value = alpha_from_counts([50.0, 50.0], AlphaMetric::Shannon);
        assert!((value - 2.0_f64.ln()).abs() < 1e-9);
    }

    #[test]
    fn kreport_counts_use_direct_reads_and_rank_prefix() {
        let mut report = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(
            &mut report,
            b"5.00\t5\t5\tU\t0\tunclassified\n95.00\t95\t0\tR\t1\troot\n95.00\t95\t15\tS\t3\t  A\n80.00\t80\t80\tS1\t4\t    A1\n",
        )
        .unwrap();
        let path = report.path().to_str().unwrap();

        let species = load_sample_counts_kreport(path, "x", Some("S")).unwrap();
        assert_eq!(species.counts(), [(3, 15), (4, 80)]);
        assert_eq!(species.total, 95);

        let all = load_sample_counts_kreport(path, "x", Some("all")).unwrap();
        assert_eq!(all.counts(), [(0, 5), (3, 15), (4, 80)]);
        assert_eq!(all.total, 100);
        let unset = load_sample_counts_kreport(path, "x", None).unwrap();
        assert_eq!(unset.counts, all.counts);
    }

    #[test]
    fn bray_curtis_identical_and_disjoint() {
        let a = SampleCounts::new("a", [(2, 5), (1, 10)]);
        let identical = a.clone();
        let b = SampleCounts::new("b", [(3, 15)]);
        assert!((bray_curtis(&a, &identical) - 0.0).abs() < 1e-12);
        assert!((bray_curtis(&a, &b) - 1.0).abs() < 1e-12);
        // Shared: min(10, 4) for taxid 1 and min(5, 6) for taxid 2.
        let c = SampleCounts::new("c", [(1, 4), (2, 6), (9, 1)]);
        assert!((bray_curtis(&a, &c) - (1.0 - 2.0 * 9.0 / 26.0)).abs() < 1e-12);
    }

    #[test]
    fn tsv_categories_get_the_same_id_in_every_sample() {
        let mut first = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(&mut first, b"name\tcount\nalpha\t10\nbeta\t2\nalpha\t2\n")
            .unwrap();
        let mut second = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(&mut second, b"beta\t2\nalpha\t12\n1\t5\n").unwrap();
        let loaded: Vec<_> = [&first, &second]
            .iter()
            .map(|file| load_category_counts_tsv(file.path().to_str().unwrap(), "s", 0, 1).unwrap())
            .collect();
        let samples = intern_categories(&loaded);
        // ids: "1" -> 0, "alpha" -> 1, "beta" -> 2
        assert_eq!(samples[0].counts(), [(1, 12), (2, 2)]);
        assert_eq!(samples[1].counts(), [(0, 5), (1, 12), (2, 2)]);
        let expected = 1.0 - 2.0 * 14.0 / (14.0 + 19.0);
        assert!((bray_curtis(&samples[0], &samples[1]) - expected).abs() < 1e-12);
    }

    #[test]
    fn sample_counts_merge_repeated_taxids_and_drop_zeros() {
        let counts = SampleCounts::new("x", [(5, 1), (2, 0), (5, 2), (1, 3)]);
        assert_eq!(counts.counts(), [(1, 3), (5, 3)]);
        assert_eq!(counts.total, 6);
    }
}
