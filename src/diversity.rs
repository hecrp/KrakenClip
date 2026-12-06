use std::collections::HashMap;
use std::error::Error;
use std::io::Write;
use std::path::Path;

use rayon::prelude::*;

use crate::bracken::{parse_bracken_file, BrackenRecord};
use crate::io_util::{open_buf_reader, open_buf_writer};
use crate::krk_parser::iter_flat_taxons;
use crate::tabular::trim_line_ending;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlphaMetric {
    Shannon,
    BergerParker,
    Simpson,
    InverseSimpson,
    Fisher,
    /// Observed richness: taxa with reads.
    Observed,
    /// Pielou's evenness, Shannon / ln(richness).
    Pielou,
    /// Bias-corrected Chao1 richness estimate.
    Chao1,
}

impl AlphaMetric {
    pub fn parse(name: &str) -> Option<Self> {
        match name.to_ascii_lowercase().as_str() {
            "sh" | "shannon" => Some(Self::Shannon),
            "bp" | "berger-parker" | "berger_parker" => Some(Self::BergerParker),
            "si" | "simpson" => Some(Self::Simpson),
            "isi" | "inverse-simpson" | "inverse_simpson" => Some(Self::InverseSimpson),
            "f" | "fisher" | "fisher-alpha" | "fisher_alpha" => Some(Self::Fisher),
            "obs" | "observed" | "richness" => Some(Self::Observed),
            "j" | "pielou" | "evenness" => Some(Self::Pielou),
            "chao1" => Some(Self::Chao1),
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
    singletons: u64,
    doubletons: u64,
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
        self.singletons += u64::from(count == 1.0);
        self.doubletons += u64::from(count == 2.0);
    }

    /// Shannon entropy (natural log) of the observed counts.
    fn shannon(&self) -> f64 {
        self.total.ln() - self.shannon_term / self.total
    }

    fn finish(self, metric: AlphaMetric) -> f64 {
        if self.total <= 0.0 {
            return 0.0;
        }
        match metric {
            AlphaMetric::Shannon => self.shannon(),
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
            AlphaMetric::Observed => self.richness as f64,
            AlphaMetric::Pielou => {
                if self.richness < 2 {
                    0.0
                } else {
                    self.shannon() / (self.richness as f64).ln()
                }
            }
            AlphaMetric::Chao1 => {
                // S_obs + F1 (F1 - 1) / (2 (F2 + 1)), defined with no
                // doubletons (as scikit-bio's bias-corrected chao1).
                let (f1, f2) = (self.singletons as f64, self.doubletons as f64);
                self.richness as f64 + f1 * (f1 - 1.0) / (2.0 * (f2 + 1.0))
            }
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
) -> Result<SampleCounts, Box<dyn Error + Send + Sync>> {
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
) -> Result<SampleCounts, Box<dyn Error + Send + Sync>> {
    let level = level_prefix(level);
    let mut counts = Vec::new();
    iter_flat_taxons(path, None, |row| {
        if level.is_none_or(|level| row.rank.starts_with(level)) {
            counts.push((row.taxid, row.direct_reads));
        }
    })?;
    Ok(SampleCounts::new(sample_name, counts))
}

/// Load the beta-diversity counts of every file in parallel, from Bracken
/// tables or (`kreport`) Kraken reports, as `krakenclip beta-diversity`
/// does. `names` holds one sample name per path.
pub fn load_samples(
    paths: &[String],
    names: &[String],
    kreport: bool,
    level: Option<&str>,
) -> Result<Vec<SampleCounts>, Box<dyn Error + Send + Sync>> {
    paths
        .par_iter()
        .zip(names)
        .map(|(path, name)| {
            if kreport {
                load_sample_counts_kreport(path, name, level)
            } else {
                load_sample_counts_bracken(path, name, level)
            }
        })
        .collect()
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

/// Jaccard distance on presence/absence: 1 - |shared taxa| / |all taxa|.
pub fn jaccard(left: &SampleCounts, right: &SampleCounts) -> f64 {
    let (mut i, mut j, mut shared) = (0, 0, 0_usize);
    while let (Some(&(left_taxid, _)), Some(&(right_taxid, _))) =
        (left.counts.get(i), right.counts.get(j))
    {
        match left_taxid.cmp(&right_taxid) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                shared += 1;
                i += 1;
                j += 1;
            }
        }
    }
    let union = left.counts.len() + right.counts.len() - shared;
    if union == 0 {
        0.0
    } else {
        1.0 - shared as f64 / union as f64
    }
}

/// Beta-diversity measure between samples.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BetaMetric {
    /// Bray–Curtis dissimilarity on counts (KrakenTools' measure).
    BrayCurtis,
    /// Jaccard distance on presence/absence.
    Jaccard,
    /// Aitchison distance: Euclidean distance between centred log-ratio
    /// (CLR) transforms, with `pseudocount` added to every count of the
    /// taxa present in any sample. Compositional, so unaffected by
    /// sequencing depth.
    Aitchison { pseudocount: f64 },
}

impl BetaMetric {
    pub fn parse(name: &str, pseudocount: f64) -> Option<Self> {
        match name.to_ascii_lowercase().as_str() {
            "braycurtis" | "bray-curtis" | "bray_curtis" | "bc" => Some(Self::BrayCurtis),
            "jaccard" => Some(Self::Jaccard),
            "aitchison" | "clr" => Some(Self::Aitchison { pseudocount }),
            _ => None,
        }
    }
}

/// CLR transform of each sample over the taxa present in any sample:
/// `ln(x + pseudocount) - mean(ln(x + pseudocount))`.
pub fn clr_vectors(samples: &[SampleCounts], pseudocount: f64) -> Vec<Vec<f64>> {
    let mut taxa: Vec<u32> = samples
        .iter()
        .flat_map(|sample| sample.counts.iter().map(|(taxid, _)| *taxid))
        .collect();
    taxa.sort_unstable();
    taxa.dedup();
    samples
        .par_iter()
        .map(|sample| {
            let mut logs = vec![pseudocount.ln(); taxa.len()];
            for &(taxid, count) in &sample.counts {
                let index = taxa.binary_search(&taxid).expect("taxid was collected");
                logs[index] = (count as f64 + pseudocount).ln();
            }
            let mean = if logs.is_empty() {
                0.0
            } else {
                logs.iter().sum::<f64>() / logs.len() as f64
            };
            logs.iter_mut().for_each(|value| *value -= mean);
            logs
        })
        .collect()
}

fn euclidean(left: &[f64], right: &[f64]) -> f64 {
    left.iter()
        .zip(right)
        .map(|(a, b)| (a - b) * (a - b))
        .sum::<f64>()
        .sqrt()
}

/// Bray–Curtis distance matrix.
pub fn beta_matrix(samples: &[SampleCounts]) -> Vec<Vec<f64>> {
    beta_matrix_with(samples, BetaMetric::BrayCurtis)
}

/// Symmetric distance matrix for `metric`.
pub fn beta_matrix_with(samples: &[SampleCounts], metric: BetaMetric) -> Vec<Vec<f64>> {
    let n = samples.len();
    let mut matrix = vec![vec![0.0; n]; n];
    let clr = match metric {
        BetaMetric::Aitchison { pseudocount } => clr_vectors(samples, pseudocount),
        _ => Vec::new(),
    };
    let pairs: Vec<(usize, usize)> = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .collect();
    let values: Vec<(usize, usize, f64)> = pairs
        .par_iter()
        .map(|&(i, j)| {
            let value = match metric {
                BetaMetric::BrayCurtis => bray_curtis(&samples[i], &samples[j]),
                BetaMetric::Jaccard => jaccard(&samples[i], &samples[j]),
                BetaMetric::Aitchison { .. } => euclidean(&clr[i], &clr[j]),
            };
            (i, j, value)
        })
        .collect();
    for (i, j, value) in values {
        matrix[i][j] = value;
        matrix[j][i] = value;
    }
    matrix
}

/// Write a labelled distance matrix with three decimals (as KrakenTools
/// prints Bray–Curtis).
pub fn write_beta_matrix(
    samples: &[SampleCounts],
    matrix: &[Vec<f64>],
    output_file: &str,
) -> Result<(), Box<dyn Error>> {
    write_beta_matrix_with_precision(samples, matrix, output_file, 3)
}

/// Write a labelled distance matrix with `precision` decimals.
pub fn write_beta_matrix_with_precision(
    samples: &[SampleCounts],
    matrix: &[Vec<f64>],
    output_file: &str,
    precision: usize,
) -> Result<(), Box<dyn Error>> {
    let mut writer = open_buf_writer(output_file)?;
    write!(writer, "sample")?;
    for sample in samples {
        write!(writer, "\t{}", sample.name)?;
    }
    writeln!(writer)?;
    for (i, sample) in samples.iter().enumerate() {
        write!(writer, "{}", sample.name)?;
        for value in &matrix[i] {
            write!(writer, "\t{value:.precision$}")?;
        }
        writeln!(writer)?;
    }
    writer.finish()?;
    Ok(())
}

pub fn default_sample_name(path: &str, index: usize) -> String {
    Path::new(path)
        .file_stem()
        .and_then(|name| name.to_str())
        .map(|name| name.to_string())
        .unwrap_or_else(|| format!("sample_{}", index + 1))
}

/// Default sample names for input paths: [`default_sample_name`], with `_<n>`
/// (`n` is the 1-based position of the path) added to a name already taken
/// by an earlier path, so every sample has its own label.
pub fn default_sample_names<S: AsRef<str>>(paths: &[S]) -> Vec<String> {
    let mut used = std::collections::HashSet::new();
    paths
        .iter()
        .enumerate()
        .map(|(index, path)| {
            let mut name = default_sample_name(path.as_ref(), index);
            while !used.insert(name.clone()) {
                name = format!("{name}_{}", index + 1);
            }
            name
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_sample_names_are_unique() {
        let names = default_sample_names(&["a/r.kreport", "b/r.kreport", "c/other.txt", "d/r.x"]);
        assert_eq!(names, ["r", "r_2", "other", "r_4"]);
        // A suffixed name that is already taken gets another suffix.
        let names = default_sample_names(&["a/r", "b/r_2", "c/r"]);
        assert_eq!(names, ["r", "r_2", "r_3"]);
        let names = default_sample_names(&["a/r", "b/r", "c/r_2"]);
        assert_eq!(names, ["r", "r_2", "r_2_3"]);
        assert!(default_sample_names::<&str>(&[]).is_empty());
    }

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
    fn load_samples_reads_every_file_and_reports_the_first_failure() {
        let mut bracken = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(
            &mut bracken,
            b"name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\nA\t3\tS\t5\t5\t10\t1.0\n",
        )
        .unwrap();
        let path = bracken.path().to_str().unwrap().to_string();
        let names = ["one".to_string(), "two".to_string()];
        let loaded = load_samples(&[path.clone(), path.clone()], &names, false, Some("S")).unwrap();
        assert_eq!(loaded[1].name, "two");
        assert_eq!(loaded[0].counts(), [(3, 10)]);
        assert!(load_samples(&[path, "/no/such".to_string()], &names, false, None).is_err());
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
    fn richness_evenness_and_chao1() {
        let counts = [1.0, 1.0, 1.0, 2.0, 5.0, 10.0];
        assert_eq!(alpha_from_counts(counts, AlphaMetric::Observed), 6.0);
        // F1 = 3, F2 = 1: 6 + 3 * 2 / (2 * 2) = 7.5.
        assert!((alpha_from_counts(counts, AlphaMetric::Chao1) - 7.5).abs() < 1e-12);
        let even = alpha_from_counts([4.0; 5], AlphaMetric::Pielou);
        assert!((even - 1.0).abs() < 1e-12);
        let shannon = alpha_from_counts(counts, AlphaMetric::Shannon);
        let pielou = alpha_from_counts(counts, AlphaMetric::Pielou);
        assert!((pielou - shannon / 6.0_f64.ln()).abs() < 1e-12);
        assert_eq!(alpha_from_counts([7.0], AlphaMetric::Pielou), 0.0);
        // scikit-bio 0.7.4 chao1 for these counts: 8.0 (no doubletons), 9.0.
        let chao1 = |counts: &[f64]| alpha_from_counts(counts.iter().copied(), AlphaMetric::Chao1);
        assert_eq!(chao1(&[1.0, 1.0, 1.0, 5.0, 10.0]), 8.0);
        assert_eq!(chao1(&[1.0, 3.0, 3.0, 2.0, 2.0, 1.0, 1.0, 7.0]), 9.0);
    }

    #[test]
    fn jaccard_counts_shared_taxa() {
        let a = SampleCounts::new("a", [(1, 10), (2, 5), (3, 1)]);
        let b = SampleCounts::new("b", [(2, 50), (3, 1), (4, 9)]);
        assert!((jaccard(&a, &b) - 0.5).abs() < 1e-12); // 2 shared of 4
        assert_eq!(jaccard(&a, &a.clone()), 0.0);
        let empty = SampleCounts::new("e", []);
        assert_eq!(jaccard(&empty, &empty.clone()), 0.0);
    }

    #[test]
    fn aitchison_is_euclidean_distance_of_clr() {
        let a = SampleCounts::new("a", [(1, 9), (2, 1)]);
        let b = SampleCounts::new("b", [(1, 1), (3, 3)]);
        // Taxa {1, 2, 3}, pseudocount 1: a = (10, 2, 1), b = (2, 1, 4).
        let clr = |x: [f64; 3]| {
            let logs = x.map(f64::ln);
            let mean = logs.iter().sum::<f64>() / 3.0;
            logs.map(|value| value - mean)
        };
        let (ca, cb) = (clr([10.0, 2.0, 1.0]), clr([2.0, 1.0, 4.0]));
        let expected = (0..3).map(|i| (ca[i] - cb[i]).powi(2)).sum::<f64>().sqrt();
        let matrix = beta_matrix_with(&[a.clone(), b], BetaMetric::Aitchison { pseudocount: 1.0 });
        assert!((matrix[0][1] - expected).abs() < 1e-12);
        assert_eq!(matrix[0][1], matrix[1][0]);
        // Scaling a sample's counts barely moves it (exactly, without zeros).
        let scaled = SampleCounts::new("s", [(1, 90), (2, 10)]);
        let without_zeros =
            beta_matrix_with(&[a, scaled], BetaMetric::Aitchison { pseudocount: 1e-9 });
        assert!(without_zeros[0][1] < 1e-6);
    }

    #[test]
    fn sample_counts_merge_repeated_taxids_and_drop_zeros() {
        let counts = SampleCounts::new("x", [(5, 1), (2, 0), (5, 2), (1, 3)]);
        assert_eq!(counts.counts(), [(1, 3), (5, 3)]);
        assert_eq!(counts.total, 6);
    }
}
