//! MPA (MetaPhlAn-style) and Krona exports of Kraken reports.
//!
//! Both work line by line on the report, like KrakenTools `kreport2mpa.py`,
//! `combine_mpa.py` and `kreport2krona.py`, and produce the same output.

use crate::hash::{FastMap, FastSet};
use crate::io_util::open_buf_writer;
use crate::par::for_each_in_order;
use std::collections::HashMap;
use std::io::Write;

use crate::krk_parser::FlatTaxon;

#[derive(Debug, Clone, Copy)]
pub struct LineageOptions {
    /// Also emit (and keep in paths) non-traditional ranks as `x__` levels.
    pub intermediate_ranks: bool,
    /// MPA values are report percentages instead of clade reads.
    pub use_percentages: bool,
    /// MPA names have spaces replaced with `_` (Krona always replaces them).
    pub replace_spaces: bool,
    /// Single-report MPA gets a `#Classification` header line.
    pub display_header: bool,
}

impl Default for LineageOptions {
    fn default() -> Self {
        Self {
            intermediate_ranks: false,
            use_percentages: false,
            replace_spaces: true,
            display_header: false,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct MpaRow {
    pub path: String,
    /// Value exactly as written: clade reads, or the percentage formatted the
    /// way Python prints a float.
    pub value: String,
}

#[derive(Debug, Clone, PartialEq)]
pub struct KronaRow {
    pub count: u64,
    pub path: Vec<String>,
}

/// Ranks that kreport2mpa keeps by default.
const MPA_MAIN_RANKS: [&str; 9] = ["R", "K", "D", "P", "C", "O", "F", "G", "S"];
/// Ranks that kreport2krona keeps by default (kingdom and root are not).
const KRONA_MAIN_RANKS: [&str; 7] = ["D", "P", "C", "O", "F", "G", "S"];

/// Tracks the ancestors of the current report line from its indentation,
/// as KrakenTools does with `curr_path` / `prev_lvl_num`.
struct LineagePath {
    tokens: Vec<String>,
    previous_depth: Option<usize>,
}

impl LineagePath {
    fn new() -> Self {
        Self {
            tokens: Vec::new(),
            previous_depth: None,
        }
    }

    /// Pop back to the parent of a line at `depth`. Returns false for the
    /// first line, which has no parent.
    fn enter(&mut self, depth: usize) -> bool {
        let Some(previous) = self.previous_depth else {
            return false;
        };
        let mut previous = previous as isize;
        while (depth as isize) < previous + 1 && !self.tokens.is_empty() {
            previous -= 1;
            self.tokens.pop();
        }
        true
    }

    fn push(&mut self, token: String, depth: usize) {
        self.tokens.push(token);
        self.previous_depth = Some(depth);
    }
}

fn is_intermediate(token: &str) -> bool {
    token.starts_with('x')
}

fn mpa_token(row: &FlatTaxon, replace_spaces: bool) -> String {
    let prefix = if MPA_MAIN_RANKS.contains(&row.rank.as_str()) {
        row.rank.to_ascii_lowercase()
    } else {
        "x".to_string()
    };
    let name = if replace_spaces {
        row.name.replace(' ', "_")
    } else {
        row.name.clone()
    };
    format!("{prefix}__{name}")
}

/// Format a float the way Python's `str(float)` does for report percentages.
fn python_float(value: f64) -> String {
    if value.is_finite() && value.fract() == 0.0 && value.abs() < 1e16 {
        format!("{value:.1}")
    } else {
        format!("{value}")
    }
}

/// Build kreport2mpa rows for one report.
pub fn mpa_rows(rows: &[FlatTaxon], options: LineageOptions) -> Vec<MpaRow> {
    let mut output = Vec::new();
    let mut path = LineagePath::new();
    for row in rows {
        if row.rank == "U" {
            continue;
        }
        let token = mpa_token(row, options.replace_spaces);
        if path.enter(row.depth) && (options.intermediate_ranks || !is_intermediate(&token)) {
            let mut full = String::new();
            for ancestor in &path.tokens {
                if (options.intermediate_ranks || !is_intermediate(ancestor))
                    && !ancestor.starts_with('r')
                {
                    full.push_str(ancestor);
                    full.push('|');
                }
            }
            full.push_str(&token);
            let value = if options.use_percentages {
                python_float(row.percentage)
            } else {
                row.clade_reads.to_string()
            };
            output.push(MpaRow { path: full, value });
        }
        path.push(token, row.depth);
    }
    output
}

fn krona_token(row: &FlatTaxon) -> String {
    let prefix = match row.rank.as_str() {
        "D" => "k".to_string(),
        rank if KRONA_MAIN_RANKS.contains(&rank) => rank.to_ascii_lowercase(),
        _ => "x".to_string(),
    };
    format!("{prefix}__{}", row.name.replace(' ', "_"))
}

/// Build kreport2krona rows for one report.
///
/// Rows carry direct reads. By default only traditional ranks are written and
/// the direct reads of other ranks are credited to their nearest traditional
/// ancestor; with `intermediate_ranks` every line is written as is.
pub fn krona_rows(rows: &[FlatTaxon], options: LineageOptions) -> Vec<KronaRow> {
    if options.intermediate_ranks {
        krona_rows_all(rows)
    } else {
        krona_rows_main(rows)
    }
}

fn krona_rows_all(rows: &[FlatTaxon]) -> Vec<KronaRow> {
    let mut output = Vec::with_capacity(rows.len());
    let mut path = LineagePath::new();
    for row in rows {
        if row.rank == "U" {
            output.push(KronaRow {
                count: row.direct_reads,
                path: vec!["Unclassified".to_string()],
            });
            continue;
        }
        let token = krona_token(row);
        let mut full: Vec<String> = Vec::new();
        if path.enter(row.depth) {
            full.extend(path.tokens.iter().filter(|t| !t.starts_with('r')).cloned());
        }
        full.push(token.clone());
        output.push(KronaRow {
            count: row.direct_reads,
            path: full,
        });
        path.push(token, row.depth);
    }
    output
}

fn krona_rows_main(rows: &[FlatTaxon]) -> Vec<KronaRow> {
    const UNCLASSIFIED: &str = "Unclassified";
    // KrakenTools keys reads by the path's last token.
    let mut reads: HashMap<String, u64> = HashMap::new();
    let mut paths: Vec<Vec<String>> = Vec::new();
    let mut path = LineagePath::new();

    for row in rows {
        if row.rank == "U" {
            reads.insert(UNCLASSIFIED.to_string(), row.direct_reads);
            paths.push(vec![UNCLASSIFIED.to_string()]);
            continue;
        }
        let token = krona_token(row);
        let first = !path.enter(row.depth);
        path.push(token.clone(), row.depth);

        if is_intermediate(&token) {
            if !first {
                if let Some(ancestor) = path.tokens.iter().rev().find(|t| !is_intermediate(t)) {
                    if let Some(count) = reads.get_mut(ancestor) {
                        *count = count.saturating_add(row.direct_reads);
                    }
                }
            }
            continue;
        }
        reads.insert(token, row.direct_reads);
        paths.push(path.tokens.clone());
    }

    paths
        .into_iter()
        .map(|full| {
            let count = full
                .last()
                .and_then(|last| reads.get(last))
                .copied()
                .unwrap_or(0);
            KronaRow {
                count,
                path: full
                    .into_iter()
                    .filter(|t| !t.starts_with('r') && !is_intermediate(t))
                    .collect(),
            }
        })
        .collect()
}

pub fn write_krona_file(
    rows: &[FlatTaxon],
    output_file: &str,
    options: LineageOptions,
) -> std::io::Result<()> {
    let mut writer = open_buf_writer(output_file)?;
    for row in krona_rows(rows, options) {
        write!(writer, "{}", row.count)?;
        for part in &row.path {
            write!(writer, "\t{part}")?;
        }
        writeln!(writer)?;
    }
    writer.finish()
}

/// Write MPA output for one or more `(sample name, report rows)` pairs.
///
/// One report gives kreport2mpa output (header only with `display_header`).
/// Several reports give what `combine_mpa.py` makes of the per-report tables
/// written with `--display-header`: a header naming every sample, and the
/// union of lineages in combine_mpa's order.
pub fn write_mpa(
    samples: &[(String, Vec<FlatTaxon>)],
    output_file: &str,
    options: LineageOptions,
) -> std::io::Result<()> {
    let mut writer = open_buf_writer(output_file)?;

    if let [(name, rows)] = samples {
        if options.display_header {
            writeln!(writer, "#Classification\t{name}")?;
        }
        for row in mpa_rows(rows, options) {
            writeln!(writer, "{}\t{}", row.path, row.value)?;
        }
        return writer.finish();
    }

    let mut combined = MpaCombiner::default();
    for (_, rows) in samples {
        combined.add_sample(mpa_rows(rows, options));
    }
    let names: Vec<&str> = samples.iter().map(|(name, _)| name.as_str()).collect();
    combined.write(&mut writer, &names)?;
    writer.finish()
}

/// [`write_mpa`] for report files, named by their file names. Reports are
/// read in parallel a batch at a time and merged as they come, so only one
/// batch of reports is in memory at once.
pub fn write_mpa_files(
    files: &[String],
    output_file: &str,
    options: LineageOptions,
) -> std::io::Result<()> {
    let read = |file: &String| {
        crate::krk_parser::collect_flat_taxons(file, None).map_err(|error| {
            std::io::Error::new(
                error.kind(),
                format!("Error parsing Kraken2 report file '{file}': {error}"),
            )
        })
    };
    let names: Vec<&str> = files
        .iter()
        .map(|file| {
            std::path::Path::new(file)
                .file_name()
                .and_then(|name| name.to_str())
                .unwrap_or(file)
        })
        .collect();
    if let [file] = files {
        let samples = [(names[0].to_string(), read(file)?)];
        return write_mpa(&samples, output_file, options);
    }
    let mut writer = open_buf_writer(output_file)?;
    let mut combined = MpaCombiner::default();
    for_each_in_order(
        files,
        |file| read(file).map(|rows| mpa_rows(&rows, options)),
        |rows| {
            combined.add_sample(rows);
            Ok(())
        },
    )?;
    combined.write(&mut writer, &names)?;
    writer.finish()
}

/// Per-sample MPA rows merged following `combine_mpa.py`: lineages are
/// attached to their most specific known ancestor, top-level lineages keep
/// their first-seen order, and children are written depth-first in reverse
/// order of first appearance. Samples are added one at a time, in order.
#[derive(Default)]
struct MpaCombiner {
    ids: FastMap<Box<str>, u32>,
    paths: Vec<Box<str>>,
    /// Per lineage, its values as (sample, value), by sample.
    cells: Vec<Vec<(u32, Box<str>)>>,
    children: Vec<Vec<u32>>,
    edges: FastSet<(u32, u32)>,
    top_level: Vec<u32>,
    samples: u32,
}

impl MpaCombiner {
    fn add_sample(&mut self, rows: Vec<MpaRow>) {
        let sample = self.samples;
        self.samples += 1;
        for row in rows {
            let path = row.path.as_str();
            let parent = path
                .match_indices('|')
                .filter_map(|(position, _)| self.ids.get(&path[..position]).copied())
                .next_back();
            let (id, new) = match self.ids.get(path) {
                Some(&id) => (id, false),
                None => {
                    let id = self.paths.len() as u32;
                    self.ids.insert(path.into(), id);
                    self.paths.push(path.into());
                    self.cells.push(Vec::new());
                    self.children.push(Vec::new());
                    (id, true)
                }
            };
            match parent {
                Some(parent) => {
                    if self.edges.insert((parent, id)) {
                        self.children[parent as usize].push(id);
                    }
                }
                None if new => self.top_level.push(id),
                None => {}
            }
            let cells = &mut self.cells[id as usize];
            let value = row.value.into_boxed_str();
            match cells.last_mut() {
                Some(last) if last.0 == sample => last.1 = value,
                _ => cells.push((sample, value)),
            }
        }
    }

    fn write<W: Write>(&self, writer: &mut W, names: &[&str]) -> std::io::Result<()> {
        let mut line = Vec::new();
        line.extend_from_slice(b"#Classification");
        for name in names {
            line.push(b'\t');
            line.extend_from_slice(name.as_bytes());
        }
        line.push(b'\n');
        writer.write_all(&line)?;
        let mut queue: std::collections::VecDeque<u32> = self.top_level.iter().copied().collect();
        while let Some(id) = queue.pop_front() {
            for &child in &self.children[id as usize] {
                queue.push_front(child);
            }
            line.clear();
            line.extend_from_slice(self.paths[id as usize].as_bytes());
            let mut cells = self.cells[id as usize].iter().peekable();
            for sample in 0..self.samples {
                line.push(b'\t');
                match cells.next_if(|cell| cell.0 == sample) {
                    Some((_, value)) => line.extend_from_slice(value.as_bytes()),
                    None => line.push(b'0'),
                }
            }
            line.push(b'\n');
            writer.write_all(&line)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(rank: &str, depth: usize, name: &str, clade: u64, direct: u64) -> FlatTaxon {
        FlatTaxon {
            percentage: clade as f64,
            clade_reads: clade,
            direct_reads: direct,
            rank: rank.to_string(),
            taxid: 0,
            name: name.to_string(),
            depth,
        }
    }

    fn sample_rows() -> Vec<FlatTaxon> {
        vec![
            row("U", 0, "unclassified", 10, 10),
            row("R", 0, "root", 100, 2),
            row("D", 1, "Bacteria", 98, 0),
            row("P", 2, "PhylumA", 50, 0),
            row("P1", 3, "SubA", 50, 50),
            row("P", 2, "PhylumB", 48, 0),
            row("S", 3, "Species B", 48, 40),
            row("S1", 4, "Strain B1", 8, 8),
        ]
    }

    #[test]
    fn mpa_skips_unclassified_root_and_intermediate_ranks() {
        let rows = mpa_rows(&sample_rows(), LineageOptions::default());
        let paths: Vec<_> = rows
            .iter()
            .map(|r| (r.path.as_str(), r.value.as_str()))
            .collect();
        assert_eq!(
            paths,
            vec![
                ("d__Bacteria", "98"),
                ("d__Bacteria|p__PhylumA", "50"),
                ("d__Bacteria|p__PhylumB", "48"),
                ("d__Bacteria|p__PhylumB|s__Species_B", "48"),
            ]
        );
    }

    #[test]
    fn krona_credits_hidden_ranks_to_their_traditional_ancestor() {
        let rows = krona_rows(&sample_rows(), LineageOptions::default());
        let text: Vec<String> = rows
            .iter()
            .map(|r| format!("{}\t{}", r.count, r.path.join("\t")))
            .collect();
        assert_eq!(
            text,
            vec![
                "10\tUnclassified",
                "0\tk__Bacteria",
                "50\tk__Bacteria\tp__PhylumA",
                "0\tk__Bacteria\tp__PhylumB",
                "48\tk__Bacteria\tp__PhylumB\ts__Species_B",
            ]
        );
    }

    #[test]
    fn python_float_matches_str_float() {
        assert_eq!(python_float(100.0), "100.0");
        assert_eq!(python_float(0.0), "0.0");
        assert_eq!(python_float(12.34), "12.34");
        assert_eq!(python_float(0.5), "0.5");
    }
}
