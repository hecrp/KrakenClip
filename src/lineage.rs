use std::fs::File;
use std::io::{BufWriter, Write};

use crate::krk_parser::{KrakenReport, TaxonEntry};

const BUFFER_SIZE: usize = 256 * 1024;

#[derive(Debug, Clone, Copy)]
pub struct LineageOptions {
    pub intermediate_ranks: bool,
    pub use_percentages: bool,
    pub replace_spaces: bool,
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
    pub value: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct KronaRow {
    pub count: u64,
    pub path: Vec<String>,
}

fn is_standard_rank(rank: &str) -> bool {
    matches!(
        rank.chars().next(),
        Some('U' | 'R' | 'D' | 'K' | 'P' | 'C' | 'O' | 'F' | 'G' | 'S')
    ) && (rank.len() == 1
        || (rank.starts_with('S') && rank.chars().nth(1).is_some_and(|c| c.is_ascii_digit()))
        || (rank.starts_with('G') && rank.chars().nth(1).is_some_and(|c| c.is_ascii_digit())))
}

fn mpa_prefix(rank: &str) -> String {
    match rank.chars().next().unwrap_or('x') {
        'U' => "u".to_string(),
        'R' => "r".to_string(),
        'D' | 'K' => "d".to_string(),
        'P' => "p".to_string(),
        'C' => "c".to_string(),
        'O' => "o".to_string(),
        'F' => "f".to_string(),
        'G' => "g".to_string(),
        'S' => {
            if rank.len() > 1 {
                format!("s{}", &rank[1..])
            } else {
                "s".to_string()
            }
        }
        _ => "x".to_string(),
    }
}

fn format_name(name: &str, replace_spaces: bool) -> String {
    if replace_spaces {
        name.replace(' ', "_")
    } else {
        name.to_string()
    }
}

fn lineage_token(rank: &str, name: &str, replace_spaces: bool) -> String {
    format!(
        "{}__{}",
        mpa_prefix(rank),
        format_name(name, replace_spaces)
    )
}

/// Build KrakenTools-compatible MPA rows for one report.
pub fn mpa_rows(report: &KrakenReport, options: LineageOptions) -> Vec<MpaRow> {
    let mut rows = Vec::new();
    let mut stack: Vec<String> = Vec::new();

    if let Some(ref unclassified) = report.unclassified {
        walk_mpa(unclassified, &mut stack, options, &mut rows);
    }
    walk_mpa(&report.root, &mut stack, options, &mut rows);
    rows
}

fn walk_mpa(
    node: &TaxonEntry,
    stack: &mut Vec<String>,
    options: LineageOptions,
    rows: &mut Vec<MpaRow>,
) {
    // Root is traversed for structure but omitted from MetaPhlAn-style paths.
    let include = node.rank != "R"
        && (options.intermediate_ranks || is_standard_rank(&node.rank) || node.rank == "U");
    let pushed = if include {
        let token = lineage_token(&node.rank, &node.name, options.replace_spaces);
        stack.push(token);
        true
    } else {
        false
    };

    if include {
        let value = if options.use_percentages {
            node.percentage as f64
        } else {
            node.clade_reads as f64
        };
        rows.push(MpaRow {
            path: stack.join("|"),
            value,
        });
    }

    for child in &node.children {
        walk_mpa(child, stack, options, rows);
    }

    if pushed {
        stack.pop();
    }
}

/// Build KrakenTools-compatible Krona rows for one report.
///
/// Rows carry direct reads. When intermediate ranks are hidden, the direct
/// reads of a hidden taxon are credited to its nearest visible ancestor, so
/// no reads are lost and none are attributed to an unrelated taxon.
pub fn krona_rows(report: &KrakenReport, options: LineageOptions) -> Vec<KronaRow> {
    let mut rows = Vec::new();
    let mut keep_empty = Vec::new();
    let mut stack: Vec<String> = Vec::new();

    if let Some(ref unclassified) = report.unclassified {
        walk_krona(
            unclassified,
            &mut stack,
            options,
            None,
            &mut rows,
            &mut keep_empty,
        );
    }
    walk_krona(
        &report.root,
        &mut stack,
        options,
        None,
        &mut rows,
        &mut keep_empty,
    );

    rows.into_iter()
        .zip(keep_empty)
        .filter(|(row, keep_empty)| row.count > 0 || *keep_empty)
        .map(|(row, _)| row)
        .collect()
}

fn walk_krona(
    node: &TaxonEntry,
    stack: &mut Vec<String>,
    options: LineageOptions,
    visible_ancestor: Option<usize>,
    rows: &mut Vec<KronaRow>,
    keep_empty: &mut Vec<bool>,
) {
    let standard = is_standard_rank(&node.rank) || node.rank == "U";
    let include = options.intermediate_ranks || standard;

    let row_for_children = if include {
        stack.push(node.name.clone());
        rows.push(KronaRow {
            count: node.direct_reads,
            path: stack.clone(),
        });
        // Leaves are emitted even without reads so the taxon stays visible.
        keep_empty.push(node.children.is_empty());
        Some(rows.len() - 1)
    } else {
        if let Some(index) = visible_ancestor {
            rows[index].count = rows[index].count.saturating_add(node.direct_reads);
        }
        visible_ancestor
    };

    for child in &node.children {
        walk_krona(child, stack, options, row_for_children, rows, keep_empty);
    }

    if include {
        stack.pop();
    }
}

pub fn write_mpa_file(
    report: &KrakenReport,
    output_file: &str,
    sample_name: Option<&str>,
    options: LineageOptions,
) -> std::io::Result<()> {
    let file = File::create(output_file)?;
    let mut writer = BufWriter::with_capacity(BUFFER_SIZE, file);
    if options.display_header {
        let name = sample_name.unwrap_or("Sample");
        writeln!(writer, "#Classification\t{name}")?;
    }
    for row in mpa_rows(report, options) {
        writeln!(writer, "{}\t{:.0}", row.path, row.value)?;
    }
    writer.flush()
}

pub fn write_krona_file(
    report: &KrakenReport,
    output_file: &str,
    options: LineageOptions,
) -> std::io::Result<()> {
    let file = File::create(output_file)?;
    let mut writer = BufWriter::with_capacity(BUFFER_SIZE, file);
    for row in krona_rows(report, options) {
        write!(writer, "{}", row.count)?;
        for part in &row.path {
            write!(writer, "\t{part}")?;
        }
        writeln!(writer)?;
    }
    writer.flush()
}

/// Merge one or more single-sample MPA tables by lineage path.
pub fn write_combined_mpa(
    reports: &[(String, KrakenReport)],
    output_file: &str,
    options: LineageOptions,
) -> std::io::Result<()> {
    use std::collections::{BTreeMap, BTreeSet};

    let mut paths = BTreeSet::new();
    let mut values: Vec<BTreeMap<String, f64>> = Vec::with_capacity(reports.len());
    for (_, report) in reports {
        let mut map = BTreeMap::new();
        for row in mpa_rows(report, options) {
            paths.insert(row.path.clone());
            map.insert(row.path, row.value);
        }
        values.push(map);
    }

    let file = File::create(output_file)?;
    let mut writer = BufWriter::with_capacity(BUFFER_SIZE, file);
    // A single report follows kreport2mpa (header only on request); merged
    // tables always need the header to name their sample columns.
    if reports.len() > 1 || options.display_header {
        write!(writer, "#Classification")?;
        for (sample, _) in reports {
            write!(writer, "\t{sample}")?;
        }
        writeln!(writer)?;
    }

    for path in paths {
        write!(writer, "{path}")?;
        for map in &values {
            let value = map.get(&path).copied().unwrap_or(0.0);
            write!(writer, "\t{value:.0}")?;
        }
        writeln!(writer)?;
    }
    writer.flush()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::krk_parser::TaxonEntry;

    fn sample_report() -> KrakenReport {
        let alpha = TaxonEntry::new(
            40.0,
            400,
            400,
            "S".to_string(),
            3,
            "Species alpha".to_string(),
            2,
        );
        let beta = TaxonEntry::new(
            30.0,
            300,
            300,
            "S".to_string(),
            4,
            "Species beta".to_string(),
            2,
        );
        let mut bacteria =
            TaxonEntry::new(90.0, 900, 0, "D".to_string(), 2, "Bacteria".to_string(), 1);
        bacteria.children.push(alpha);
        bacteria.children.push(beta);
        let mut root = TaxonEntry::new(90.0, 900, 0, "R".to_string(), 1, "root".to_string(), 0);
        root.children.push(bacteria);
        let unclassified = TaxonEntry::new(
            10.0,
            100,
            100,
            "U".to_string(),
            0,
            "unclassified".to_string(),
            0,
        );
        KrakenReport {
            index: crate::krk_parser::TaxonIndex::from_tree(&root, Some(&unclassified)),
            root,
            unclassified: Some(unclassified),
        }
    }

    #[test]
    fn mpa_emits_full_lineage_paths() {
        let rows = mpa_rows(&sample_report(), LineageOptions::default());
        assert!(rows
            .iter()
            .any(|row| row.path == "u__unclassified" && row.value == 100.0));
        assert!(rows
            .iter()
            .any(|row| row.path == "d__Bacteria|s__Species_alpha" && row.value == 400.0));
    }

    #[test]
    fn krona_credits_hidden_ranks_to_their_visible_ancestor() {
        // PhylumA (P) -> SubphylumA (P1, 50 direct reads, hidden by default),
        // followed by an unrelated PhylumB subtree.
        let subphylum = TaxonEntry::new(50.0, 50, 50, "P1".to_string(), 11, "SubA".to_string(), 3);
        let mut phylum_a =
            TaxonEntry::new(50.0, 50, 0, "P".to_string(), 10, "PhylumA".to_string(), 2);
        phylum_a.children.push(subphylum);
        let species_b =
            TaxonEntry::new(50.0, 50, 50, "S".to_string(), 21, "SpeciesB".to_string(), 3);
        let mut phylum_b =
            TaxonEntry::new(50.0, 50, 0, "P".to_string(), 20, "PhylumB".to_string(), 2);
        phylum_b.children.push(species_b);
        let mut bacteria =
            TaxonEntry::new(100.0, 100, 0, "D".to_string(), 2, "Bacteria".to_string(), 1);
        bacteria.children.push(phylum_a);
        bacteria.children.push(phylum_b);
        let mut root = TaxonEntry::new(100.0, 100, 0, "R".to_string(), 1, "root".to_string(), 0);
        root.children.push(bacteria);
        let report = KrakenReport {
            index: crate::krk_parser::TaxonIndex::from_tree(&root, None),
            root,
            unclassified: None,
        };

        let path = |parts: &[&str]| parts.iter().map(|p| p.to_string()).collect::<Vec<_>>();
        let rows = krona_rows(&report, LineageOptions::default());
        assert_eq!(
            rows,
            vec![
                KronaRow {
                    count: 50,
                    path: path(&["root", "Bacteria", "PhylumA"]),
                },
                KronaRow {
                    count: 50,
                    path: path(&["root", "Bacteria", "PhylumB", "SpeciesB"]),
                },
            ]
        );

        let with_intermediate = krona_rows(
            &report,
            LineageOptions {
                intermediate_ranks: true,
                ..LineageOptions::default()
            },
        );
        assert!(with_intermediate.contains(&KronaRow {
            count: 50,
            path: path(&["root", "Bacteria", "PhylumA", "SubA"]),
        }));
        assert_eq!(
            with_intermediate.iter().map(|row| row.count).sum::<u64>(),
            100
        );
    }

    #[test]
    fn krona_uses_direct_reads_and_path() {
        let rows = krona_rows(&sample_report(), LineageOptions::default());
        assert!(rows.iter().any(|row| {
            row.count == 400
                && row.path
                    == vec![
                        "root".to_string(),
                        "Bacteria".to_string(),
                        "Species alpha".to_string(),
                    ]
        }));
    }
}
