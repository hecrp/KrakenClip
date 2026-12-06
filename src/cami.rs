//! CAMI Bioboxes taxonomic profiles (format 0.10.0), the input of OPAL and
//! of the CAMI benchmarking challenges.
//!
//! Each taxon at a CAMI rank is written with its lineage (`TAXPATH`,
//! `TAXPATHSN`) and the percentage of the sample in its clade. Ranks missing
//! from a lineage are left empty (`2||1236`), as the format requires.
//! Kraken rank codes map to CAMI ranks as D → superkingdom, P → phylum,
//! C → class, O → order, F → family, G → genus and S → species; other codes
//! (K, R, numbered ranks such as `S1`) are not written but still pass their
//! reads to the clades above them.

use std::io::Write;

use crate::io_util::open_buf_writer;
use crate::krk_parser::FlatTaxon;

pub const CAMI_VERSION: &str = "0.10.0";

/// Kraken rank codes and the CAMI ranks they are written as, in lineage
/// order.
const CAMI_RANKS: [(&str, &str); 7] = [
    ("D", "superkingdom"),
    ("P", "phylum"),
    ("C", "class"),
    ("O", "order"),
    ("F", "family"),
    ("G", "genus"),
    ("S", "species"),
];

#[derive(Debug, Clone, Copy, Default)]
pub struct CamiOptions {
    /// Percentages are of all reads, unclassified included, so each rank
    /// sums to the classified share; by default they are of classified
    /// reads.
    pub include_unclassified: bool,
    /// Taxa below this percentage are not written.
    pub min_percentage: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct CamiRow {
    pub taxid: u32,
    pub rank: &'static str,
    pub taxpath: String,
    pub taxpathsn: String,
    pub percentage: f64,
}

fn rank_index(code: &str) -> Option<usize> {
    CAMI_RANKS.iter().position(|(kraken, _)| *kraken == code)
}

/// `|` separates lineage entries and tabs separate columns, so neither may
/// appear in a name.
fn field_name(name: &str) -> String {
    name.trim()
        .chars()
        .map(|character| match character {
            '|' | '\t' | '\r' | '\n' => '_',
            other => other,
        })
        .collect()
}

/// SampleIDs may hold only `[A-Za-z0-9._]`.
pub fn sample_id(name: &str) -> String {
    let id: String = name
        .chars()
        .map(|character| {
            if character.is_ascii_alphanumeric() || matches!(character, '.' | '_') {
                character
            } else {
                '_'
            }
        })
        .collect();
    if id.is_empty() {
        "sample".to_string()
    } else {
        id
    }
}

/// Percentages with at most six decimals, without trailing zeros.
pub(crate) fn format_percentage(value: f64) -> String {
    let text = format!("{value:.6}");
    let text = text.trim_end_matches('0');
    text.strip_suffix('.').unwrap_or(text).to_string()
}

struct Ancestor {
    depth: usize,
    rank: Option<usize>,
    taxid: u32,
    name: String,
}

/// CAMI rows of one report, grouped by rank (superkingdom first) and in
/// report order within a rank.
pub fn cami_rows(rows: &[FlatTaxon], options: CamiOptions) -> Vec<CamiRow> {
    // Classified reads: the clade reads of the top-level taxa (the root).
    let mut classified = 0_u64;
    let mut unclassified = 0_u64;
    let mut min_depth = usize::MAX;
    for row in rows {
        if row.rank == "U" {
            unclassified += row.clade_reads;
        } else if row.depth < min_depth {
            min_depth = row.depth;
            classified = row.clade_reads;
        } else if row.depth == min_depth {
            classified += row.clade_reads;
        }
    }
    let total = if options.include_unclassified {
        classified + unclassified
    } else {
        classified
    };
    if total == 0 {
        return Vec::new();
    }

    let mut by_rank: Vec<Vec<CamiRow>> = vec![Vec::new(); CAMI_RANKS.len()];
    let mut stack: Vec<Ancestor> = Vec::new();
    for row in rows {
        if row.rank == "U" {
            continue;
        }
        while stack
            .last()
            .is_some_and(|ancestor| ancestor.depth >= row.depth)
        {
            stack.pop();
        }
        let rank = rank_index(&row.rank);
        stack.push(Ancestor {
            depth: row.depth,
            rank,
            taxid: row.taxid,
            name: field_name(&row.name),
        });
        let Some(rank) = rank else { continue };
        let percentage = row.clade_reads as f64 * 100.0 / total as f64;
        if row.clade_reads == 0
            || percentage < options.min_percentage
            || format_percentage(percentage) == "0"
        {
            continue;
        }

        // The lineage up to this taxon's rank; the taxon itself is last.
        let mut lineage: [Option<&Ancestor>; CAMI_RANKS.len()] = [None; CAMI_RANKS.len()];
        for ancestor in &stack {
            if let Some(index) = ancestor.rank.filter(|index| *index <= rank) {
                lineage[index] = Some(ancestor);
            }
        }
        let lineage = &lineage[..=rank];
        let join = |field: fn(&Ancestor) -> String| {
            lineage
                .iter()
                .map(|entry| entry.map(field).unwrap_or_default())
                .collect::<Vec<_>>()
                .join("|")
        };
        by_rank[rank].push(CamiRow {
            taxid: row.taxid,
            rank: CAMI_RANKS[rank].1,
            taxpath: join(|ancestor| ancestor.taxid.to_string()),
            taxpathsn: join(|ancestor| ancestor.name.clone()),
            percentage,
        });
    }
    by_rank.into_iter().flatten().collect()
}

/// Write a CAMI profile with one section per `(sample name, report rows)`,
/// separated by blank lines.
pub fn write_cami(
    samples: &[(String, Vec<FlatTaxon>)],
    output_file: &str,
    options: CamiOptions,
) -> std::io::Result<()> {
    let mut writer = open_buf_writer(output_file)?;
    write_cami_to(samples, &mut writer, options)?;
    writer.finish()
}

/// [`write_cami`] into any writer (an in-memory buffer, for instance).
pub fn write_cami_to<W: Write>(
    samples: &[(String, Vec<FlatTaxon>)],
    writer: &mut W,
    options: CamiOptions,
) -> std::io::Result<()> {
    let ranks: Vec<&str> = CAMI_RANKS.iter().map(|(_, rank)| *rank).collect();
    let ranks = ranks.join("|");
    for (index, (name, rows)) in samples.iter().enumerate() {
        if index > 0 {
            writeln!(writer)?;
        }
        writeln!(writer, "@SampleID:{}", sample_id(name))?;
        writeln!(writer, "@Version:{CAMI_VERSION}")?;
        writeln!(writer, "@Ranks:{ranks}")?;
        writeln!(writer)?;
        writeln!(writer, "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE")?;
        for row in cami_rows(rows, options) {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}",
                row.taxid,
                row.rank,
                row.taxpath,
                row.taxpathsn,
                format_percentage(row.percentage)
            )?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(rank: &str, depth: usize, taxid: u32, name: &str, clade: u64) -> FlatTaxon {
        FlatTaxon {
            percentage: 0.0,
            clade_reads: clade,
            direct_reads: 0,
            rank: rank.to_string(),
            taxid,
            name: name.to_string(),
            depth,
        }
    }

    fn report() -> Vec<FlatTaxon> {
        vec![
            row("U", 0, 0, "unclassified", 20),
            row("R", 0, 1, "root", 80),
            row("R1", 1, 131567, "cellular organisms", 80),
            row("D", 2, 2, "Bacteria", 80),
            row("P", 3, 1224, "Pseudomonadota", 60),
            // No class or order rank between phylum and family.
            row("F", 4, 543, "Enterobacteriaceae", 60),
            row("G", 5, 561, "Escherichia", 50),
            row("S", 6, 562, "Escherichia coli", 40),
            row("S1", 7, 83333, "Escherichia coli K-12", 10),
            row("G", 5, 620, "Shigella", 0),
            row("P", 3, 1239, "Bacillota", 20),
        ]
    }

    fn lines(rows: &[CamiRow]) -> Vec<String> {
        rows.iter()
            .map(|row| {
                format!(
                    "{}\t{}\t{}\t{}\t{}",
                    row.taxid,
                    row.rank,
                    row.taxpath,
                    row.taxpathsn,
                    format_percentage(row.percentage)
                )
            })
            .collect()
    }

    #[test]
    fn writes_lineages_with_empty_missing_ranks() {
        assert_eq!(
            lines(&cami_rows(&report(), CamiOptions::default())),
            vec![
                "2\tsuperkingdom\t2\tBacteria\t100",
                "1224\tphylum\t2|1224\tBacteria|Pseudomonadota\t75",
                "1239\tphylum\t2|1239\tBacteria|Bacillota\t25",
                "543\tfamily\t2|1224|||543\tBacteria|Pseudomonadota|||Enterobacteriaceae\t75",
                "561\tgenus\t2|1224|||543|561\t\
                 Bacteria|Pseudomonadota|||Enterobacteriaceae|Escherichia\t62.5",
                "562\tspecies\t2|1224|||543|561|562\t\
                 Bacteria|Pseudomonadota|||Enterobacteriaceae|Escherichia|Escherichia coli\t50",
            ]
        );
    }

    #[test]
    fn unclassified_reads_and_thresholds_lower_percentages() {
        let options = CamiOptions {
            include_unclassified: true,
            min_percentage: 30.0,
        };
        let rows = cami_rows(&report(), options);
        let values: Vec<(u32, String)> = rows
            .iter()
            .map(|row| (row.taxid, format_percentage(row.percentage)))
            .collect();
        assert_eq!(
            values,
            vec![
                (2, "80".to_string()),
                (1224, "60".to_string()),
                (543, "60".to_string()),
                (561, "50".to_string()),
                (562, "40".to_string()),
            ]
        );
    }

    #[test]
    fn sanitizes_identifiers_and_names() {
        assert_eq!(
            sample_id("run-1 (lane 2).kreport"),
            "run_1__lane_2_.kreport"
        );
        assert_eq!(sample_id(""), "sample");
        assert_eq!(field_name("  a|b\tc "), "a_b_c");
        assert_eq!(format_percentage(100.0), "100");
        assert_eq!(format_percentage(1.0 / 3.0), "0.333333");
        assert_eq!(format_percentage(1e-9), "0");
    }

    #[test]
    fn in_memory_profile_equals_the_file() {
        let samples = [("s1".to_string(), report()), ("s2".to_string(), report())];
        let options = CamiOptions::default();
        let mut buffer = Vec::new();
        write_cami_to(&samples, &mut buffer, options).unwrap();
        let file = tempfile::NamedTempFile::new().unwrap();
        let path = file.path().to_str().unwrap();
        write_cami(&samples, path, options).unwrap();
        assert_eq!(buffer, std::fs::read(path).unwrap());
        assert!(String::from_utf8(buffer)
            .unwrap()
            .starts_with("@SampleID:s1\n@Version:"));
    }
}
