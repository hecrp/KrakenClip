//! Long ("tidy") tables of Kraken reports: one row per sample and taxon,
//! ready for R (`readr`, dplyr) or pandas without reshaping.
//!
//! Columns: `sample`, `taxid`, `parent_taxid` (empty for top-level rows),
//! `rank`, `name`, `clade_reads`, `direct_reads` and `percentage`, the
//! clade's share of all the sample's reads (unclassified included) with up
//! to six decimals, computed from the counts rather than copied from the
//! report's two-decimal column.

use std::io::Write;

use crate::cami::format_percentage;
use crate::io_util::open_buf_writer;
use crate::krk_parser::FlatTaxon;

pub const LONG_TABLE_HEADER: &str =
    "sample\ttaxid\tparent_taxid\trank\tname\tclade_reads\tdirect_reads\tpercentage";

/// Write the rows of every `(sample name, report rows)` pair. With `rank`,
/// only taxa of that exact rank code are written (`K` selects `D`, as
/// elsewhere).
pub fn write_long_table(
    samples: &[(String, Vec<FlatTaxon>)],
    output_file: &str,
    rank: Option<&str>,
) -> std::io::Result<()> {
    let rank = rank.map(|rank| if rank == "K" { "D" } else { rank });
    let mut writer = open_buf_writer(output_file)?;
    writeln!(writer, "{LONG_TABLE_HEADER}")?;
    // Ancestors of the current row: (depth, taxid).
    let mut stack: Vec<(usize, u32)> = Vec::new();
    for (sample, rows) in samples {
        let top_depth = rows.iter().map(|row| row.depth).min().unwrap_or(0);
        let total: u64 = rows
            .iter()
            .filter(|row| row.depth == top_depth)
            .map(|row| row.clade_reads)
            .sum();
        stack.clear();
        for row in rows {
            while stack.last().is_some_and(|(depth, _)| *depth >= row.depth) {
                stack.pop();
            }
            let parent = stack.last().map(|(_, taxid)| *taxid);
            stack.push((row.depth, row.taxid));
            if rank.is_some_and(|rank| rank != row.rank) {
                continue;
            }
            let percentage = match total {
                0 => 0.0,
                total => row.clade_reads as f64 * 100.0 / total as f64,
            };
            write!(writer, "{sample}\t{}\t", row.taxid)?;
            if let Some(parent) = parent {
                write!(writer, "{parent}")?;
            }
            writeln!(
                writer,
                "\t{}\t{}\t{}\t{}\t{}",
                row.rank,
                row.name.replace(['\t', '\n', '\r'], " "),
                row.clade_reads,
                row.direct_reads,
                format_percentage(percentage)
            )?;
        }
    }
    writer.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn row(rank: &str, depth: usize, taxid: u32, clade: u64, direct: u64) -> FlatTaxon {
        FlatTaxon {
            percentage: 0.0,
            clade_reads: clade,
            direct_reads: direct,
            rank: rank.to_string(),
            taxid,
            name: format!("taxon {taxid}"),
            depth,
        }
    }

    #[test]
    fn writes_parents_and_shares_of_all_reads() {
        let rows = vec![
            row("U", 0, 0, 1, 1),
            row("R", 0, 1, 2, 0),
            row("D", 1, 2, 2, 1),
            row("S", 2, 562, 1, 1),
        ];
        let file = tempfile::NamedTempFile::new().unwrap();
        let path = file.path().to_str().unwrap();
        write_long_table(&[("a".to_string(), rows.clone())], path, None).unwrap();
        assert_eq!(
            std::fs::read_to_string(path).unwrap(),
            format!(
                "{LONG_TABLE_HEADER}\n\
                 a\t0\t\tU\ttaxon 0\t1\t1\t33.333333\n\
                 a\t1\t\tR\ttaxon 1\t2\t0\t66.666667\n\
                 a\t2\t1\tD\ttaxon 2\t2\t1\t66.666667\n\
                 a\t562\t2\tS\ttaxon 562\t1\t1\t33.333333\n"
            )
        );
        write_long_table(&[("a".to_string(), rows)], path, Some("K")).unwrap();
        assert_eq!(
            std::fs::read_to_string(path).unwrap(),
            format!("{LONG_TABLE_HEADER}\na\t2\t1\tD\ttaxon 2\t2\t1\t66.666667\n")
        );
    }
}
