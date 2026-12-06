//! Filter report taxa by minimizer evidence and negative controls.
//!
//! False-positive taxa in Kraken2 reports typically gather their reads from
//! a handful of k-mers: many reads, few distinct minimizers. Kraken2's
//! `--report-minimizer-data` adds the clade's minimizer count and an estimate
//! of its distinct minimizers (columns 4 and 5), and KrakenUniq reports carry
//! the clade's unique k-mers (column 4); filtering on them is the usual
//! remedy (Breitwieser et al. 2018; Lu et al. 2022). Thresholds depend on the
//! database, read length and depth, so calibrate them with negative controls.
//!
//! Negative controls (extraction blanks, no-template controls) catch
//! contamination from reagents and the lab: with control reports, a taxon is
//! kept only if its share of the sample's reads is at least `control_fold`
//! times its highest share in any control, the reads-per-million ratio used
//! in clinical metagenomics. Taxa absent from the controls pass.
//!
//! A taxon is dropped when it fails a threshold and no descendant is kept;
//! its direct reads move to its nearest kept ancestor. Clade counts,
//! percentages and minimizer columns of the kept taxa are clade totals and
//! stay as they are; only the direct-read column changes. Unclassified and
//! root rows are always kept.

use std::error::Error;
use std::io::{BufRead, Write};

use crate::hash::FastMap;
use crate::io_util::{open_buf_reader, open_buf_writer};
use crate::krk_parser::{iter_flat_taxons, parse_line};
use crate::ranks::RankNormalizer;

#[derive(Debug, Clone, Default)]
pub struct ReportFilter {
    /// Minimum distinct minimizers (Kraken2) or unique k-mers (KrakenUniq).
    pub min_distinct: Option<u64>,
    /// Minimum clade reads.
    pub min_reads: Option<u64>,
    /// Minimum distinct minimizers per clade read.
    pub min_distinct_per_read: Option<f64>,
    /// Only taxa whose rank code starts with one of these are filtered
    /// (`S` covers `S1`, `S2`, ...); empty filters every rank.
    pub ranks: Vec<String>,
    /// Negative controls: taxa must reach `control_fold` times their share
    /// of reads in the controls.
    pub controls: Option<ControlProfile>,
    pub control_fold: f64,
}

/// Highest share of all reads (clade reads / reads, unclassified
/// included) of each taxon in a set of negative-control reports.
#[derive(Debug, Clone, Default)]
pub struct ControlProfile {
    shares: FastMap<u32, f64>,
}

impl ControlProfile {
    /// Read Kraken2 or KrakenUniq reports of negative controls.
    pub fn from_reports(paths: &[String]) -> Result<Self, Box<dyn Error>> {
        let mut profile = Self::default();
        for path in paths {
            let mut clades: Vec<(u32, u64)> = Vec::new();
            let mut total = 0_u64;
            let mut top_depth = usize::MAX;
            iter_flat_taxons(path, None, |taxon| {
                // Reads: the clades of the top-level rows (root and
                // unclassified).
                if taxon.depth < top_depth {
                    top_depth = taxon.depth;
                    total = 0;
                }
                if taxon.depth == top_depth {
                    total += taxon.clade_reads;
                }
                clades.push((taxon.taxid, taxon.clade_reads));
            })
            .map_err(|error| format!("Error reading control report '{path}': {error}"))?;
            if total == 0 {
                continue;
            }
            for (taxid, clade) in clades {
                let share = clade as f64 / total as f64;
                let highest = profile.shares.entry(taxid).or_insert(0.0);
                *highest = highest.max(share);
            }
        }
        Ok(profile)
    }

    /// Highest share of reads of `taxid` in the controls (0 if absent).
    pub fn share(&self, taxid: u32) -> f64 {
        self.shares.get(&taxid).copied().unwrap_or(0.0)
    }
}

/// Totals of a [`filter_report`] run.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct FilterSummary {
    pub taxa: usize,
    pub removed: usize,
    /// Direct reads moved from removed taxa to their kept ancestors.
    pub moved_reads: u64,
}

struct Row {
    /// The line without its line ending.
    line: Vec<u8>,
    /// None for comment/header lines, copied as they are.
    taxon: Option<Taxon>,
}

struct Taxon {
    depth: usize,
    taxid: u32,
    rank: String,
    clade_reads: u64,
    direct_reads: u64,
    /// Distinct minimizers / unique k-mers of the clade, when reported.
    distinct: Option<u64>,
    parent: Option<usize>,
}

/// Distinct minimizers (8-column Kraken2 report) or unique k-mers
/// (KrakenUniq) of a report line.
fn distinct_column(fields: &[&[u8]]) -> Option<u64> {
    let number = |bytes: &[u8]| std::str::from_utf8(bytes).ok()?.trim().parse::<u64>().ok();
    match fields.len() {
        8 => number(fields[4]),
        // KrakenUniq: %, reads, taxReads, kmers, dup, cov, taxID, rank, name.
        9 if number(fields[6]).is_some() => number(fields[3]),
        _ => None,
    }
}

impl ReportFilter {
    fn applies_to(&self, rank: &str) -> bool {
        self.ranks.is_empty()
            || self
                .ranks
                .iter()
                .any(|prefix| rank.starts_with(prefix.as_str()))
    }

    /// Whether `taxon` passes in a sample of `total_reads`; `None` when a
    /// minimizer threshold applies but the report has no minimizer data.
    fn passes(&self, taxon: &Taxon, total_reads: u64) -> Option<bool> {
        if taxon.taxid <= 1
            || taxon.rank == "U"
            || taxon.rank == "R"
            || !self.applies_to(&taxon.rank)
        {
            return Some(true);
        }
        if self.min_reads.is_some_and(|min| taxon.clade_reads < min) {
            return Some(false);
        }
        if let Some(controls) = &self.controls {
            let control = controls.share(taxon.taxid);
            let share = match total_reads {
                0 => 0.0,
                total => taxon.clade_reads as f64 / total as f64,
            };
            if control > 0.0 && share < self.control_fold * control {
                return Some(false);
            }
        }
        if self.min_distinct.is_some() || self.min_distinct_per_read.is_some() {
            let distinct = taxon.distinct?;
            if self.min_distinct.is_some_and(|min| distinct < min) {
                return Some(false);
            }
            if let Some(min) = self.min_distinct_per_read {
                if taxon.clade_reads > 0 && (distinct as f64 / taxon.clade_reads as f64) < min {
                    return Some(false);
                }
            }
        }
        Some(true)
    }
}

fn read_rows(path: &str) -> Result<Vec<Row>, Box<dyn Error>> {
    let mut reader = open_buf_reader(path)?;
    let mut rows: Vec<Row> = Vec::new();
    // Ancestors of the current row: (depth, row index).
    let mut stack: Vec<(usize, usize)> = Vec::new();
    let mut ranks = RankNormalizer::new();
    let mut line = Vec::new();
    while reader.read_until(b'\n', &mut line)? != 0 {
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        let is_header = matches!(line.first(), None | Some(b'#') | Some(b'%'));
        let entry = if is_header {
            None
        } else {
            parse_line(&line, None)
        };
        let taxon = entry.map(|mut entry| {
            // Rank codes as every other reader sees them; the line itself
            // is written unchanged.
            ranks.normalize(entry.depth, entry.taxid, &entry.name, &mut entry.rank);
            let fields: Vec<&[u8]> = line.split(|byte| *byte == b'\t').collect();
            while stack.last().is_some_and(|(depth, _)| *depth >= entry.depth) {
                stack.pop();
            }
            Taxon {
                depth: entry.depth,
                taxid: entry.taxid,
                rank: entry.rank,
                clade_reads: entry.clade_reads,
                direct_reads: entry.direct_reads,
                distinct: distinct_column(&fields),
                parent: stack.last().map(|(_, index)| *index),
            }
        });
        if let Some(taxon) = &taxon {
            stack.push((taxon.depth, rows.len()));
        }
        rows.push(Row {
            line: std::mem::take(&mut line),
            taxon,
        });
    }
    Ok(rows)
}

/// Replace the direct-read column (the third) of a report line.
fn with_direct_reads(line: &[u8], direct: u64) -> Vec<u8> {
    let mut fields = line.splitn(4, |byte| *byte == b'\t');
    let (Some(percentage), Some(clade), Some(_), Some(rest)) =
        (fields.next(), fields.next(), fields.next(), fields.next())
    else {
        return line.to_vec();
    };
    let mut out = Vec::with_capacity(line.len() + 4);
    out.extend_from_slice(percentage);
    out.push(b'\t');
    out.extend_from_slice(clade);
    out.push(b'\t');
    out.extend_from_slice(direct.to_string().as_bytes());
    out.push(b'\t');
    out.extend_from_slice(rest);
    out
}

/// Filter the taxa of a Kraken2 or KrakenUniq report and write the result
/// in the same layout.
pub fn filter_report(
    input: &str,
    output: &str,
    filter: &ReportFilter,
) -> Result<FilterSummary, Box<dyn Error>> {
    let rows = read_rows(input)?;
    // Reads in the sample: the clades of the top-level rows (root and
    // unclassified).
    let total_reads: u64 = rows
        .iter()
        .filter_map(|row| row.taxon.as_ref())
        .filter(|taxon| taxon.parent.is_none())
        .map(|taxon| taxon.clade_reads)
        .sum();
    let mut keep = vec![true; rows.len()];
    let mut summary = FilterSummary::default();
    for (index, row) in rows.iter().enumerate() {
        if let Some(taxon) = &row.taxon {
            summary.taxa += 1;
            keep[index] = filter.passes(taxon, total_reads).ok_or_else(|| {
                format!(
                    "'{input}' has no minimizer data (taxid {}): minimizer thresholds need a \
                     report from kraken2 --report-minimizer-data, or a KrakenUniq report",
                    taxon.taxid
                )
            })?;
        }
    }
    // Keep the ancestors of kept taxa (children follow their parent).
    for index in (0..rows.len()).rev() {
        if keep[index] {
            if let Some(parent) = rows[index].taxon.as_ref().and_then(|taxon| taxon.parent) {
                keep[parent] = true;
            }
        }
    }
    // Move direct reads of dropped taxa to their nearest kept ancestor.
    let mut direct: Vec<u64> = rows
        .iter()
        .map(|row| row.taxon.as_ref().map_or(0, |taxon| taxon.direct_reads))
        .collect();
    for (index, row) in rows.iter().enumerate() {
        let Some(taxon) = &row.taxon else { continue };
        if keep[index] {
            continue;
        }
        summary.removed += 1;
        summary.moved_reads += taxon.direct_reads;
        let mut ancestor = taxon.parent;
        while let Some(candidate) = ancestor {
            if keep[candidate] {
                direct[candidate] += taxon.direct_reads;
                break;
            }
            ancestor = rows[candidate]
                .taxon
                .as_ref()
                .and_then(|taxon| taxon.parent);
        }
    }

    let mut writer = open_buf_writer(output)?;
    for (index, row) in rows.iter().enumerate() {
        if !keep[index] {
            continue;
        }
        match &row.taxon {
            Some(taxon) if direct[index] != taxon.direct_reads => {
                writer.write_all(&with_direct_reads(&row.line, direct[index]))?;
            }
            _ => writer.write_all(&row.line)?,
        }
        writer.write_all(b"\n")?;
    }
    writer.finish()?;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replaces_only_the_direct_column() {
        assert_eq!(
            with_direct_reads(b" 10.00\t100\t5\t900\t80\tG\t561\t  Escherichia", 12),
            b" 10.00\t100\t12\t900\t80\tG\t561\t  Escherichia".to_vec()
        );
    }

    #[test]
    fn reads_distinct_minimizers_from_both_layouts() {
        let kraken2: Vec<&[u8]> = vec![b"1.0", b"10", b"2", b"300", b"120", b"S", b"562", b"x"];
        assert_eq!(distinct_column(&kraken2), Some(120));
        let krakenuniq: Vec<&[u8]> = vec![
            b"1.0", b"10", b"2", b"450", b"1.1", b"0.01", b"562", b"species", b"x",
        ];
        assert_eq!(distinct_column(&krakenuniq), Some(450));
        let plain: Vec<&[u8]> = vec![b"1.0", b"10", b"2", b"S", b"562", b"x"];
        assert_eq!(distinct_column(&plain), None);
    }
}
