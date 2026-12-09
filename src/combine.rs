//! `combine-kreports`: merge several Kraken reports into one table.
//!
//! The output reproduces KrakenTools `combine_kreports.py`: header lines,
//! `%0.4f` percentages over the reads of all samples, an unclassified line,
//! then the merged tree in depth-first order with children sorted by total
//! clade reads (descending). The tree is built from the reports in input
//! order, so a taxon keeps the parent, depth and name it had where it was
//! first seen.

use std::error::Error;
use std::io::Write;

use crate::hash::FastMap;
use crate::io_util::{open_buf_writer, push_decimal};
use crate::krk_parser::{collect_flat_taxons, FlatTaxon};
use crate::par::for_each_in_order;

const MAIN_LEVELS: [&str; 10] = ["U", "R", "D", "K", "P", "C", "O", "F", "G", "S"];

#[derive(Debug, Clone, Default)]
pub struct CombineOptions {
    /// Column names for the samples; `S1`, `S2`, ... when empty.
    pub sample_names: Vec<String>,
    /// Omit the `#` header lines.
    pub no_headers: bool,
    /// Only write the combined columns, not one pair per sample.
    pub only_combined: bool,
}

struct Node {
    taxid: u32,
    name: String,
    level_num: usize,
    level_id: String,
    tot_all: u64,
    tot_lvl: u64,
    /// `(sample, clade, direct)` reads of the samples that have the taxon,
    /// by sample index. Sparse: with many samples, most taxa are in few of
    /// them, and a slot per sample would dominate memory.
    per_sample: Vec<(u32, u64, u64)>,
    parent: Option<usize>,
    children: Vec<usize>,
}

impl Node {
    fn add_reads(&mut self, sample: usize, all_reads: u64, lvl_reads: u64) {
        // Reports are added in sample order, so a sample is either the last
        // entry (a taxon listed twice in one report: the later row wins, as
        // in KrakenTools) or a new one.
        let sample = sample as u32;
        match self.per_sample.last_mut() {
            Some(last) if last.0 == sample => *last = (sample, all_reads, lvl_reads),
            _ => self.per_sample.push((sample, all_reads, lvl_reads)),
        }
        self.tot_all = self.tot_all.saturating_add(all_reads);
        self.tot_lvl = self.tot_lvl.saturating_add(lvl_reads);
    }
}

#[derive(Default)]
struct CombinedTree {
    nodes: Vec<Node>,
    by_taxid: FastMap<u32, usize>,
    root: Option<usize>,
    total_reads: u64,
    unclassified_total: u64,
    unclassified: Vec<Option<u64>>,
}

impl CombinedTree {
    fn new(sample_count: usize) -> Self {
        Self {
            unclassified: vec![None; sample_count],
            ..Self::default()
        }
    }

    fn new_node(&mut self, row: &FlatTaxon, level_id: String, parent: Option<usize>) -> usize {
        let index = self.nodes.len();
        self.nodes.push(Node {
            taxid: row.taxid,
            name: row.name.clone(),
            level_num: row.depth,
            level_id,
            tot_all: 0,
            tot_lvl: 0,
            per_sample: Vec::new(),
            parent,
            children: Vec::new(),
        });
        self.by_taxid.insert(row.taxid, index);
        if let Some(parent) = parent {
            self.nodes[parent].children.push(index);
        }
        index
    }

    fn add_report(&mut self, sample: usize, rows: &[FlatTaxon]) {
        let mut prev: Option<usize> = None;
        for row in rows {
            let level_id = row.rank.as_str();
            self.total_reads = self.total_reads.saturating_add(row.direct_reads);

            if level_id == "U" {
                self.unclassified_total = self.unclassified_total.saturating_add(row.direct_reads);
                self.unclassified[sample] = Some(row.direct_reads);
                continue;
            }

            if row.taxid == 1 {
                let root = match self.root {
                    Some(root) => root,
                    None => {
                        let root = self.new_node(row, "R".to_string(), None);
                        self.root = Some(root);
                        root
                    }
                };
                self.nodes[root].add_reads(sample, row.clade_reads, row.direct_reads);
                prev = Some(root);
                continue;
            }

            // Walk up to the parent implied by the indentation.
            let mut parent = prev;
            while let Some(index) = parent {
                if self.nodes[index].level_num + 1 == row.depth {
                    break;
                }
                parent = self.nodes[index].parent;
            }
            let Some(parent) = parent else {
                // Not below the root (or the root is missing): KrakenTools
                // cannot place such rows either.
                continue;
            };

            if let Some(&existing) = self.by_taxid.get(&row.taxid) {
                self.nodes[existing].add_reads(sample, row.clade_reads, row.direct_reads);
                prev = Some(existing);
                continue;
            }

            let level_id = if level_id == "-" || level_id.len() > 1 {
                derived_level_id(&self.nodes[parent].level_id)
            } else {
                level_id.to_string()
            };
            let node = self.new_node(row, level_id, Some(parent));
            self.nodes[node].add_reads(sample, row.clade_reads, row.direct_reads);
            prev = Some(node);
        }
    }
}

/// Rank code for an unranked or sub-ranked taxon: `G` -> `G1`, `G1` -> `G2`.
fn derived_level_id(parent: &str) -> String {
    if MAIN_LEVELS.contains(&parent) {
        return format!("{parent}1");
    }
    let mut chars = parent.chars();
    match chars.next_back().and_then(|last| last.to_digit(10)) {
        Some(digit) => format!("{}{}", chars.as_str(), digit + 1),
        None => format!("{parent}1"),
    }
}

/// Combine multiple Kraken2 reports.
pub fn combine_kreports(
    input_files: &[String],
    output_file: &str,
    options: &CombineOptions,
) -> Result<(), Box<dyn Error>> {
    if input_files.is_empty() {
        return Err("at least one input report is required".into());
    }

    let sample_names: Vec<String> = if options.sample_names.is_empty() {
        (1..=input_files.len())
            .map(|index| format!("S{index}"))
            .collect()
    } else {
        if options.sample_names.len() != input_files.len() {
            return Err("sample-names count must match input report count".into());
        }
        options.sample_names.clone()
    };

    // Reports are parsed in parallel a batch at a time and merged in input
    // order, so only one batch of parsed rows is in memory at once.
    let mut tree = CombinedTree::new(input_files.len());
    let mut sample = 0;
    for_each_in_order(
        input_files,
        |file| {
            collect_flat_taxons(file, None)
                .map_err(|error| format!("Error parsing '{file}': {error}"))
        },
        |rows| {
            tree.add_report(sample, &rows);
            sample += 1;
            Ok(())
        },
    )?;

    let mut writer = open_buf_writer(output_file)?;
    write_combined(&mut writer, &tree, input_files, &sample_names, options)?;
    writer.finish()?;
    Ok(())
}

fn write_combined<W: Write>(
    writer: &mut W,
    tree: &CombinedTree,
    input_files: &[String],
    sample_names: &[String],
    options: &CombineOptions,
) -> std::io::Result<()> {
    let per_sample = !options.only_combined;
    let percent = |reads: u64| {
        if tree.total_reads == 0 {
            0.0
        } else {
            reads as f64 / tree.total_reads as f64 * 100.0
        }
    };

    if !options.no_headers {
        writeln!(writer, "#Number of Samples: {}", input_files.len())?;
        writeln!(writer, "#Total Number of Reads: {}", tree.total_reads)?;
        for (name, file) in sample_names.iter().zip(input_files) {
            writeln!(writer, "#{name}\t{file}")?;
        }
        write!(writer, "#perc\ttot_all\ttot_lvl")?;
        if per_sample {
            for name in sample_names {
                write!(writer, "\t{name}_all\t{name}_lvl")?;
            }
        }
        writeln!(writer, "\tlvl_type\ttaxid\tname")?;
    }

    let unclassified = tree.unclassified_total;
    write!(
        writer,
        "{:.4}\t{unclassified}\t{unclassified}\t",
        percent(unclassified)
    )?;
    if per_sample {
        for reads in &tree.unclassified {
            let reads = reads.unwrap_or(0);
            write!(writer, "{reads}\t{reads}\t")?;
        }
    }
    writeln!(writer, "U\t0\tunclassified")?;

    let Some(root) = tree.root else {
        return Ok(());
    };
    // Each line is built in a buffer with `push_decimal`: with many samples
    // the per-sample columns are most of the output.
    let samples = tree.unclassified.len();
    let mut line = Vec::new();
    let mut stack = vec![root];
    while let Some(index) = stack.pop() {
        let node = &tree.nodes[index];
        // Stable ascending sort, popped from the end: descending clade reads,
        // ties in reverse order of first appearance (as KrakenTools does).
        let mut children = node.children.clone();
        children.sort_by_key(|child| tree.nodes[*child].tot_all);
        stack.extend(children);

        line.clear();
        write!(line, "{:.4}\t", percent(node.tot_all))?;
        push_decimal(&mut line, node.tot_all);
        line.push(b'\t');
        push_decimal(&mut line, node.tot_lvl);
        line.push(b'\t');
        if per_sample {
            let mut present = node.per_sample.iter().peekable();
            for sample in 0..samples {
                match present.next_if(|entry| entry.0 as usize == sample) {
                    Some(&(_, all, lvl)) => {
                        push_decimal(&mut line, all);
                        line.push(b'\t');
                        push_decimal(&mut line, lvl);
                        line.push(b'\t');
                    }
                    None => line.extend_from_slice(b"0\t0\t"),
                }
            }
        }
        line.extend_from_slice(node.level_id.as_bytes());
        line.push(b'\t');
        push_decimal(&mut line, u64::from(node.taxid));
        line.push(b'\t');
        for _ in 0..node.level_num {
            line.extend_from_slice(b"  ");
        }
        line.extend_from_slice(node.name.as_bytes());
        line.push(b'\n');
        writer.write_all(&line)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derived_level_ids_follow_krakentools() {
        assert_eq!(derived_level_id("G"), "G1");
        assert_eq!(derived_level_id("G1"), "G2");
        assert_eq!(derived_level_id("S9"), "S10");
        assert_eq!(derived_level_id("R"), "R1");
    }
}
