use crate::io_util::open_buf_writer;
use std::cmp::Reverse;
use std::collections::HashMap;
use std::error::Error;
use std::hash::BuildHasher;
use std::io::Write;

use crate::hash::{FastMap, FastSet};
use crate::ktaxonomy::KTaxonomy;
use crate::logkrk_parser::aggregate_taxid_counts;

const UNCLASSIFIED_TAXID: u32 = 0;

#[derive(Debug, Clone)]
struct ReportNode {
    taxid: u32,
    rank: String,
    level: usize,
    name: String,
    direct_reads: u64,
    clade_reads: u64,
    children: Vec<u32>,
}

/// Build a Kraken-style report from a classification log and condensed taxonomy.
///
/// The output matches KrakenTools `make_kreport.py`: only taxa with at least
/// one read in their clade are written, children are ordered by clade reads
/// (descending; ties in reverse taxonomy-file order) and percentages use
/// `%6.2f`. Two deliberate differences: taxids that appear in the log but not
/// in the taxonomy are reported directly under the root with rank `-` and a
/// warning (KrakenTools aborts), and with `use_read_len` percentages are
/// relative to the total length (KrakenTools divides by the read count).
pub fn make_kreport(
    log_path: &str,
    taxonomy_path: &str,
    output_path: &str,
    use_read_len: bool,
) -> Result<(), Box<dyn Error>> {
    let taxonomy = KTaxonomy::from_file(taxonomy_path)?;
    let direct_counts = aggregate_taxid_counts(log_path, use_read_len)?;
    write_kreport(taxonomy, &direct_counts, log_path, output_path)
}

/// Write a Kraken report for direct read counts per taxid (taxid 0 is
/// unclassified), in `make_kreport.py` layout. `source` names the counts'
/// origin in warnings.
pub fn write_kreport<S: BuildHasher>(
    taxonomy: KTaxonomy,
    direct_counts: &HashMap<u32, u64, S>,
    source: &str,
    output_path: &str,
) -> Result<(), Box<dyn Error>> {
    let root_id = find_root(&taxonomy);

    let mut nodes: FastMap<u32, ReportNode> = taxonomy
        .nodes
        .into_iter()
        .map(|(taxid, node)| {
            (
                taxid,
                ReportNode {
                    taxid,
                    rank: node.rank,
                    level: node.level,
                    name: node.name,
                    direct_reads: direct_counts.get(&taxid).copied().unwrap_or(0),
                    clade_reads: 0,
                    children: node.children,
                },
            )
        })
        .collect();
    nodes.entry(root_id).or_insert_with(|| ReportNode {
        taxid: root_id,
        rank: "R".to_string(),
        level: 0,
        name: "root".to_string(),
        direct_reads: direct_counts.get(&root_id).copied().unwrap_or(0),
        clade_reads: 0,
        children: Vec::new(),
    });

    if let Some(&count) = direct_counts.get(&UNCLASSIFIED_TAXID) {
        nodes.entry(UNCLASSIFIED_TAXID).or_insert(ReportNode {
            taxid: UNCLASSIFIED_TAXID,
            rank: "U".to_string(),
            level: 0,
            name: "unclassified".to_string(),
            direct_reads: count,
            clade_reads: 0,
            children: Vec::new(),
        });
    }

    // Taxids observed in the log but missing from the taxonomy hang from root.
    let mut missing: Vec<u32> = direct_counts
        .keys()
        .copied()
        .filter(|taxid| !nodes.contains_key(taxid))
        .collect();
    missing.sort_unstable();
    if !missing.is_empty() {
        eprintln!(
            "Warning: {} taxid(s) in '{}' are missing from the taxonomy and are reported under root: {}",
            missing.len(),
            source,
            preview(&missing)
        );
        let child_level = nodes[&root_id].level + 1;
        for &taxid in &missing {
            nodes.insert(
                taxid,
                ReportNode {
                    taxid,
                    rank: "-".to_string(),
                    level: child_level,
                    name: format!("taxid_{taxid}"),
                    direct_reads: direct_counts[&taxid],
                    clade_reads: 0,
                    children: Vec::new(),
                },
            );
        }
        if let Some(root) = nodes.get_mut(&root_id) {
            root.children.extend(missing.iter().copied());
        }
    }

    propagate_clade(root_id, &mut nodes);
    propagate_clade(UNCLASSIFIED_TAXID, &mut nodes);

    let total_reads = direct_counts
        .values()
        .fold(0_u64, |sum, count| sum.saturating_add(*count));
    let reported = nodes
        .get(&root_id)
        .map_or(0, |node| node.clade_reads)
        .saturating_add(
            nodes
                .get(&UNCLASSIFIED_TAXID)
                .map_or(0, |node| node.clade_reads),
        );
    if reported < total_reads {
        eprintln!(
            "Warning: {} read(s) are assigned to taxa that are not connected to the taxonomy root and are not listed in the report",
            total_reads - reported
        );
    }

    let mut writer = open_buf_writer(output_path)?;
    let total_reads = total_reads.max(1);
    if let Some(unclassified) = nodes.get(&UNCLASSIFIED_TAXID) {
        if unclassified.clade_reads > 0 {
            write_node(&mut writer, unclassified, total_reads)?;
        }
    }
    write_preorder(&mut writer, root_id, &nodes, total_reads)?;
    writer.finish()?;
    Ok(())
}

/// Taxid 1 when present; otherwise the smallest taxid without a known parent.
fn find_root(taxonomy: &KTaxonomy) -> u32 {
    if taxonomy.nodes.contains_key(&1) {
        return 1;
    }
    taxonomy
        .nodes
        .values()
        .filter(|node| {
            node.taxid != UNCLASSIFIED_TAXID
                && (node.parent == node.taxid || !taxonomy.nodes.contains_key(&node.parent))
        })
        .map(|node| node.taxid)
        .min()
        .unwrap_or(1)
}

fn preview(taxids: &[u32]) -> String {
    const SHOWN: usize = 10;
    let mut text = taxids
        .iter()
        .take(SHOWN)
        .map(u32::to_string)
        .collect::<Vec<_>>()
        .join(", ");
    if taxids.len() > SHOWN {
        text.push_str(", ...");
    }
    text
}

/// Fill `clade_reads` for the subtree under `start` (iterative post-order).
fn propagate_clade(start: u32, nodes: &mut FastMap<u32, ReportNode>) {
    if !nodes.contains_key(&start) {
        return;
    }
    let mut order = Vec::new();
    let mut visited = FastSet::default();
    let mut stack = vec![start];
    while let Some(taxid) = stack.pop() {
        if !visited.insert(taxid) {
            continue;
        }
        if let Some(node) = nodes.get(&taxid) {
            order.push(taxid);
            stack.extend(node.children.iter().copied());
        }
    }
    for &taxid in order.iter().rev() {
        let node = &nodes[&taxid];
        let clade = node
            .children
            .iter()
            .filter_map(|child| nodes.get(child))
            .fold(node.direct_reads, |sum, child| {
                sum.saturating_add(child.clade_reads)
            });
        if let Some(node) = nodes.get_mut(&taxid) {
            node.clade_reads = clade;
        }
    }
}

fn write_preorder(
    writer: &mut impl Write,
    start: u32,
    nodes: &FastMap<u32, ReportNode>,
    total_reads: u64,
) -> Result<(), Box<dyn Error>> {
    let mut visited = FastSet::default();
    let mut stack = vec![start];
    while let Some(taxid) = stack.pop() {
        let Some(node) = nodes.get(&taxid) else {
            continue;
        };
        if node.clade_reads == 0 || taxid == UNCLASSIFIED_TAXID || !visited.insert(taxid) {
            continue;
        }
        write_node(writer, node, total_reads)?;
        // Children are listed in taxonomy-file order; KrakenTools sorts them
        // ascending (stable) and pushes each to the front of its queue, which
        // yields descending clade reads with ties in reverse file order.
        let mut children: Vec<(usize, &ReportNode)> = node
            .children
            .iter()
            .filter_map(|child| nodes.get(child))
            .filter(|child| child.clade_reads > 0)
            .enumerate()
            .collect();
        children.sort_by_key(|(position, child)| (Reverse(child.clade_reads), Reverse(*position)));
        stack.extend(children.iter().rev().map(|(_, child)| child.taxid));
    }
    Ok(())
}

fn write_node(
    writer: &mut impl Write,
    node: &ReportNode,
    total_reads: u64,
) -> Result<(), Box<dyn Error>> {
    let percentage = (node.clade_reads as f64 / total_reads as f64) * 100.0;
    writeln!(
        writer,
        "{percentage:6.2}\t{}\t{}\t{}\t{}\t{:indent$}{}",
        node.clade_reads,
        node.direct_reads,
        node.rank,
        node.taxid,
        "",
        node.name,
        indent = node.level * 2
    )?;
    Ok(())
}
