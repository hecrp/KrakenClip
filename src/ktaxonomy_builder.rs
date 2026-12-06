//! Port of KrakenTools' `make_ktaxonomy.py`: condense an NCBI-style taxonomy
//! (`nodes.dmp`, `names.dmp`) to the taxa a Kraken database uses
//! (`seqid2taxid.map`) and write the `taxid | parent | rank | level | name`
//! file read by `make-kreport`.

use std::collections::{HashMap, HashSet, VecDeque};
use std::error::Error;
use std::io::{BufRead, Write};

use memchr::memmem;

use crate::io_util::{open_buf_reader, open_buf_writer};

const ROOT_TAXID: u32 = 1;
const DMP_SEPARATOR: &[u8] = b"\t|\t";

struct Node {
    taxid: u32,
    parent: u32,
    /// Rank code from the rank name, or `None` (written as `-` by
    /// make_ktaxonomy.py) until it is derived from the parent while printing.
    code: Option<&'static str>,
    name: String,
    children: Vec<usize>,
}

/// Summary of a `make_ktaxonomy` run.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct KTaxonomySummary {
    pub nodes_read: usize,
    pub taxa_written: usize,
    pub missing_leaves: usize,
    pub unlinked: usize,
}

/// Rank code for an NCBI rank name. `domain` (NCBI's name for
/// `superkingdom` since 2025) maps to `D` unless `raw_ranks` is set, in which
/// case the output matches make_ktaxonomy.py exactly.
fn rank_code(rank: &[u8], raw_ranks: bool) -> Option<&'static str> {
    Some(match rank {
        b"superkingdom" => "D",
        b"domain" if !raw_ranks => "D",
        b"phylum" => "P",
        b"class" => "C",
        b"order" => "O",
        b"family" => "F",
        b"genus" => "G",
        b"species" => "S",
        _ => return None,
    })
}

/// Split a `.dmp` line into its first `N` `\t|\t`-separated fields.
fn dmp_fields<const N: usize>(line: &[u8]) -> Option<[&[u8]; N]> {
    let mut fields = [&line[..0]; N];
    let mut rest = line;
    for (index, field) in fields.iter_mut().enumerate() {
        match memmem::find(rest, DMP_SEPARATOR) {
            Some(end) => {
                *field = &rest[..end];
                rest = &rest[end + DMP_SEPARATOR.len()..];
            }
            None if index + 1 == N => *field = rest,
            None => return None,
        }
    }
    Some(fields)
}

fn parse_taxid(bytes: &[u8]) -> Option<u32> {
    std::str::from_utf8(bytes).ok()?.trim().parse().ok()
}

fn trim_line(line: &[u8]) -> &[u8] {
    line.trim_ascii()
}

/// Build the condensed taxonomy. Output (order, levels, rank codes, names)
/// matches make_ktaxonomy.py; problems it reports as `ERROR:` lines are
/// reported as warnings on stderr and counted in the summary.
pub fn make_ktaxonomy(
    nodes_path: &str,
    names_path: &str,
    seqid2taxid_path: &str,
    output_path: &str,
    raw_ranks: bool,
) -> Result<KTaxonomySummary, Box<dyn Error>> {
    let mut summary = KTaxonomySummary::default();
    let mut nodes: Vec<Node> = Vec::new();
    let mut index: HashMap<u32, usize> = HashMap::new();
    // Nodes listed before their parent are linked after the whole file is
    // read, in file order, as make_ktaxonomy.py does.
    let mut deferred: Vec<usize> = Vec::new();
    let mut line = Vec::with_capacity(256);

    let mut reader = open_buf_reader(nodes_path)?;
    while reader.read_until(b'\n', &mut line)? != 0 {
        let fields = dmp_fields::<3>(trim_line(&line));
        let parsed = fields.and_then(|[taxid, parent, rank]| {
            let taxid = parse_taxid(taxid)?;
            let code = if taxid == ROOT_TAXID {
                Some("R")
            } else {
                rank_code(rank, raw_ranks)
            };
            Some((taxid, parse_taxid(parent)?, code))
        });
        line.clear();
        let Some((taxid, parent, code)) = parsed else {
            continue;
        };
        summary.nodes_read += 1;
        let position = nodes.len();
        nodes.push(Node {
            taxid,
            parent,
            code,
            name: String::new(),
            children: Vec::new(),
        });
        index.insert(taxid, position);
        if taxid == ROOT_TAXID {
            continue;
        }
        match index.get(&parent) {
            Some(&parent_position) if parent != taxid => {
                nodes[parent_position].children.push(position);
            }
            _ => deferred.push(position),
        }
    }
    for position in deferred {
        let parent = nodes[position].parent;
        match index.get(&parent) {
            Some(&parent_position) => nodes[parent_position].children.push(position),
            None => eprintln!("Warning: parent {parent} not found in '{nodes_path}'"),
        }
    }

    // Leaves: the taxids the database's sequences are assigned to.
    let mut leaves: Vec<usize> = Vec::new();
    let mut seen_leaves: HashSet<u32> = HashSet::new();
    let mut reader = open_buf_reader(seqid2taxid_path)?;
    while reader.read_until(b'\n', &mut line)? != 0 {
        let text = trim_line(&line);
        let last = text.rsplit(|byte| *byte == b'\t').next().unwrap_or(text);
        let taxid = parse_taxid(last);
        line.clear();
        let Some(taxid) = taxid else {
            continue;
        };
        if !seen_leaves.insert(taxid) {
            continue;
        }
        match index.get(&taxid) {
            Some(&position) => leaves.push(position),
            None => {
                summary.missing_leaves += 1;
                eprintln!("Warning: node for {taxid} not found in '{nodes_path}'");
            }
        }
    }

    // Keep the leaves and every ancestor up to the root.
    let mut keep = vec![false; nodes.len()];
    for leaf in leaves {
        let mut current = Some(leaf);
        while let Some(position) = current {
            if std::mem::replace(&mut keep[position], true) {
                break;
            }
            let node = &nodes[position];
            current = (node.taxid != ROOT_TAXID)
                .then(|| index.get(&node.parent).copied())
                .flatten()
                .filter(|parent| *parent != position);
        }
    }

    // Names: the first listed, replaced by the scientific name.
    let mut reader = open_buf_reader(names_path)?;
    let scientific = memmem::Finder::new(b"scientific name");
    while reader.read_until(b'\n', &mut line)? != 0 {
        let text = trim_line(&line);
        if let Some([taxid, name]) = dmp_fields::<2>(text) {
            if let Some(&position) = parse_taxid(taxid).and_then(|taxid| index.get(&taxid)) {
                let node = &mut nodes[position];
                if keep[position] && (node.name.is_empty() || scientific.find(text).is_some()) {
                    node.name = String::from_utf8_lossy(name).into_owned();
                }
            }
        }
        line.clear();
    }

    // Breadth-first from the root, deriving codes for unranked taxa from
    // their parent: `X` -> `X1`, `X<n>` -> `X<n+1>`.
    let root = *index
        .get(&ROOT_TAXID)
        .ok_or_else(|| format!("root (taxid 1) not found in '{nodes_path}'"))?;
    let mut writer = open_buf_writer(output_path)?;
    let mut codes: HashMap<usize, String> = HashMap::new();
    codes.insert(root, "R".to_string());
    let mut printed = vec![false; nodes.len()];
    let mut queue = VecDeque::from([(root, 0_usize)]);
    while let Some((position, level)) = queue.pop_front() {
        if std::mem::replace(&mut printed[position], true) {
            continue;
        }
        let node = &nodes[position];
        let code = codes.remove(&position).unwrap_or_default();
        let parent = if node.taxid == ROOT_TAXID {
            ROOT_TAXID
        } else {
            node.parent
        };
        writeln!(
            writer,
            "{}\t|\t{}\t|\t{}\t|\t{}\t|\t{}",
            node.taxid, parent, code, level, node.name
        )?;
        summary.taxa_written += 1;
        for &child in &node.children {
            if !keep[child] || printed[child] {
                continue;
            }
            let child_code = match nodes[child].code {
                Some(code) => code.to_string(),
                None => derived_code(&code),
            };
            codes.insert(child, child_code);
            queue.push_back((child, level + 1));
        }
    }
    writer.finish()?;

    summary.unlinked = keep
        .iter()
        .zip(&printed)
        .filter(|(kept, printed)| **kept && !**printed)
        .count();
    if summary.unlinked > 0 {
        eprintln!(
            "Warning: {} taxa are not linked to the root and were not written",
            summary.unlinked
        );
    }
    Ok(summary)
}

/// Code of an unranked child of a taxon coded `parent`.
fn derived_code(parent: &str) -> String {
    let mut chars = parent.chars();
    let letter = chars.next().unwrap_or('R');
    let depth: u32 = chars.as_str().parse().unwrap_or(0);
    format!("{letter}{}", depth + 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derives_codes_like_make_ktaxonomy() {
        assert_eq!(derived_code("R"), "R1");
        assert_eq!(derived_code("D1"), "D2");
        assert_eq!(derived_code("S9"), "S10");
    }

    #[test]
    fn splits_dmp_fields() {
        let line = b"562\t|\t561\t|\tspecies\t|\tEC\t|";
        let [taxid, parent, rank] = dmp_fields::<3>(line).unwrap();
        assert_eq!(
            (taxid, parent, rank),
            (&b"562"[..], &b"561"[..], &b"species"[..])
        );
        assert!(dmp_fields::<3>(b"1\t|\t1").is_none());
    }
}
