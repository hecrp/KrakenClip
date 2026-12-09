//! Port of KrakenTools' `make_ktaxonomy.py`: condense an NCBI-style taxonomy
//! (`nodes.dmp`, `names.dmp`) to the taxa a Kraken database uses
//! (`seqid2taxid.map`) and write the `taxid | parent | rank | level | name`
//! file read by `make-kreport`.

use std::collections::VecDeque;
use std::error::Error;
use std::io::{Read, Write};

use memchr::{memchr_iter, memmem, memrchr};
use rayon::prelude::*;

use crate::hash::{FastMap, FastSet};
use crate::io_util::{open_buf_reader, open_buf_writer};
use crate::ranks::{code_for_rank_name, derived_code};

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

/// Bytes read and parsed at a time: large enough to keep every thread busy,
/// small enough not to hold a whole `names.dmp` in memory.
const BLOCK_SIZE: u64 = 16 << 20;

/// Parse the lines of a file with `parse` on all threads, a block at a time,
/// and call `visit` with each parsed line in file order.
fn for_each_parsed_line<T, P, V>(path: &str, parse: P, visit: V) -> std::io::Result<()>
where
    T: Send,
    P: Fn(&[u8]) -> Option<T> + Sync,
    V: FnMut(T),
{
    parse_blocks(open_buf_reader(path)?, BLOCK_SIZE, parse, visit)
}

fn parse_blocks<R, T, P, V>(
    mut reader: R,
    block_size: u64,
    parse: P,
    mut visit: V,
) -> std::io::Result<()>
where
    R: Read,
    T: Send,
    P: Fn(&[u8]) -> Option<T> + Sync,
    V: FnMut(T),
{
    let parts = rayon::current_num_threads() * 4;
    let mut block: Vec<u8> = Vec::new();
    loop {
        let read = (&mut reader).take(block_size).read_to_end(&mut block)?;
        let end = if read == 0 {
            block.len()
        } else {
            match memrchr(b'\n', &block) {
                Some(position) => position + 1,
                // A line longer than a block: read on.
                None => continue,
            }
        };
        let parsed: Vec<Vec<T>> = line_chunks(&block[..end], parts)
            .into_par_iter()
            .map(|chunk| {
                chunk
                    .split(|byte| *byte == b'\n')
                    .filter_map(|line| parse(trim_line(line)))
                    .collect()
            })
            .collect();
        parsed.into_iter().flatten().for_each(&mut visit);
        block.drain(..end);
        if read == 0 {
            return Ok(());
        }
    }
}

/// Split `data` into about `parts` pieces, each ending at a line end.
fn line_chunks(data: &[u8], parts: usize) -> Vec<&[u8]> {
    let target = data.len() / parts.max(1) + 1;
    let mut chunks = Vec::with_capacity(parts + 1);
    let mut start = 0;
    let mut next = target;
    for newline in memchr_iter(b'\n', data) {
        if newline + 1 >= next {
            chunks.push(&data[start..=newline]);
            start = newline + 1;
            next = start + target;
        }
    }
    if start < data.len() {
        chunks.push(&data[start..]);
    }
    chunks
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
    // Size the index from nodes.dmp (~2.7 million taxa, about 100 bytes
    // per line in NCBI's dump) to avoid rehashing it as it grows.
    let mut index: FastMap<u32, usize> = FastMap::default();
    index.reserve(std::fs::metadata(nodes_path).map_or(0, |meta| meta.len() / 100) as usize);
    // Nodes listed before their parent are linked after the whole file is
    // read, in file order, as make_ktaxonomy.py does.
    let mut deferred: Vec<usize> = Vec::new();
    let parse_node = |line: &[u8]| {
        let [taxid, parent, rank] = dmp_fields::<3>(line)?;
        let taxid = parse_taxid(taxid)?;
        let code = if taxid == ROOT_TAXID {
            Some("R")
        } else {
            std::str::from_utf8(rank)
                .ok()
                .and_then(|rank| code_for_rank_name(rank, !raw_ranks))
        };
        Some((taxid, parse_taxid(parent)?, code))
    };
    for_each_parsed_line(nodes_path, parse_node, |(taxid, parent, code)| {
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
            return;
        }
        match index.get(&parent) {
            Some(&parent_position) if parent != taxid => {
                nodes[parent_position].children.push(position);
            }
            _ => deferred.push(position),
        }
    })?;
    for position in deferred {
        let parent = nodes[position].parent;
        match index.get(&parent) {
            Some(&parent_position) => nodes[parent_position].children.push(position),
            None => eprintln!("Warning: parent {parent} not found in '{nodes_path}'"),
        }
    }

    // Leaves: the taxids the database's sequences are assigned to.
    let mut leaves: Vec<usize> = Vec::new();
    let mut seen_leaves: FastSet<u32> = FastSet::default();
    let parse_leaf = |line: &[u8]| {
        let last = line.rsplit(|byte| *byte == b'\t').next().unwrap_or(line);
        parse_taxid(last)
    };
    for_each_parsed_line(seqid2taxid_path, parse_leaf, |taxid| {
        if !seen_leaves.insert(taxid) {
            return;
        }
        match index.get(&taxid) {
            Some(&position) => leaves.push(position),
            None => {
                summary.missing_leaves += 1;
                eprintln!("Warning: node for {taxid} not found in '{nodes_path}'");
            }
        }
    })?;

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
    let scientific = memmem::Finder::new(b"scientific name");
    let parse_name = |line: &[u8]| {
        let [taxid, name] = dmp_fields::<2>(line)?;
        let position = *index.get(&parse_taxid(taxid)?)?;
        keep[position].then(|| {
            (
                position,
                String::from_utf8_lossy(name).into_owned(),
                scientific.find(line).is_some(),
            )
        })
    };
    for_each_parsed_line(names_path, parse_name, |(position, name, is_scientific)| {
        let node = &mut nodes[position];
        if node.name.is_empty() || is_scientific {
            node.name = name;
        }
    })?;

    // Breadth-first from the root, deriving codes for unranked taxa from
    // their parent: `X` -> `X1`, `X<n>` -> `X<n+1>`.
    let root = *index
        .get(&ROOT_TAXID)
        .ok_or_else(|| format!("root (taxid 1) not found in '{nodes_path}'"))?;
    let mut writer = open_buf_writer(output_path)?;
    let mut codes: FastMap<usize, String> = FastMap::default();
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_lines_in_order_across_block_ends() {
        let text = "1\n22\n\n333\n4444\n55555\n6";
        let expected = ["1", "22", "333", "4444", "55555", "6"];
        for block_size in [1, 2, 3, 7, 64] {
            let mut lines = Vec::new();
            parse_blocks(
                text.as_bytes(),
                block_size,
                |line| (!line.is_empty()).then(|| String::from_utf8(line.to_vec()).unwrap()),
                |line| lines.push(line),
            )
            .unwrap();
            assert_eq!(lines, expected, "block size {block_size}");
        }
    }

    #[test]
    fn line_chunks_end_at_line_ends() {
        let data = b"a\nbb\nccc\ndddd\ne";
        for parts in 1..8 {
            let chunks = line_chunks(data, parts);
            assert_eq!(chunks.concat(), data);
            for chunk in &chunks[..chunks.len() - 1] {
                assert_eq!(chunk.last(), Some(&b'\n'));
            }
        }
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
