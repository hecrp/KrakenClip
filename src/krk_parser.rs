use memchr::memchr_iter;
use std::collections::{HashMap, HashSet};
use std::io::BufRead;
use std::time::Instant;

use crate::io_util::{open_buf_reader, open_buf_writer};
use crate::ranks::RankNormalizer;

const TAB_CHAR: u8 = b'\t';
const SPACE_CHAR: u8 = b' ';
const NEWLINE_CHAR: u8 = b'\n';

/// Node in the taxonomic tree produced from a Kraken2 report.
#[derive(Debug, Clone)]
pub struct TaxonEntry {
    pub percentage: f64,
    pub clade_reads: u64,
    pub direct_reads: u64,
    pub rank: String,
    pub taxid: u32,
    pub name: String,
    pub depth: usize,
    pub children: Vec<TaxonEntry>,
}

impl TaxonEntry {
    pub fn new(
        percentage: f64,
        clade_reads: u64,
        direct_reads: u64,
        rank: String,
        taxid: u32,
        name: String,
        depth: usize,
    ) -> Self {
        Self {
            percentage,
            clade_reads,
            direct_reads,
            rank,
            taxid,
            name,
            depth,
            children: Vec::new(),
        }
    }

    #[inline]
    pub fn level(&self) -> usize {
        self.depth
    }

    #[inline]
    pub fn taxon_id(&self) -> u64 {
        self.taxid as u64
    }

    #[inline]
    pub fn clade_fragments(&self) -> u64 {
        self.clade_reads
    }

    #[inline]
    pub fn direct_fragments(&self) -> u64 {
        self.direct_reads
    }

    #[inline]
    pub fn rank_code(&self) -> &str {
        &self.rank
    }
}

/// Indexed taxonomic hierarchy for O(1) parent/child lookups.
#[derive(Debug, Default, Clone)]
pub struct TaxonIndex {
    parents: HashMap<u32, u32>,
    children: HashMap<u32, Vec<u32>>,
}

impl TaxonIndex {
    pub fn from_tree(root: &TaxonEntry, unclassified: Option<&TaxonEntry>) -> Self {
        let mut index = Self::default();
        if let Some(node) = unclassified {
            Self::index_node(node, None, &mut index);
        }
        Self::index_node(root, None, &mut index);
        index
    }

    fn index_node(node: &TaxonEntry, parent: Option<u32>, index: &mut Self) {
        if let Some(parent_id) = parent {
            index.parents.insert(node.taxid, parent_id);
        }
        if !node.children.is_empty() {
            index.children.insert(
                node.taxid,
                node.children.iter().map(|child| child.taxid).collect(),
            );
        }
        for child in &node.children {
            Self::index_node(child, Some(node.taxid), index);
        }
    }

    pub fn all_descendants(&self, taxid: u32) -> HashSet<u32> {
        let mut result = HashSet::new();
        let mut stack = Vec::new();
        if let Some(children) = self.children.get(&taxid) {
            stack.extend(children.iter().copied());
        }
        while let Some(current) = stack.pop() {
            if result.insert(current) {
                if let Some(children) = self.children.get(&current) {
                    stack.extend(children.iter().copied());
                }
            }
        }
        result
    }

    pub fn all_ancestors(&self, taxid: u32) -> HashSet<u32> {
        let mut result = HashSet::new();
        let mut current = taxid;
        while let Some(&parent) = self.parents.get(&current) {
            result.insert(parent);
            current = parent;
        }
        result
    }
}

/// Complete Kraken report with hierarchy and lookup index.
#[derive(Debug)]
pub struct KrakenReport {
    pub root: TaxonEntry,
    pub unclassified: Option<TaxonEntry>,
    pub index: TaxonIndex,
}

impl Default for KrakenReport {
    fn default() -> Self {
        let root = TaxonEntry::new(0.0, 0, 0, "R".to_string(), 1, "root".to_string(), 0);
        let index = TaxonIndex::from_tree(&root, None);
        Self {
            root,
            unclassified: None,
            index,
        }
    }
}

/// Parse one numeric report column, warning (with the line number, when
/// given) if it is not a number. Kraken2 pads percentages (`%6.2f`), so the
/// field is trimmed first.
fn parse_number<T: std::str::FromStr + Default>(
    bytes: &[u8],
    what: &str,
    line_number: Option<usize>,
) -> T {
    let text = std::str::from_utf8(bytes).map(str::trim);
    match text.as_ref().map(|text| text.parse::<T>()) {
        Ok(Ok(value)) => value,
        _ => {
            if let Some(line_num) = line_number {
                eprintln!(
                    "Warning: Failed to parse {what} value '{}' at line {line_num}",
                    String::from_utf8_lossy(bytes)
                );
            }
            T::default()
        }
    }
}

fn is_unsigned(bytes: &[u8]) -> bool {
    let bytes = bytes.trim_ascii();
    !bytes.is_empty() && bytes.iter().all(u8::is_ascii_digit)
}

/// Comment and column-header lines (KrakenUniq writes `#` metadata and a
/// `%\treads\t...` header before the rows), and blank lines.
fn is_report_header(line: &[u8]) -> bool {
    matches!(line.first(), None | Some(b'#') | Some(b'%')) || line.trim_ascii().is_empty()
}

#[inline(always)]
pub fn parse_line(line: &[u8], line_number: Option<usize>) -> Option<TaxonEntry> {
    // Standard reports have 6 columns; `--report-minimizer-data` reports have
    // 8 (two minimizer columns before the rank). As in KrakenTools, the first
    // three columns are percentage/clade/direct and the last three are
    // rank/taxid/name, whatever comes in between.
    const MAX_TABS: usize = 16;
    let mut tab_positions = [0_usize; MAX_TABS];
    let mut tab_count = 0_usize;
    for pos in memchr_iter(TAB_CHAR, line) {
        if tab_count == MAX_TABS {
            tab_count += 1;
            break;
        }
        tab_positions[tab_count] = pos;
        tab_count += 1;
    }
    if !(5..=MAX_TABS).contains(&tab_count) {
        if let Some(line_num) = line_number {
            eprintln!(
                "Warning: Line {} does not have the expected tab-separated fields (expected 6 or 8, found {})",
                line_num,
                tab_count + 1
            );
        }
        return None;
    }

    let last = tab_count - 1;
    let field = |start: usize, end: usize| &line[start..end];
    let percentage_bytes = field(0, tab_positions[0]);
    let clade_bytes = field(tab_positions[0] + 1, tab_positions[1]);
    let direct_bytes = field(tab_positions[1] + 1, tab_positions[2]);
    let mut rank_bytes = field(tab_positions[last - 2] + 1, tab_positions[last - 1]);
    let mut taxid_bytes = field(tab_positions[last - 1] + 1, tab_positions[last]);
    // KrakenUniq reports put the taxid before the rank (a name such as
    // `species`), which `for_each_report_line` converts to a Kraken code.
    if !is_unsigned(taxid_bytes) && is_unsigned(rank_bytes) {
        std::mem::swap(&mut rank_bytes, &mut taxid_bytes);
    }
    let name_start = tab_positions[last] + 1;

    let mut level = 0;
    let mut i = name_start;
    while i + 1 < line.len() && line[i] == SPACE_CHAR && line[i + 1] == SPACE_CHAR {
        level += 1;
        i += 2;
    }

    let name = match std::str::from_utf8(&line[name_start + level * 2..]) {
        Ok(s) => s.trim(),
        Err(e) => {
            if let Some(line_num) = line_number {
                eprintln!(
                    "Warning: UTF-8 encoding error in taxon name at line {}: {}",
                    line_num, e
                );
            }
            ""
        }
    };

    let rank = match std::str::from_utf8(rank_bytes) {
        Ok(s) => s.trim(),
        Err(_) => {
            if let Some(line_num) = line_number {
                eprintln!("Warning: Invalid UTF-8 in rank field at line {}", line_num);
            }
            ""
        }
    };

    Some(TaxonEntry {
        percentage: parse_number(percentage_bytes, "percentage", line_number),
        clade_reads: parse_number(clade_bytes, "clade reads", line_number),
        direct_reads: parse_number(direct_bytes, "direct reads", line_number),
        rank: rank.to_owned(),
        taxid: parse_number(taxid_bytes, "taxon ID", line_number),
        name: name.to_owned(),
        depth: level,
        children: Vec::new(),
    })
}

pub fn build_hierarchy_optimized(entries: Vec<TaxonEntry>) -> Vec<TaxonEntry> {
    if entries.is_empty() {
        return Vec::new();
    }

    let mut hierarchy = Vec::with_capacity(entries.len() / 8 + 1);
    let mut stack: Vec<TaxonEntry> = Vec::with_capacity(20);

    for entry in entries {
        while !stack.is_empty() && stack.last().unwrap().depth >= entry.depth {
            let popped = stack.pop().unwrap();
            if let Some(parent) = stack.last_mut() {
                if parent.children.is_empty() {
                    parent.children.reserve(4);
                }
                parent.children.push(popped);
            } else {
                hierarchy.push(popped);
            }
        }
        stack.push(entry);
    }

    while let Some(entry) = stack.pop() {
        if let Some(parent) = stack.last_mut() {
            parent.children.push(entry);
        } else {
            hierarchy.push(entry);
        }
    }

    hierarchy
}

/// Call `visit` with each parsed report line. Kraken2 (6 or 8 columns) and
/// KrakenUniq reports are accepted, plain or gzip-compressed. Rank codes are
/// normalized with [`RankNormalizer`] (KrakenUniq rank names, codes that lost
/// their letter in Kraken2 2.1.3, 2025-taxonomy domains). Domains that Kraken2 <= 2.1.6 coded as unranked
/// (`R2`, see [`crate::ranks`]) are recoded to `D` unless recoding is off.
fn for_each_report_line<F>(file_path: &str, mut visit: F) -> std::io::Result<()>
where
    F: FnMut(TaxonEntry),
{
    let mut ranks = RankNormalizer::new();
    let mut reader = open_buf_reader(file_path)?;
    let mut line = Vec::with_capacity(1024);
    let mut line_number = 0;
    loop {
        line.clear();
        if reader.read_until(NEWLINE_CHAR, &mut line)? == 0 {
            return Ok(());
        }
        line_number += 1;
        if line.last() == Some(&NEWLINE_CHAR) {
            line.pop();
        }
        if is_report_header(&line) {
            continue;
        }
        if let Some(mut entry) = parse_line(&line, Some(line_number)) {
            ranks.normalize(entry.depth, entry.taxid, &entry.name, &mut entry.rank);
            visit(entry);
        }
    }
}

pub fn parse_kraken2_report(file_path: &str) -> Result<(KrakenReport, f64), std::io::Error> {
    let start_time = Instant::now();
    let mut entries = Vec::new();
    for_each_report_line(file_path, |entry| entries.push(entry))?;

    let mut hierarchy = build_hierarchy_optimized(entries);

    let unclassified = if !hierarchy.is_empty()
        && hierarchy[0].depth == 0
        && hierarchy[0].name == "unclassified"
    {
        Some(hierarchy.remove(0))
    } else {
        None
    };

    let root = if !hierarchy.is_empty() {
        hierarchy.remove(0)
    } else {
        TaxonEntry::new(0.0, 0, 0, "R".to_string(), 1, "root".to_string(), 0)
    };

    let index = TaxonIndex::from_tree(&root, unclassified.as_ref());
    let duration = start_time.elapsed().as_secs_f64();
    Ok((
        KrakenReport {
            unclassified,
            root,
            index,
        },
        duration,
    ))
}

/// Flat taxon row from a Kraken2 report without building the hierarchy tree.
#[derive(Debug, Clone, PartialEq)]
pub struct FlatTaxon {
    pub percentage: f64,
    pub clade_reads: u64,
    pub direct_reads: u64,
    pub rank: String,
    pub taxid: u32,
    pub name: String,
    pub depth: usize,
}

/// Stream flat taxon entries from a kreport, optionally keeping only one exact
/// rank code (`K` is accepted as an alias of `D`).
pub fn iter_flat_taxons<F>(
    file_path: &str,
    rank_filter: Option<&str>,
    mut visit: F,
) -> std::io::Result<()>
where
    F: FnMut(FlatTaxon),
{
    let rank_filter = rank_filter.map(|rank| if rank == "K" { "D" } else { rank });
    for_each_report_line(file_path, |entry| {
        // Exact match: `S` must not also select `S1`/`S2` sub-ranks, whose
        // reads are already contained in the parent species clade.
        if rank_filter.is_none_or(|rank| entry.rank == rank) {
            visit(FlatTaxon {
                percentage: entry.percentage,
                clade_reads: entry.clade_reads,
                direct_reads: entry.direct_reads,
                rank: entry.rank,
                taxid: entry.taxid,
                name: entry.name,
                depth: entry.depth,
            });
        }
    })
}

/// Collect flat taxa matching an optional rank filter without building a tree.
pub fn collect_flat_taxons(
    file_path: &str,
    rank_filter: Option<&str>,
) -> std::io::Result<Vec<FlatTaxon>> {
    let mut rows = Vec::new();
    iter_flat_taxons(file_path, rank_filter, |taxon| rows.push(taxon))?;
    Ok(rows)
}

/// The parent's taxid of each report row, from the indentation depths and
/// without building the hierarchy tree: the closest preceding row with a
/// smaller depth, as in [`build_hierarchy_optimized`]. `None` for top-level
/// rows (`unclassified` and the root).
pub fn parent_taxids(rows: &[FlatTaxon]) -> Vec<Option<u32>> {
    // (depth, taxid) of the rows still open, shallowest first.
    let mut open: Vec<(usize, u32)> = Vec::with_capacity(32);
    rows.iter()
        .map(|row| {
            while open.last().is_some_and(|&(depth, _)| depth >= row.depth) {
                open.pop();
            }
            let parent = open.last().map(|&(_, taxid)| taxid);
            open.push((row.depth, row.taxid));
            parent
        })
        .collect()
}

pub fn write_json_report(report: &KrakenReport, output_path: &str) -> std::io::Result<()> {
    fn node_to_json(node: &TaxonEntry) -> serde_json::Value {
        let mut json = serde_json::json!({
            "name": node.name,
            "taxid": node.taxid,
            "rank": node.rank,
            "percentage": node.percentage,
            "clade_reads": node.clade_reads,
            "direct_reads": node.direct_reads,
            "level": node.depth,
            "children": []
        });
        let children = node.children.iter().map(node_to_json).collect::<Vec<_>>();
        json["children"] = serde_json::Value::Array(children);
        json
    }

    let mut json = serde_json::json!({
        "root": node_to_json(&report.root)
    });

    if let Some(ref unclassified) = report.unclassified {
        json["unclassified"] = node_to_json(unclassified);
    }

    let mut writer = open_buf_writer(output_path)?;
    serde_json::to_writer(&mut writer, &json)?;
    writer.finish()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_line() {
        let test_line = b"50.00\t1000\t500\tP\t123\t  Bacteria";
        let result = parse_line(test_line, None);
        assert!(result.is_some());
        let entry = result.unwrap();
        assert_eq!(entry.depth, 1);
        assert_eq!(entry.percentage, 50.0);
        assert_eq!(entry.clade_reads, 1000);
        assert_eq!(entry.direct_reads, 500);
        assert_eq!(entry.rank, "P");
        assert_eq!(entry.taxid, 123);
        assert_eq!(entry.name, "Bacteria");
    }

    #[test]
    fn parent_taxids_follow_indentation() {
        let row = |depth: usize, taxid: u32| FlatTaxon {
            percentage: 0.0,
            clade_reads: 0,
            direct_reads: 0,
            rank: "S".to_string(),
            taxid,
            name: String::new(),
            depth,
        };
        let rows = [row(0, 0), row(0, 1), row(1, 2), row(2, 3), row(1, 4)];
        assert_eq!(
            parent_taxids(&rows),
            [None, None, Some(1), Some(2), Some(1)]
        );
        assert!(parent_taxids(&[]).is_empty());
    }

    #[test]
    fn parse_line_accepts_minimizer_report_columns() {
        let test_line = b"40.00\t400\t350\t1200\t800\tS\t562\t    Escherichia coli\r";
        let entry = parse_line(test_line, None).unwrap();
        assert_eq!(entry.percentage, 40.0);
        assert_eq!(entry.clade_reads, 400);
        assert_eq!(entry.direct_reads, 350);
        assert_eq!(entry.rank, "S");
        assert_eq!(entry.taxid, 562);
        assert_eq!(entry.name, "Escherichia coli");
        assert_eq!(entry.depth, 2);
    }

    #[test]
    fn parse_line_accepts_padded_numbers() {
        // Kraken2 writes percentages with `%6.2f`, i.e. left-padded.
        let entry = parse_line(b"  6.67\t10\t10\tS1\t83333\t  K-12", None).unwrap();
        assert_eq!(entry.percentage, 6.67);
        assert_eq!(entry.clade_reads, 10);
        assert_eq!(entry.taxid, 83333);
    }

    #[test]
    fn parse_line_rejects_too_few_columns() {
        assert!(parse_line(b"50.00\t1000\t500\tP\t123", None).is_none());
    }

    #[test]
    fn flat_rank_filter_is_exact() {
        let mut file = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(
            &mut file,
            b"100.00\t100\t0\tR\t1\troot\n100.00\t100\t50\tS\t3\t  A\n50.00\t50\t50\tS1\t4\t    A1\n",
        )
        .unwrap();
        let rows = collect_flat_taxons(file.path().to_str().unwrap(), Some("S")).unwrap();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].taxid, 3);
    }

    #[test]
    fn test_build_hierarchy() {
        let entries = vec![
            TaxonEntry::new(100.0, 1000, 0, "D".to_string(), 1, "Root".to_string(), 0),
            TaxonEntry::new(
                80.0,
                800,
                200,
                "P".to_string(),
                2,
                "Bacteria".to_string(),
                1,
            ),
            TaxonEntry::new(
                60.0,
                600,
                100,
                "C".to_string(),
                3,
                "Proteobacteria".to_string(),
                2,
            ),
        ];

        let hierarchy = build_hierarchy_optimized(entries);
        assert_eq!(hierarchy.len(), 1);
        assert_eq!(hierarchy[0].name, "Root");
        assert_eq!(hierarchy[0].children.len(), 1);
        assert_eq!(hierarchy[0].children[0].name, "Bacteria");
        assert_eq!(hierarchy[0].children[0].children.len(), 1);
        assert_eq!(hierarchy[0].children[0].children[0].name, "Proteobacteria");
    }

    #[test]
    fn taxon_index_resolves_ancestors_and_descendants() {
        let child = TaxonEntry::new(50.0, 50, 50, "S".to_string(), 3, "alpha".to_string(), 2);
        let mut bacteria =
            TaxonEntry::new(90.0, 90, 0, "D".to_string(), 2, "Bacteria".to_string(), 1);
        bacteria.children.push(child);
        let mut root = TaxonEntry::new(100.0, 100, 0, "R".to_string(), 1, "root".to_string(), 0);
        root.children.push(bacteria);
        let index = TaxonIndex::from_tree(&root, None);
        assert_eq!(index.all_descendants(2), HashSet::from([3]));
        assert_eq!(index.all_ancestors(3), HashSet::from([2, 1]));
    }
}
