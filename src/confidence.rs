//! Offline re-classification of Kraken2 output at a new confidence threshold.
//!
//! Each line of Kraken2's per-read output ends with the read's k-mer hit list
//! (`562:13 0:4 A:2 543:7 |:| ...`). That is everything Kraken2's
//! `ResolveTree` uses to call a read, so with the database's taxonomy the call
//! can be recomputed for any `--confidence` without classifying again (the
//! idea behind StringMeUP and Conifer). The algorithm follows Kraken2's
//! `classify.cc`:
//!
//! - the total is every k-mer of the read, ambiguous (`A`) and unmapped (`0`)
//!   ones included, but not the `|:|`/`-:-` markers;
//! - each hit taxon scores the hits on its root-to-taxon path; the call is the
//!   top-scoring taxon, or the LCA of the tied ones;
//! - the call then climbs its lineage until its clade holds at least
//!   `ceil(confidence * total)` k-mers, and is unclassified if none does.
//!
//! `--minimum-hit-groups` cannot be recomputed (it counts distinct
//! minimizers, which the hit list does not record), so reads Kraken2 left
//! unclassified stay unclassified, and the new threshold should be at least
//! the one Kraken2 ran with.

use std::error::Error;
use std::io::{BufRead, Write};

use rayon::prelude::*;

use crate::hash::FastMap;
use crate::io_util::{open_buf_reader, open_buf_writer, OutputWriter};
use crate::kreport_builder::write_kreport;
use crate::ktaxonomy::KTaxonomy;
use crate::logkrk_parser::{parse_log_taxid, parse_u64};

/// Tree index meaning "no taxon" (taxid 0 in Kraken2).
const NO_TAXON: u32 = u32::MAX;

/// Parent links and depths of a taxonomy, for ancestor and LCA queries.
///
/// Taxa are numbered `0..len` and links are kept in arrays, so walking a
/// lineage costs one array access per step; a taxid is hashed only once per
/// read, when its hits are indexed ([`TaxonTree::index_hits`]).
pub struct TaxonTree {
    /// Index -> taxid.
    taxids: Vec<u32>,
    /// Index -> (parent index or [`NO_TAXON`], depth); roots have depth 0.
    links: Vec<(u32, u32)>,
    /// Taxid -> index.
    index: FastMap<u32, u32>,
    /// Index of taxid 1, or [`NO_TAXON`].
    root: u32,
}

/// Hits of one read on tree indices, sorted by index. Hit taxa missing from
/// the taxonomy get indices past the tree's (the `n`-th unknown one is
/// `tree size + n`) and hang from the root, so a stale taxonomy degrades
/// calls instead of failing.
#[derive(Debug, Default, Clone)]
pub struct IndexedHits {
    pub hits: Vec<(u32, u64)>,
    /// Taxids missing from the taxonomy, in order of their indices.
    pub unknown: Vec<u32>,
}

impl TaxonTree {
    pub fn from_taxonomy(taxonomy: &KTaxonomy) -> Self {
        let mut taxids: Vec<u32> = taxonomy.nodes.keys().copied().collect();
        taxids.sort_unstable();
        let mut index: FastMap<u32, u32> = FastMap::default();
        index.reserve(taxids.len());
        for (position, &taxid) in taxids.iter().enumerate() {
            index.insert(taxid, position as u32);
        }
        let parents: Vec<u32> = taxids
            .iter()
            .map(|taxid| match taxonomy.nodes.get(taxid) {
                Some(node) if node.parent != *taxid => {
                    index.get(&node.parent).copied().unwrap_or(NO_TAXON)
                }
                _ => NO_TAXON,
            })
            .collect();

        const UNKNOWN: u32 = u32::MAX;
        let mut links: Vec<(u32, u32)> = vec![(NO_TAXON, UNKNOWN); taxids.len()];
        let mut on_path = vec![false; taxids.len()];
        let mut path: Vec<u32> = Vec::new();
        for start in 0..taxids.len() as u32 {
            // Walk up to a taxon of known depth (or a root), then assign
            // depths back down the path.
            let mut taxon = start;
            let mut depth = loop {
                let (_, depth) = links[taxon as usize];
                if depth != UNKNOWN {
                    break depth;
                }
                let parent = parents[taxon as usize];
                if parent == NO_TAXON || on_path[parent as usize] {
                    // A root, or a cycle cut at this taxon.
                    links[taxon as usize] = (NO_TAXON, 0);
                    break 0;
                }
                path.push(taxon);
                on_path[taxon as usize] = true;
                taxon = parent;
            };
            while let Some(taxon) = path.pop() {
                depth += 1;
                links[taxon as usize] = (parents[taxon as usize], depth);
                on_path[taxon as usize] = false;
            }
        }
        let root = index.get(&1).copied().unwrap_or(NO_TAXON);
        Self {
            taxids,
            links,
            index,
            root,
        }
    }

    pub fn contains(&self, taxid: u32) -> bool {
        self.index.contains_key(&taxid)
    }

    /// Tree index of `taxid`; taxids missing from the taxonomy are added to
    /// `unknown`. Taxid 0 is [`NO_TAXON`].
    fn lookup(&self, taxid: u32, unknown: &mut Vec<u32>) -> u32 {
        if taxid == 0 {
            return NO_TAXON;
        }
        if let Some(&position) = self.index.get(&taxid) {
            return position;
        }
        let position = match unknown.iter().position(|known| *known == taxid) {
            Some(position) => position,
            None => {
                unknown.push(taxid);
                unknown.len() - 1
            }
        };
        (self.links.len() + position) as u32
    }

    /// Taxid of a tree index (0 for [`NO_TAXON`]).
    fn taxid_of(&self, taxon: u32, unknown: &[u32]) -> u32 {
        match taxon {
            NO_TAXON => 0,
            taxon => match self.taxids.get(taxon as usize) {
                Some(&taxid) => taxid,
                None => unknown[taxon as usize - self.taxids.len()],
            },
        }
    }

    /// Index the hits of a read (sorted by taxid, merged, no zeros, as
    /// [`parse_hitlist`] returns them).
    pub fn index_hits(&self, hits: &[(u32, u64)], indexed: &mut IndexedHits) {
        indexed.hits.clear();
        indexed.unknown.clear();
        for &(taxid, count) in hits {
            let taxon = match self.index.get(&taxid) {
                Some(&taxon) => taxon,
                // Hit taxids are distinct: no need to search `unknown`.
                None => {
                    indexed.unknown.push(taxid);
                    (self.links.len() + indexed.unknown.len() - 1) as u32
                }
            };
            indexed.hits.push((taxon, count));
        }
        indexed.hits.sort_unstable_by_key(|hit| hit.0);
    }

    /// Parent and depth of a tree index.
    #[inline]
    fn link(&self, taxon: u32) -> (u32, u32) {
        match self.links.get(taxon as usize) {
            Some(&link) => link,
            // Unknown taxa hang from the root (or are roots without one).
            None if self.root != NO_TAXON => (self.root, 1),
            None => (NO_TAXON, 0),
        }
    }

    #[inline]
    fn parent(&self, taxon: u32) -> u32 {
        self.link(taxon).0
    }

    fn up(&self, mut taxon: u32, mut depth: u32, target_depth: u32) -> u32 {
        while depth > target_depth && taxon != NO_TAXON {
            taxon = self.parent(taxon);
            depth -= 1;
        }
        taxon
    }

    /// Lowest common ancestor of tree indices; [`NO_TAXON`] is the
    /// identity, as taxid 0 is in Kraken2.
    fn lca_index(&self, a: u32, b: u32) -> u32 {
        if a == NO_TAXON {
            return b;
        }
        if b == NO_TAXON || a == b {
            return a;
        }
        let (_, depth_a) = self.link(a);
        let (_, depth_b) = self.link(b);
        let depth = depth_a.min(depth_b);
        let mut a = self.up(a, depth_a, depth);
        let mut b = self.up(b, depth_b, depth);
        while a != b {
            a = self.parent(a);
            b = self.parent(b);
        }
        a
    }

    fn is_ancestor_index(&self, ancestor: u32, taxon: u32) -> bool {
        let (_, depth) = self.link(taxon);
        let (_, ancestor_depth) = self.link(ancestor);
        ancestor_depth <= depth && self.up(taxon, depth, ancestor_depth) == ancestor
    }

    /// Lowest common ancestor of two taxids; 0 acts as the identity.
    pub fn lca(&self, a: u32, b: u32) -> u32 {
        let mut unknown = Vec::new();
        let a = self.lookup(a, &mut unknown);
        let b = self.lookup(b, &mut unknown);
        self.taxid_of(self.lca_index(a, b), &unknown)
    }

    /// Whether taxid `ancestor` is `taxid` or one of its ancestors.
    pub fn is_ancestor_of(&self, ancestor: u32, taxid: u32) -> bool {
        let mut unknown = Vec::new();
        let ancestor = self.lookup(ancestor, &mut unknown);
        let taxid = self.lookup(taxid, &mut unknown);
        ancestor != NO_TAXON && taxid != NO_TAXON && self.is_ancestor_index(ancestor, taxid)
    }

    /// Kraken2's `ResolveTree` on taxids: the call for `hits` (sorted by
    /// taxid, no zeros) out of `total` k-mers at `confidence`.
    pub fn resolve(&self, hits: &[(u32, u64)], total: u64, confidence: f64) -> u32 {
        let mut indexed = IndexedHits::default();
        self.index_hits(hits, &mut indexed);
        let call = self.resolve_indexed(&indexed.hits, total, confidence);
        self.taxid_of(call, &indexed.unknown)
    }

    /// k-mers of `hits` in the clade of taxid `taxon`.
    pub fn clade_support(&self, hits: &[(u32, u64)], taxon: u32) -> u64 {
        let mut indexed = IndexedHits::default();
        self.index_hits(hits, &mut indexed);
        let taxon = self.lookup(taxon, &mut indexed.unknown);
        self.clade_support_indexed(&indexed.hits, taxon)
    }

    /// [`TaxonTree::resolve`] on indexed hits; returns a tree index.
    fn resolve_indexed(&self, hits: &[(u32, u64)], total: u64, confidence: f64) -> u32 {
        let required = (confidence * total as f64).ceil() as u64;
        let count_of = |taxon: u32| {
            hits.binary_search_by_key(&taxon, |hit| hit.0)
                .map_or(0, |index| hits[index].1)
        };

        let mut max_taxon = NO_TAXON;
        let mut max_score = 0;
        for &(taxon, count) in hits {
            let mut score = count;
            let mut ancestor = self.parent(taxon);
            while ancestor != NO_TAXON {
                score += count_of(ancestor);
                ancestor = self.parent(ancestor);
            }
            match score.cmp(&max_score) {
                std::cmp::Ordering::Greater => {
                    max_score = score;
                    max_taxon = taxon;
                }
                std::cmp::Ordering::Equal => max_taxon = self.lca_index(max_taxon, taxon),
                std::cmp::Ordering::Less => {}
            }
        }

        if max_taxon == NO_TAXON || count_of(max_taxon) >= required {
            return max_taxon;
        }
        // Climb the lineage: each hit adds to the clades from its
        // intersection with the lineage, LCA(call, hit), upwards.
        let (_, call_depth) = self.link(max_taxon);
        let mut support = [0_u64; 64];
        let mut support_heap;
        let support: &mut [u64] = if call_depth < 64 {
            &mut support[..=call_depth as usize]
        } else {
            support_heap = vec![0_u64; call_depth as usize + 1];
            &mut support_heap
        };
        for &(taxon, count) in hits {
            let junction = self.lca_index(max_taxon, taxon);
            if junction != NO_TAXON {
                support[(call_depth - self.link(junction).1) as usize] += count;
            }
        }
        let mut clade = 0;
        let mut taxon = max_taxon;
        for &step in support.iter() {
            clade += step;
            if clade >= required {
                return taxon;
            }
            taxon = self.parent(taxon);
            if taxon == NO_TAXON {
                break;
            }
        }
        NO_TAXON
    }

    fn clade_support_indexed(&self, hits: &[(u32, u64)], taxon: u32) -> u64 {
        if taxon == NO_TAXON {
            return 0;
        }
        hits.iter()
            .filter(|(hit, _)| self.is_ancestor_index(taxon, *hit))
            .map(|(_, count)| count)
            .sum()
    }
}

/// Parse a Kraken2 hit list into hits per taxon (sorted, merged, without
/// unmapped `0`) and the read's total k-mer count. Kraken2 2.18 marks the
/// first hit of a minimizer with `*`, which is ignored. `None` if a token is
/// not `taxid:count`, `A:count` or a mate/frame marker.
pub fn parse_hitlist(field: &[u8], hits: &mut Vec<(u32, u64)>) -> Option<u64> {
    hits.clear();
    let mut total = 0_u64;
    for token in field
        .split(|byte| *byte == b' ')
        .filter(|token| !token.is_empty())
    {
        if token == b"|:|" || token == b"-:-" {
            continue;
        }
        let token = token.strip_prefix(b"*").unwrap_or(token);
        let colon = memchr::memchr(b':', token)?;
        let count = parse_u64(&token[colon + 1..])?;
        total += count;
        match &token[..colon] {
            b"A" => {}
            taxid => {
                let taxid = u32::try_from(parse_u64(taxid)?).ok()?;
                if taxid != 0 {
                    hits.push((taxid, count));
                }
            }
        }
    }
    hits.sort_unstable_by_key(|hit| hit.0);
    hits.dedup_by(|next, kept| {
        let same = next.0 == kept.0;
        if same {
            kept.1 += next.1;
        }
        same
    });
    Some(total)
}

/// Totals of a [`reclassify`] run.
#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct ReclassifySummary {
    pub reads: u64,
    pub classified_before: u64,
    pub classified_after: u64,
    /// Classified reads whose taxon changed (unclassified included).
    pub changed: u64,
    /// Lines that are not Kraken2 per-read output, copied unchanged.
    pub malformed: u64,
    /// Hit taxa missing from the taxonomy (counted once per read).
    pub unknown_taxa: u64,
}

impl ReclassifySummary {
    fn merge(&mut self, other: &Self) {
        self.reads += other.reads;
        self.classified_before += other.classified_before;
        self.classified_after += other.classified_after;
        self.changed += other.changed;
        self.malformed += other.malformed;
        self.unknown_taxa += other.unknown_taxa;
    }
}

pub struct ReclassifyOptions<'a> {
    pub confidence: f64,
    /// Kraken report of the new calls.
    pub report: Option<&'a str>,
    /// Per-read TSV of original and new calls with their confidence scores.
    pub scores: Option<&'a str>,
}

#[derive(Default)]
struct Chunk {
    output: Vec<u8>,
    scores: Vec<u8>,
    counts: FastMap<u32, u64>,
    summary: ReclassifySummary,
}

/// Lines per parallel work unit, and lines read before handing them out.
const LINES_PER_TASK: usize = 2048;
const LINES_PER_BATCH: usize = 64 * LINES_PER_TASK;

/// Lines of input, with their buffers reused from batch to batch.
#[derive(Default)]
struct Batch {
    lines: Vec<Vec<u8>>,
    filled: usize,
}

impl Batch {
    /// Read up to [`LINES_PER_BATCH`] lines; fewer means end of input.
    fn fill(&mut self, reader: &mut dyn BufRead) -> std::io::Result<()> {
        self.filled = 0;
        while self.filled < LINES_PER_BATCH {
            if self.filled == self.lines.len() {
                self.lines.push(Vec::new());
            }
            let line = &mut self.lines[self.filled];
            line.clear();
            if reader.read_until(b'\n', line)? == 0 {
                break;
            }
            self.filled += 1;
        }
        Ok(())
    }

    fn lines(&self) -> &[Vec<u8>] {
        &self.lines[..self.filled]
    }

    fn is_last(&self) -> bool {
        self.filled < LINES_PER_BATCH
    }
}

/// Sinks of the per-read results, filled in input order.
struct Sinks {
    output: OutputWriter,
    scores: Option<OutputWriter>,
    counts: FastMap<u32, u64>,
    summary: ReclassifySummary,
}

impl Sinks {
    fn write(&mut self, chunks: &[Chunk]) -> std::io::Result<()> {
        for chunk in chunks {
            self.output.write_all(&chunk.output)?;
            if let Some(scores) = self.scores.as_mut() {
                scores.write_all(&chunk.scores)?;
            }
            for (&taxid, &count) in &chunk.counts {
                *self.counts.entry(taxid).or_default() += count;
            }
            self.summary.merge(&chunk.summary);
        }
        Ok(())
    }
}

/// Re-call every read of a Kraken2 output at `options.confidence`.
///
/// Batches are pipelined: while the reads of one batch are re-called in
/// parallel, the results of the previous batch are written and the next
/// batch is read.
pub fn reclassify(
    log_path: &str,
    taxonomy_path: &str,
    output_path: &str,
    options: &ReclassifyOptions,
) -> Result<ReclassifySummary, Box<dyn Error>> {
    if !(0.0..=1.0).contains(&options.confidence) {
        return Err(format!(
            "confidence must be between 0 and 1, got {}",
            options.confidence
        )
        .into());
    }
    let taxonomy = KTaxonomy::from_file(taxonomy_path)?;
    let tree = TaxonTree::from_taxonomy(&taxonomy);

    let mut reader = open_buf_reader(log_path)?;
    let mut sinks = Sinks {
        output: open_buf_writer(output_path)?,
        scores: options.scores.map(open_buf_writer).transpose()?,
        counts: FastMap::default(),
        summary: ReclassifySummary::default(),
    };
    if let Some(scores) = sinks.scores.as_mut() {
        writeln!(
            scores,
            "read_id\toriginal_taxid\toriginal_confidence\ttaxid\tconfidence"
        )?;
    }

    let process = |batch: &Batch| -> Vec<Chunk> {
        batch
            .lines()
            .par_chunks(LINES_PER_TASK)
            .map(|lines| {
                let mut chunk = Chunk::default();
                let mut scratch = Scratch::default();
                for line in lines {
                    reclassify_line(line, &tree, &taxonomy, options, &mut scratch, &mut chunk);
                }
                chunk
            })
            .collect()
    };

    let mut current = Batch::default();
    current.fill(&mut reader)?;
    let mut next = Batch::default();
    let mut done: Vec<Chunk> = Vec::new();
    while current.filled > 0 {
        let (io, chunks) = rayon::join(
            || -> std::io::Result<()> {
                sinks.write(&done)?;
                if current.is_last() {
                    next.filled = 0;
                    Ok(())
                } else {
                    next.fill(&mut reader)
                }
            },
            || process(&current),
        );
        io?;
        done = chunks;
        std::mem::swap(&mut current, &mut next);
    }
    sinks.write(&done)?;

    let Sinks {
        output,
        scores,
        counts,
        summary,
    } = sinks;
    output.finish()?;
    if let Some(scores) = scores {
        scores.finish()?;
    }
    if let Some(report) = options.report {
        write_kreport(taxonomy, &counts, log_path, report)?;
    }
    Ok(summary)
}

/// Per-task buffers reused from read to read.
#[derive(Default)]
struct Scratch {
    hits: Vec<(u32, u64)>,
    indexed: IndexedHits,
}

/// Append `value` in decimal.
fn push_decimal(out: &mut Vec<u8>, mut value: u32) {
    let mut digits = [0_u8; 10];
    let mut start = digits.len();
    loop {
        start -= 1;
        digits[start] = b'0' + (value % 10) as u8;
        value /= 10;
        if value == 0 {
            break;
        }
    }
    out.extend_from_slice(&digits[start..]);
}

/// Split a per-read line into its five fields (the hit list keeps any tabs).
fn read_fields(content: &[u8]) -> Option<[&[u8]; 5]> {
    let mut fields = content.splitn(5, |byte| *byte == b'\t');
    Some([
        fields.next()?,
        fields.next()?,
        fields.next()?,
        fields.next()?,
        fields.next()?,
    ])
}

fn reclassify_line(
    line: &[u8],
    tree: &TaxonTree,
    taxonomy: &KTaxonomy,
    options: &ReclassifyOptions,
    scratch: &mut Scratch,
    chunk: &mut Chunk,
) {
    let content = line.strip_suffix(b"\n").unwrap_or(line);
    let content = content.strip_suffix(b"\r").unwrap_or(content);
    let parsed = match read_fields(content) {
        Some(fields @ [status @ (b"C" | b"U"), _, taxid, _, hitlist]) => parse_log_taxid(taxid)
            .zip(parse_hitlist(hitlist, &mut scratch.hits))
            .map(|(taxid, total)| (fields, status[0] == b'C', taxid, total)),
        _ => None,
    };
    let Some(([_, read_id, taxid_field, length, hitlist], classified, original, total)) = parsed
    else {
        if !content.is_empty() {
            chunk.summary.malformed += 1;
        }
        chunk.output.extend_from_slice(line);
        return;
    };

    tree.index_hits(&scratch.hits, &mut scratch.indexed);
    let indexed = &scratch.indexed;
    let summary = &mut chunk.summary;
    summary.reads += 1;
    summary.unknown_taxa += u64::from(!indexed.unknown.is_empty());
    let original = if classified { original } else { 0 };
    // Kraken2 may have left a read unclassified for too few minimizer
    // groups, which cannot be recomputed: unclassified reads stay so.
    let call_index = if classified {
        tree.resolve_indexed(&indexed.hits, total, options.confidence)
    } else {
        NO_TAXON
    };
    let call = tree.taxid_of(call_index, &indexed.unknown);
    summary.classified_before += u64::from(classified);
    summary.classified_after += u64::from(call != 0);
    summary.changed += u64::from(call != original);
    *chunk.counts.entry(call).or_default() += 1;

    let out = &mut chunk.output;
    out.extend_from_slice(if call != 0 { b"C\t" } else { b"U\t" });
    out.extend_from_slice(read_id);
    out.push(b'\t');
    if taxid_field.ends_with(b")") {
        // `--use-names` output: `Escherichia coli (taxid 562)`.
        let name = match call {
            0 => "unclassified",
            taxid => taxonomy.get(taxid).map_or("", |node| node.name.as_str()),
        };
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(b" (taxid ");
        push_decimal(out, call);
        out.push(b')');
    } else {
        push_decimal(out, call);
    }
    out.push(b'\t');
    out.extend_from_slice(length);
    out.push(b'\t');
    out.extend_from_slice(hitlist);
    out.extend_from_slice(&line[content.len()..]);

    if options.scores.is_some() {
        // The original call may be a taxon without hits, or missing from
        // the taxonomy.
        let indexed = &mut scratch.indexed;
        let original_index = tree.lookup(original, &mut indexed.unknown);
        let score = |taxon: u32| match total {
            0 => 0.0,
            total => tree.clade_support_indexed(&indexed.hits, taxon) as f64 / total as f64,
        };
        let (original_score, call_score) = (score(original_index), score(call_index));
        let scores = &mut chunk.scores;
        scores.extend_from_slice(read_id);
        scores.push(b'\t');
        push_decimal(scores, original);
        let _ = write!(scores, "\t{original_score:.6}\t");
        push_decimal(scores, call);
        let _ = writeln!(scores, "\t{call_score:.6}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tree() -> TaxonTree {
        // 1 ── 2 ── 543 ┬─ 561 ── 562
        //               └─ 590 ── 28901
        //      └─ 1239 ── 1280
        let mut file = tempfile::NamedTempFile::new().unwrap();
        for (taxid, parent) in [
            (1, 1),
            (2, 1),
            (543, 2),
            (561, 543),
            (562, 561),
            (590, 543),
            (28901, 590),
            (1239, 2),
            (1280, 1239),
        ] {
            writeln!(file, "{taxid}\t|\t{parent}\t|\t-\t|\t0\t|\tt{taxid}").unwrap();
        }
        TaxonTree::from_taxonomy(&KTaxonomy::from_file(file.path().to_str().unwrap()).unwrap())
    }

    fn hits(list: &str) -> (Vec<(u32, u64)>, u64) {
        let mut hits = Vec::new();
        let total = parse_hitlist(list.as_bytes(), &mut hits).unwrap();
        (hits, total)
    }

    #[test]
    fn parses_hitlists() {
        let (hits, total) = hits("562:3 0:4 A:2 *562:1 543:5 |:| 562:2 -:- 0:1");
        assert_eq!(hits, [(543, 5), (562, 6)]);
        assert_eq!(total, 18);
        assert!(parse_hitlist(b"562:x", &mut Vec::new()).is_none());
    }

    #[test]
    fn lca_and_ancestry() {
        let tree = tree();
        assert_eq!(tree.lca(562, 28901), 543);
        assert_eq!(tree.lca(562, 1280), 2);
        assert_eq!(tree.lca(0, 562), 562);
        assert!(tree.is_ancestor_of(543, 562));
        assert!(tree.is_ancestor_of(562, 562));
        assert!(!tree.is_ancestor_of(562, 543));
    }

    #[test]
    fn resolves_like_kraken2() {
        let tree = tree();
        // Path scores: 562 = 6 + 2 (543 above it) = 8, 28901 = 3 + 2 = 5.
        let (list, total) = hits("562:6 543:2 28901:3 0:9");
        assert_eq!(total, 20);
        assert_eq!(tree.resolve(&list, total, 0.0), 562);
        assert_eq!(tree.resolve(&list, total, 0.3), 562); // needs 6
                                                          // Needs 7: the clades of 562 and 561 hold 6, so the call climbs to 543.
        assert_eq!(tree.resolve(&list, total, 0.31), 543);
        assert_eq!(tree.resolve(&list, total, 0.4), 543); // needs 8: 543 holds 11
        assert_eq!(tree.resolve(&list, total, 0.55), 543); // needs 11
        assert_eq!(tree.resolve(&list, total, 0.56), 0); // needs 12: nothing holds more than 11
                                                         // Equal path scores: the LCA of the tied taxa.
        let (list, total) = hits("562:4 28901:4");
        assert_eq!(tree.resolve(&list, total, 0.0), 543);
        assert_eq!(tree.resolve(&list, total, 1.0), 543);
        // A single hit is all-or-nothing.
        let (list, total) = hits("1280:3 0:7");
        assert_eq!(tree.resolve(&list, total, 0.3), 1280);
        assert_eq!(tree.resolve(&list, total, 0.31), 0);
        assert_eq!(tree.clade_support(&hits("562:6 543:2 28901:3").0, 543), 11);
    }

    #[test]
    fn taxa_missing_from_the_taxonomy_hang_from_the_root() {
        let tree = tree();
        assert!(!tree.contains(999));
        let (list, total) = hits("999:5 562:2");
        assert_eq!(tree.resolve(&list, total, 0.0), 999);
        // Ties with a known taxon meet at the root.
        let (list, total) = hits("999:3 562:3 998:3");
        assert_eq!(tree.resolve(&list, total, 0.0), 1);
        assert_eq!(tree.lca(999, 998), 1);
        assert_eq!(tree.lca(999, 999), 999);
        assert!(tree.is_ancestor_of(1, 999));
        assert!(!tree.is_ancestor_of(999, 562));
        assert_eq!(tree.clade_support(&list, 999), 3);
        assert_eq!(tree.clade_support(&list, 1), 9);
    }
}
