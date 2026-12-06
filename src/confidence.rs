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

use std::collections::HashMap;
use std::error::Error;
use std::io::{BufRead, Write};

use foldhash::fast::RandomState;
use rayon::prelude::*;

use crate::io_util::{open_buf_reader, open_buf_writer};
use crate::kreport_builder::write_kreport;
use crate::ktaxonomy::KTaxonomy;
use crate::logkrk_parser::parse_log_taxid;

type FastMap<K, V> = HashMap<K, V, RandomState>;

/// Parent links and depths of a taxonomy, for ancestor and LCA queries.
pub struct TaxonTree {
    /// taxid -> (parent, depth); roots have parent 0 and depth 0.
    links: FastMap<u32, (u32, u32)>,
    root: u32,
}

impl TaxonTree {
    pub fn from_taxonomy(taxonomy: &KTaxonomy) -> Self {
        let parent_of = |taxid: u32| -> u32 {
            match taxonomy.nodes.get(&taxid) {
                Some(node) if node.parent != taxid && taxonomy.nodes.contains_key(&node.parent) => {
                    node.parent
                }
                _ => 0,
            }
        };
        let mut links: FastMap<u32, (u32, u32)> = FastMap::default();
        let mut path: Vec<u32> = Vec::new();
        let mut on_path: FastMap<u32, ()> = FastMap::default();
        for &start in taxonomy.nodes.keys() {
            // Walk up to a taxon of known depth (or a root), then assign
            // depths back down the path.
            let mut taxid = start;
            let mut depth = loop {
                if let Some(&(_, depth)) = links.get(&taxid) {
                    break depth;
                }
                let parent = parent_of(taxid);
                if parent == 0 || on_path.contains_key(&parent) {
                    // A root, or a cycle cut at this taxon.
                    links.insert(taxid, (0, 0));
                    break 0;
                }
                path.push(taxid);
                on_path.insert(taxid, ());
                taxid = parent;
            };
            while let Some(taxid) = path.pop() {
                depth += 1;
                links.insert(taxid, (parent_of(taxid), depth));
            }
            on_path.clear();
        }
        let root = if links.contains_key(&1) { 1 } else { 0 };
        Self { links, root }
    }

    /// Parent and depth. Taxa missing from the taxonomy hang from the root,
    /// so a stale taxonomy degrades calls instead of failing.
    fn link(&self, taxid: u32) -> (u32, u32) {
        match self.links.get(&taxid) {
            Some(&link) => link,
            None if self.root != 0 && taxid != self.root => (self.root, 1),
            None => (0, 0),
        }
    }

    pub fn contains(&self, taxid: u32) -> bool {
        self.links.contains_key(&taxid)
    }

    fn up(&self, mut taxid: u32, mut depth: u32, target_depth: u32) -> u32 {
        while depth > target_depth && taxid != 0 {
            taxid = self.link(taxid).0;
            depth -= 1;
        }
        taxid
    }

    /// Lowest common ancestor; 0 acts as the identity, as in Kraken2.
    pub fn lca(&self, a: u32, b: u32) -> u32 {
        if a == 0 || b == 0 {
            return a.max(b);
        }
        let (_, depth_a) = self.link(a);
        let (_, depth_b) = self.link(b);
        let depth = depth_a.min(depth_b);
        let mut a = self.up(a, depth_a, depth);
        let mut b = self.up(b, depth_b, depth);
        while a != b {
            a = self.link(a).0;
            b = self.link(b).0;
        }
        a
    }

    /// Whether `ancestor` is `taxid` or one of its ancestors.
    pub fn is_ancestor_of(&self, ancestor: u32, taxid: u32) -> bool {
        let (_, depth) = self.link(taxid);
        let (_, ancestor_depth) = self.link(ancestor);
        ancestor_depth <= depth && self.up(taxid, depth, ancestor_depth) == ancestor
    }

    /// Kraken2's `ResolveTree`: the call for `hits` (sorted by taxid, no
    /// zeros) out of `total` k-mers at `confidence`.
    pub fn resolve(&self, hits: &[(u32, u64)], total: u64, confidence: f64) -> u32 {
        let required = (confidence * total as f64).ceil() as u64;
        let count_of = |taxid: u32| {
            hits.binary_search_by_key(&taxid, |hit| hit.0)
                .map_or(0, |index| hits[index].1)
        };

        let mut max_taxon = 0;
        let mut max_score = 0;
        for &(taxon, count) in hits {
            let mut score = count;
            let mut ancestor = self.link(taxon).0;
            while ancestor != 0 {
                score += count_of(ancestor);
                ancestor = self.link(ancestor).0;
            }
            match score.cmp(&max_score) {
                std::cmp::Ordering::Greater => {
                    max_score = score;
                    max_taxon = taxon;
                }
                std::cmp::Ordering::Equal => max_taxon = self.lca(max_taxon, taxon),
                std::cmp::Ordering::Less => {}
            }
        }

        if max_taxon == 0 || count_of(max_taxon) >= required {
            return max_taxon;
        }
        // Climb the lineage: each hit adds to the clades from its
        // intersection with the lineage, LCA(call, hit), upwards.
        let (_, call_depth) = self.link(max_taxon);
        let mut support = vec![0_u64; call_depth as usize + 1];
        for &(taxon, count) in hits {
            let junction = self.lca(max_taxon, taxon);
            if junction != 0 {
                support[(call_depth - self.link(junction).1) as usize] += count;
            }
        }
        let mut clade = 0;
        let mut taxon = max_taxon;
        for step in support {
            clade += step;
            if clade >= required {
                return taxon;
            }
            taxon = self.link(taxon).0;
            if taxon == 0 {
                break;
            }
        }
        0
    }

    /// k-mers of `hits` in the clade of `taxon`.
    pub fn clade_support(&self, hits: &[(u32, u64)], taxon: u32) -> u64 {
        if taxon == 0 {
            return 0;
        }
        hits.iter()
            .filter(|(hit, _)| self.is_ancestor_of(taxon, *hit))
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
        let count: u64 = std::str::from_utf8(&token[colon + 1..])
            .ok()?
            .parse()
            .ok()?;
        total += count;
        match &token[..colon] {
            b"A" => {}
            taxid => {
                let taxid: u32 = std::str::from_utf8(taxid).ok()?.parse().ok()?;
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

/// Re-call every read of a Kraken2 output at `options.confidence`.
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
    let mut writer = open_buf_writer(output_path)?;
    let mut scores = options.scores.map(open_buf_writer).transpose()?;
    if let Some(scores) = scores.as_mut() {
        writeln!(
            scores,
            "read_id\toriginal_taxid\toriginal_confidence\ttaxid\tconfidence"
        )?;
    }

    let mut summary = ReclassifySummary::default();
    let mut counts: FastMap<u32, u64> = FastMap::default();
    let mut lines: Vec<Vec<u8>> = Vec::with_capacity(LINES_PER_BATCH);
    loop {
        // Reuse the line buffers of the previous batch.
        let mut filled = 0;
        while filled < LINES_PER_BATCH {
            if filled == lines.len() {
                lines.push(Vec::new());
            }
            let line = &mut lines[filled];
            line.clear();
            if reader.read_until(b'\n', line)? == 0 {
                break;
            }
            filled += 1;
        }
        if filled == 0 {
            break;
        }
        let chunks: Vec<Chunk> = lines[..filled]
            .par_chunks(LINES_PER_TASK)
            .map(|lines| {
                let mut chunk = Chunk::default();
                let mut hits = Vec::new();
                for line in lines {
                    reclassify_line(line, &tree, &taxonomy, options, &mut hits, &mut chunk);
                }
                chunk
            })
            .collect();
        for chunk in chunks {
            writer.write_all(&chunk.output)?;
            if let Some(scores) = scores.as_mut() {
                scores.write_all(&chunk.scores)?;
            }
            for (taxid, count) in chunk.counts {
                *counts.entry(taxid).or_default() += count;
            }
            summary.merge(&chunk.summary);
        }
        if filled < LINES_PER_BATCH {
            break;
        }
    }
    writer.finish()?;
    if let Some(scores) = scores {
        scores.finish()?;
    }
    if let Some(report) = options.report {
        let counts: HashMap<u32, u64> = counts.into_iter().collect();
        write_kreport(taxonomy, &counts, log_path, report)?;
    }
    Ok(summary)
}

fn reclassify_line(
    line: &[u8],
    tree: &TaxonTree,
    taxonomy: &KTaxonomy,
    options: &ReclassifyOptions,
    hits: &mut Vec<(u32, u64)>,
    chunk: &mut Chunk,
) {
    let content = line.strip_suffix(b"\n").unwrap_or(line);
    let content = content.strip_suffix(b"\r").unwrap_or(content);
    let fields: Vec<&[u8]> = content.splitn(5, |byte| *byte == b'\t').collect();
    let parsed = match fields.as_slice() {
        [status @ (b"C" | b"U"), _, taxid, _, hitlist] => parse_log_taxid(taxid)
            .zip(parse_hitlist(hitlist, hits))
            .map(|(taxid, total)| (status[0] == b'C', taxid, total)),
        _ => None,
    };
    let Some((classified, original, total)) = parsed else {
        if !content.is_empty() {
            chunk.summary.malformed += 1;
        }
        chunk.output.extend_from_slice(line);
        return;
    };

    let summary = &mut chunk.summary;
    summary.reads += 1;
    if hits.iter().any(|(taxid, _)| !tree.contains(*taxid)) {
        summary.unknown_taxa += 1;
    }
    let original = if classified { original } else { 0 };
    // Kraken2 may have left a read unclassified for too few minimizer
    // groups, which cannot be recomputed: unclassified reads stay so.
    let call = if classified {
        tree.resolve(hits, total, options.confidence)
    } else {
        0
    };
    summary.classified_before += u64::from(classified);
    summary.classified_after += u64::from(call != 0);
    summary.changed += u64::from(call != original);
    *chunk.counts.entry(call).or_default() += 1;

    let [_, read_id, taxid_field, length, hitlist] = fields[..] else {
        unreachable!("five fields were matched above");
    };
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
        let _ = write!(out, "{name} (taxid {call})");
    } else {
        let _ = write!(out, "{call}");
    }
    out.push(b'\t');
    out.extend_from_slice(length);
    out.push(b'\t');
    out.extend_from_slice(hitlist);
    out.extend_from_slice(&line[content.len()..]);

    if options.scores.is_some() {
        let score = |taxon: u32| match total {
            0 => 0.0,
            total => tree.clade_support(hits, taxon) as f64 / total as f64,
        };
        let _ = writeln!(
            chunk.scores,
            "{}\t{original}\t{:.6}\t{call}\t{:.6}",
            String::from_utf8_lossy(read_id),
            score(original),
            score(call)
        );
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
}
