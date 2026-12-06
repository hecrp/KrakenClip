//! Rank-code repair for NCBI's 2025 taxonomy.
//!
//! In 2025 NCBI renamed the `superkingdom` rank to `domain` (Bacteria,
//! Archaea and Eukaryota). Kraken2 up to 2.1.6 and KrakenTools'
//! `make_ktaxonomy.py` only map `superkingdom` to `D`, so with a current
//! taxonomy the domains come out as unranked nodes (`R2` under
//! `cellular organisms`) and the unranked levels below them as `R3`, `R4`, ...
//! instead of `D1`, `D2`, .... Domain filters then find nothing and MPA/Krona
//! lineages lose their first level. Kraken2 2.17 fixed this by mapping both
//! ranks to `D`; this module applies the same recoding to existing reports and
//! taxonomies. Viruses (now `acellular root`) stay unranked, as in Kraken2
//! 2.17.

use std::sync::atomic::{AtomicBool, Ordering};

static RECODE_DOMAINS: AtomicBool = AtomicBool::new(true);

/// Enable or disable domain recoding for the whole process (the CLI's
/// `--raw-ranks` disables it). Enabled by default.
pub fn set_domain_recoding(enabled: bool) {
    RECODE_DOMAINS.store(enabled, Ordering::Relaxed);
}

/// Whether report and taxonomy readers recode misranked domains.
pub fn domain_recoding() -> bool {
    RECODE_DOMAINS.load(Ordering::Relaxed)
}

/// NCBI taxids of Bacteria, Archaea and Eukaryota.
const DOMAIN_TAXIDS: [u32; 3] = [2, 2157, 2759];
const DOMAIN_NAMES: [&str; 3] = ["Bacteria", "Archaea", "Eukaryota"];

/// `n` for an unranked code `R<n>` with `n >= 1`.
fn unranked_depth(rank: &str) -> Option<u32> {
    rank.strip_prefix('R')?
        .parse()
        .ok()
        .filter(|depth| *depth > 0)
}

/// If this taxon is a domain coded as unranked (`R<n>`), return `n`.
///
/// Domains are recognised by NCBI taxid or, for taxonomies with other ids
/// (e.g. custom builds), by their exact name.
pub fn misranked_domain(rank: &str, taxid: u32, name: &str) -> Option<u32> {
    let depth = unranked_depth(rank)?;
    (DOMAIN_TAXIDS.contains(&taxid) || DOMAIN_NAMES.contains(&name)).then_some(depth)
}

/// Code of an unranked descendant `R<m>` of a domain that was coded `R<n>`:
/// `D<m-n>`. `None` when `rank` is not an unranked code deeper than `n`.
pub fn recoded_below_domain(rank: &str, domain_depth: u32) -> Option<String> {
    let depth = unranked_depth(rank)?;
    (depth > domain_depth).then(|| format!("D{}", depth - domain_depth))
}

/// Recodes report rows streamed in report (pre-)order, using each row's
/// indentation depth to know when the domain's subtree ends.
#[derive(Debug, Default)]
pub struct DomainRankFixer {
    /// (report depth, original `R<n>` depth) of the domain being traversed.
    domain: Option<(usize, u32)>,
}

impl DomainRankFixer {
    pub fn new() -> Self {
        Self::default()
    }

    /// Fix `rank` in place for a row at `depth`.
    pub fn fix(&mut self, depth: usize, taxid: u32, name: &str, rank: &mut String) {
        if let Some((domain_depth, original)) = self.domain {
            if depth > domain_depth {
                if let Some(code) = recoded_below_domain(rank, original) {
                    *rank = code;
                }
                return;
            }
            self.domain = None;
        }
        if let Some(original) = misranked_domain(rank, taxid, name) {
            *rank = "D".to_string();
            self.domain = Some((depth, original));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fix_all(rows: &[(usize, u32, &str, &str)]) -> Vec<String> {
        let mut fixer = DomainRankFixer::new();
        rows.iter()
            .map(|(depth, taxid, name, rank)| {
                let mut rank = rank.to_string();
                fixer.fix(*depth, *taxid, name, &mut rank);
                rank
            })
            .collect()
    }

    #[test]
    fn recodes_domains_and_their_unranked_levels() {
        // Kraken2 2.1.6 with the 2025 NCBI taxonomy.
        let rows = [
            (0, 1, "root", "R"),
            (1, 131567, "cellular organisms", "R1"),
            (2, 2, "Bacteria", "R2"),
            (3, 1783272, "Bacillati", "R3"),
            (4, 1239, "Bacillota", "P"),
            (5, 91061, "Bacilli", "C"),
            (2, 2759, "Eukaryota", "R2"),
            (3, 33154, "Opisthokonta", "R3"),
            (4, 33208, "Metazoa", "R4"),
            (1, 10239, "Viruses", "R1"),
            (2, 2559587, "Riboviria", "R2"),
        ];
        assert_eq!(
            fix_all(&rows),
            ["R", "R1", "D", "D1", "P", "C", "D", "D1", "D2", "R1", "R2"]
        );
    }

    #[test]
    fn leaves_correct_reports_untouched() {
        let rows = [
            (0, 1, "root", "R"),
            (1, 131567, "cellular organisms", "R1"),
            (2, 2, "Bacteria", "D"),
            (3, 1783272, "Terrabacteria group", "D1"),
            (1, 10239, "Viruses", "D"),
        ];
        assert_eq!(fix_all(&rows), ["R", "R1", "D", "D1", "D"]);
    }

    #[test]
    fn recognises_domains_by_name_in_custom_taxonomies() {
        let rows = [
            (0, 1, "root", "R"),
            (1, 5, "Bacteria", "R1"),
            (2, 6, "Pseudomonadati", "R2"),
        ];
        assert_eq!(fix_all(&rows), ["R", "D", "D1"]);
    }
}
