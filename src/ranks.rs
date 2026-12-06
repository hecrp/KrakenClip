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

/// Kraken rank code for an NCBI rank name, as Kraken2 and
/// `make_ktaxonomy.py` map them. `domain` maps to `D` when `domain_as_d` is
/// set (Kraken2 >= 2.17); otherwise it is unranked like any other name.
pub fn code_for_rank_name(rank: &str, domain_as_d: bool) -> Option<&'static str> {
    Some(match rank {
        "superkingdom" => "D",
        "domain" if domain_as_d => "D",
        "phylum" => "P",
        "class" => "C",
        "order" => "O",
        "family" => "F",
        "genus" => "G",
        "species" => "S",
        _ => return None,
    })
}

/// Code of an unranked child of a taxon coded `parent`, following Kraken:
/// `X` -> `X1`, `X<n>` -> `X<n+1>`.
pub fn derived_code(parent: &str) -> String {
    let digits = parent.trim_start_matches(|c: char| !c.is_ascii_digit());
    let letters = &parent[..parent.len() - digits.len()];
    let depth: u32 = digits.parse().unwrap_or(0);
    let letters = if letters.is_empty() { "R" } else { letters };
    format!("{letters}{}", depth + 1)
}

/// Normalizes the rank column of report rows streamed in report (pre-)order,
/// so every reader sees Kraken rank codes:
///
/// - KrakenUniq rank names (`species`, `no rank`, ...) become codes: named
///   ranks map with [`code_for_rank_name`] plus `kingdom` as `K` (as
///   KrakenTools reads KrakenUniq reports), taxid 0 is `U`, taxid 1 is `R`,
///   and other taxa derive their code from their parent (`R1`, `G1`, ...).
/// - Codes that lost their letter are repaired. Kraken2 2.1.3 builds the code
///   with `string rank_str(&rank_code, 0, 1)`, which reads a single `char` as
///   a C string (undefined behaviour, fixed in 2.1.5); some builds, such as
///   the Ubuntu 24.04 package, write `1` for `R1` and an empty code for
///   superkingdoms. A digits-only code takes its parent's letter; an empty
///   code on Bacteria/Archaea/Eukaryota/Viruses is `D`.
/// - With domain recoding on, 2025-taxonomy domains coded `R<n>` become `D`
///   (see [`DomainRankFixer`]).
#[derive(Debug, Default)]
pub struct RankNormalizer {
    /// (report depth, code before domain recoding) of the row's ancestors:
    /// the first `len` entries; the rest are spare buffers, so rows are
    /// normalized without allocating.
    ancestors: Vec<(usize, String)>,
    len: usize,
    domains: Option<DomainRankFixer>,
}

/// Names of the top-level taxa that Kraken2 ranks as superkingdoms.
const SUPERKINGDOM_NAMES: [&str; 4] = ["Bacteria", "Archaea", "Eukaryota", "Viruses"];
const SUPERKINGDOM_TAXIDS: [u32; 4] = [2, 2157, 2759, 10239];

impl RankNormalizer {
    /// A normalizer that recodes domains when [`domain_recoding`] is on.
    pub fn new() -> Self {
        Self {
            ancestors: Vec::new(),
            len: 0,
            domains: domain_recoding().then(DomainRankFixer::new),
        }
    }

    /// Whether `rank` is a rank name rather than a Kraken code.
    pub fn is_rank_name(rank: &str) -> bool {
        rank.starts_with(|c: char| c.is_ascii_lowercase())
    }

    pub fn normalize(&mut self, depth: usize, taxid: u32, name: &str, rank: &mut String) {
        while self.len > 0 && self.ancestors[self.len - 1].0 >= depth {
            self.len -= 1;
        }
        let parent = self
            .len
            .checked_sub(1)
            .map(|last| self.ancestors[last].1.as_str());
        if Self::is_rank_name(rank) {
            let code = match taxid {
                0 => Some("U"),
                1 => Some("R"),
                _ if rank == "kingdom" => Some("K"),
                _ => code_for_rank_name(rank, domain_recoding()),
            };
            match code {
                Some(code) => {
                    rank.clear();
                    rank.push_str(code);
                }
                None => *rank = parent.map_or_else(|| "-".to_string(), derived_code),
            }
        } else if rank.is_empty() {
            if SUPERKINGDOM_TAXIDS.contains(&taxid) || SUPERKINGDOM_NAMES.contains(&name) {
                rank.push('D');
            }
        } else if rank.bytes().all(|byte| byte.is_ascii_digit()) {
            if let Some(parent) = parent {
                let letters = parent.trim_end_matches(|c: char| c.is_ascii_digit());
                rank.insert_str(0, letters);
            }
        }
        if self.len == self.ancestors.len() {
            self.ancestors.push((depth, String::new()));
        }
        let slot = &mut self.ancestors[self.len];
        slot.0 = depth;
        slot.1.clone_from(rank);
        self.len += 1;
        if let Some(domains) = self.domains.as_mut() {
            domains.fix(depth, taxid, name, rank);
        }
    }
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
            rank.clear();
            rank.push('D');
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
    fn derives_codes_like_kraken() {
        assert_eq!(derived_code("R"), "R1");
        assert_eq!(derived_code("D1"), "D2");
        assert_eq!(derived_code("S9"), "S10");
        assert_eq!(derived_code("-"), "-1");
    }

    #[test]
    fn codes_krakenuniq_rank_names() {
        let rows = [
            (0, 0, "no rank"),
            (0, 1, "no rank"),
            (1, 131567, "no rank"),
            (2, 2, "superkingdom"),
            (3, 1783272, "no rank"),
            (4, 1239, "phylum"),
            (5, 1280, "species"),
            (6, 1000000001, "sequence"),
            (2, 2759, "superkingdom"),
            (3, 33208, "kingdom"),
            (4, 6072, "no rank"),
            (1, 10239, "superkingdom"),
        ];
        let mut normalizer = RankNormalizer::new();
        let codes: Vec<String> = rows
            .iter()
            .map(|(depth, taxid, rank)| {
                let mut rank = rank.to_string();
                normalizer.normalize(*depth, *taxid, "", &mut rank);
                rank
            })
            .collect();
        assert_eq!(
            codes,
            ["U", "R", "R1", "D", "D1", "P", "S", "S1", "D", "K", "K1", "D"]
        );
    }

    #[test]
    fn repairs_codes_that_lost_their_letter() {
        // Kraken2 2.1.3 as packaged in Ubuntu 24.04, pre-2025 taxonomy.
        let rows = [
            (0, 0, "unclassified", "U"),
            (0, 1, "root", "R"),
            (1, 131567, "cellular organisms", "1"),
            (2, 2, "Bacteria", ""),
            (3, 1783272, "Terrabacteria group", "D1"),
            (4, 1239, "Bacillota", "P"),
            (5, 2290931, "Stenosarchaea group", "P1"),
            (6, 99, "unranked below P1", "2"),
            (1, 10239, "Viruses", ""),
            (2, 2731341, "Duplodnaviria", "1"),
        ];
        let mut normalizer = RankNormalizer::new();
        let codes: Vec<String> = rows
            .iter()
            .map(|(depth, taxid, name, rank)| {
                let mut rank = rank.to_string();
                normalizer.normalize(*depth, *taxid, name, &mut rank);
                rank
            })
            .collect();
        assert_eq!(
            codes,
            ["U", "R", "R1", "D", "D1", "P", "P1", "P2", "D", "D1"]
        );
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
