use std::error::Error;
use std::io::BufRead;

use memchr::memmem;

use crate::hash::FastMap;
use crate::io_util::open_buf_reader;
use crate::logkrk_parser::parse_u64;
use crate::ranks::{misranked_domain, recoded_below_domain};
use crate::tabular::parse_u32_field;

#[derive(Debug, Clone)]
pub struct KTaxonomyNode {
    pub taxid: u32,
    pub parent: u32,
    pub rank: String,
    pub level: usize,
    pub name: String,
    /// Children in the order they appear in the taxonomy file.
    pub children: Vec<u32>,
}

#[derive(Debug, Default)]
pub struct KTaxonomy {
    pub nodes: FastMap<u32, KTaxonomyNode>,
}

const PIPE_SEPARATOR: &[u8] = b"\t|\t";

/// The first five fields of a taxonomy line, split on `\t|\t` (or on tabs
/// when the line has none); the name ends at the next separator.
fn taxonomy_fields(text: &[u8]) -> Option<[&[u8]; 5]> {
    let separator: &[u8] = if memmem::find(text, PIPE_SEPARATOR).is_some() {
        PIPE_SEPARATOR
    } else {
        b"\t"
    };
    let finder = memmem::Finder::new(separator);
    let mut fields = [&text[..0]; 5];
    let mut rest = text;
    for (index, field) in fields.iter_mut().enumerate() {
        match finder.find(rest) {
            Some(end) => {
                *field = &rest[..end];
                rest = &rest[end + separator.len()..];
            }
            None if index == 4 => *field = rest,
            None => return None,
        }
    }
    Some(fields)
}

impl KTaxonomy {
    /// Load condensed taxonomy produced by make_ktaxonomy.py:
    /// `taxid\t|\tparent\t|\trank\t|\tlevel\t|\tname`
    pub fn from_file(path: &str) -> Result<Self, Box<dyn Error>> {
        let mut reader = open_buf_reader(path)?;
        let mut line = Vec::new();
        let mut taxonomy = Self::default();
        // File order, so children lists are deterministic and follow the file.
        let mut order: Vec<(u32, u32)> = Vec::new();

        loop {
            line.clear();
            let bytes = reader.read_until(b'\n', &mut line)?;
            if bytes == 0 {
                break;
            }
            if line.iter().all(u8::is_ascii_whitespace) || line.starts_with(b"#") {
                continue;
            }

            let Some([taxid, parent, rank, level, name]) = taxonomy_fields(line.trim_ascii())
            else {
                continue;
            };
            let number =
                |field: &[u8]| parse_u64(field).and_then(|value| u32::try_from(value).ok());
            let taxid = number(taxid).ok_or_else(|| {
                format!(
                    "invalid taxid '{}' in taxonomy '{path}'",
                    String::from_utf8_lossy(taxid)
                )
            })?;
            let parent = number(parent).unwrap_or(taxid);
            let level = parse_u64(level).map_or(0, |level| level as usize);
            let rank = String::from_utf8_lossy(rank).into_owned();
            let name = String::from_utf8_lossy(name).into_owned();
            order.push((taxid, parent));
            taxonomy.nodes.insert(
                taxid,
                KTaxonomyNode {
                    taxid,
                    parent,
                    rank,
                    level,
                    name,
                    children: Vec::new(),
                },
            );
        }

        for (taxid, parent) in order {
            if taxid != parent {
                if let Some(parent_node) = taxonomy.nodes.get_mut(&parent) {
                    parent_node.children.push(taxid);
                }
            }
        }

        if crate::ranks::domain_recoding() {
            taxonomy.recode_domains();
        }
        Ok(taxonomy)
    }

    /// Recode domains that `make_ktaxonomy.py` coded as unranked (`R<n>`,
    /// with NCBI's 2025 `domain` rank) to `D`, and the unranked levels in
    /// their subtrees from `R<m>` to `D<m-n>`. See [`crate::ranks`].
    fn recode_domains(&mut self) {
        let domains: Vec<(u32, u32)> = self
            .nodes
            .values()
            .filter_map(|node| {
                misranked_domain(&node.rank, node.taxid, &node.name)
                    .map(|depth| (node.taxid, depth))
            })
            .collect();
        for (domain, original) in domains {
            if let Some(node) = self.nodes.get_mut(&domain) {
                node.rank = "D".to_string();
            }
            let mut stack = self.nodes[&domain].children.clone();
            while let Some(taxid) = stack.pop() {
                let Some(node) = self.nodes.get_mut(&taxid) else {
                    continue;
                };
                if let Some(code) = recoded_below_domain(&node.rank, original) {
                    node.rank = code;
                }
                stack.extend(node.children.iter().copied());
            }
        }
    }

    pub fn get(&self, taxid: u32) -> Option<&KTaxonomyNode> {
        self.nodes.get(&taxid)
    }
}

#[inline]
pub fn parse_taxid_field(bytes: &[u8]) -> Option<u32> {
    parse_u32_field(bytes)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn splits_both_taxonomy_layouts() {
        let fields = |line: &[u8]| taxonomy_fields(line).map(|fields| fields.map(<[u8]>::to_vec));
        let expected = Some([
            b"562".to_vec(),
            b"561".to_vec(),
            b"S".to_vec(),
            b"7".to_vec(),
            b"E. coli".to_vec(),
        ]);
        assert_eq!(fields(b"562\t|\t561\t|\tS\t|\t7\t|\tE. coli"), expected);
        assert_eq!(fields(b"562\t561\tS\t7\tE. coli"), expected);
        // The name ends at the next separator; four fields are not enough.
        assert_eq!(
            fields(b"562\t|\t561\t|\tS\t|\t7\t|\tE. coli\t|\tx"),
            expected
        );
        assert_eq!(fields(b"562\t|\t561\t|\tS\t|\t7"), None);
    }
    use tempfile::NamedTempFile;

    #[test]
    fn loads_pipe_separated_taxonomy() {
        let mut file = NamedTempFile::new().unwrap();
        writeln!(
            file,
            "1\t|\t1\t|\tR\t|\t0\t|\troot\n2\t|\t1\t|\tD\t|\t1\t|\tBacteria\n3\t|\t2\t|\tS\t|\t2\t|\tSpecies alpha"
        )
        .unwrap();
        let tax = KTaxonomy::from_file(file.path().to_str().unwrap()).unwrap();
        assert_eq!(tax.get(3).unwrap().parent, 2);
        assert_eq!(tax.get(1).unwrap().children, vec![2]);
    }

    #[test]
    fn recodes_domains_from_2025_ncbi_taxonomy() {
        // make_ktaxonomy.py output for a taxonomy with the `domain` rank.
        let mut file = NamedTempFile::new().unwrap();
        for line in [
            "1\t|\t1\t|\tR\t|\t0\t|\troot",
            "131567\t|\t1\t|\tR1\t|\t1\t|\tcellular organisms",
            "2\t|\t131567\t|\tR2\t|\t2\t|\tBacteria",
            "1783272\t|\t2\t|\tR3\t|\t3\t|\tBacillati",
            "1239\t|\t1783272\t|\tP\t|\t4\t|\tBacillota",
            "10239\t|\t1\t|\tR1\t|\t1\t|\tViruses",
        ] {
            writeln!(file, "{line}").unwrap();
        }
        let tax = KTaxonomy::from_file(file.path().to_str().unwrap()).unwrap();
        let rank = |taxid| tax.get(taxid).unwrap().rank.as_str();
        assert_eq!(
            [
                rank(131567),
                rank(2),
                rank(1783272),
                rank(1239),
                rank(10239)
            ],
            ["R1", "D", "D1", "P", "R1"]
        );
    }
}
