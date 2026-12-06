use crate::krk_parser::TaxonEntry;
use colored::*;
use std::io::{self, Write};

/// A taxon with its ancestors (root first) and its subtree, borrowed from
/// the parsed report.
pub struct TaxonInfo<'a> {
    pub taxon: &'a TaxonEntry,
    pub parents: Vec<&'a TaxonEntry>,
}

impl<'a> TaxonInfo<'a> {
    /// Direct children; deeper descendants hang off each child.
    pub fn children(&self) -> &'a [TaxonEntry] {
        &self.taxon.children
    }
}

/// Find a taxon by id. Iterative depth-first search, so deep trees cannot
/// overflow the stack; nothing is cloned.
pub fn find_taxon_info(root: &TaxonEntry, target_tax_id: u64) -> Option<TaxonInfo<'_>> {
    // Each frame is a node and the index of its next child to visit.
    let mut path: Vec<(&TaxonEntry, usize)> = vec![(root, 0)];
    if root.taxon_id() == target_tax_id {
        return Some(TaxonInfo {
            taxon: root,
            parents: Vec::new(),
        });
    }
    while let Some((node, next_child)) = path.last_mut() {
        let Some(child) = node.children.get(*next_child) else {
            path.pop();
            continue;
        };
        *next_child += 1;
        if child.taxon_id() == target_tax_id {
            return Some(TaxonInfo {
                taxon: child,
                parents: path.iter().map(|(node, _)| *node).collect(),
            });
        }
        path.push((child, 0));
    }
    None
}

/// Write the taxon summary and its subtree to stdout.
pub fn print_taxon_info(info: &TaxonInfo<'_>) -> io::Result<()> {
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());
    write_taxon_info(&mut out, info)?;
    out.flush()
}

/// Write the taxon summary and its subtree. Write errors (such as a closed
/// pipe) are returned rather than panicking as `println!` would.
pub fn write_taxon_info<W: Write>(out: &mut W, info: &TaxonInfo<'_>) -> io::Result<()> {
    let taxon = info.taxon;
    writeln!(out, "{}", "Taxon Information:".bold())?;
    writeln!(out, "ID: {}", taxon.taxon_id().to_string().cyan())?;
    writeln!(out, "Name: {}", taxon.name.yellow())?;
    writeln!(out, "Level: {}", taxon.level())?;
    writeln!(
        out,
        "Percentage: {}%",
        taxon.percentage.to_string().magenta()
    )?;
    writeln!(
        out,
        "Clade Fragments: {}",
        taxon.clade_fragments().to_string().blue()
    )?;
    writeln!(
        out,
        "Direct Fragments: {}",
        taxon.direct_fragments().to_string().blue()
    )?;
    writeln!(out, "Rank Code: {}", taxon.rank_code().red())?;

    writeln!(
        out,
        "\n{}",
        "Taxonomic Subtree - C clade fragments - D direct fragments".bold()
    )?;
    write_taxonomic_tree(out, &info.parents, taxon, info.children())
}

const BRANCH: &str = "│   ";

fn write_taxonomic_tree<W: Write>(
    out: &mut W,
    parents: &[&TaxonEntry],
    current: &TaxonEntry,
    children: &[TaxonEntry],
) -> io::Result<()> {
    let mut prefix = String::new();
    for parent in parents {
        writeln!(
            out,
            "{prefix}├── {}: {} (C{}) (D{})",
            parent.taxon_id(),
            parent.name,
            parent.clade_fragments(),
            parent.direct_fragments()
        )?;
        prefix.push_str(BRANCH);
    }

    writeln!(
        out,
        "{prefix}└── {}: {} (C{}) (D{})",
        current.taxon_id(),
        current.name.green(),
        current.clade_fragments(),
        current.direct_fragments()
    )?;

    prefix.push_str(BRANCH);
    write_children_tree(out, children, &mut prefix)
}

/// `prefix` is extended for each level and restored before returning.
fn write_children_tree<W: Write>(
    out: &mut W,
    children: &[TaxonEntry],
    prefix: &mut String,
) -> io::Result<()> {
    for (i, child) in children.iter().enumerate() {
        let is_last = i == children.len() - 1;
        writeln!(
            out,
            "{prefix}{}{}: {} (C{}) (D{})",
            if is_last { "└── " } else { "├── " },
            child.taxon_id(),
            child.name,
            child.clade_fragments(),
            child.direct_fragments()
        )?;

        let restore = prefix.len();
        prefix.push_str(if is_last { "    " } else { BRANCH });
        write_children_tree(out, &child.children, prefix)?;
        prefix.truncate(restore);
    }
    Ok(())
}
