use crate::krk_parser::TaxonEntry;
use colored::*;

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

pub fn print_taxon_info(info: &TaxonInfo) {
    println!("{}", "Taxon Information:".bold());
    println!("ID: {}", info.taxon.taxon_id().to_string().cyan());
    println!("Name: {}", info.taxon.name.yellow());
    println!("Level: {}", info.taxon.level());
    println!(
        "Percentage: {}%",
        info.taxon.percentage.to_string().magenta()
    );
    println!(
        "Clade Fragments: {}",
        info.taxon.clade_fragments().to_string().blue()
    );
    println!(
        "Direct Fragments: {}",
        info.taxon.direct_fragments().to_string().blue()
    );
    println!("Rank Code: {}", info.taxon.rank_code().red());

    println!(
        "\n{}",
        "Taxonomic Subtree - C clade fragments - D direct fragments".bold()
    );
    print_taxonomic_tree(&info.parents, info.taxon, info.children());
}

fn print_taxonomic_tree(parents: &[&TaxonEntry], current: &TaxonEntry, children: &[TaxonEntry]) {
    for (i, parent) in parents.iter().enumerate() {
        println!(
            "{}├── {}: {} (C{}) (D{})",
            "│   ".repeat(i),
            parent.taxon_id(),
            parent.name,
            parent.clade_fragments(),
            parent.direct_fragments()
        );
    }

    let parent_depth = parents.len();
    println!(
        "{}└── {}: {} (C{}) (D{})",
        "│   ".repeat(parent_depth),
        current.taxon_id(),
        current.name.green(),
        current.clade_fragments(),
        current.direct_fragments()
    );

    print_children_tree(children, &"│   ".repeat(parent_depth + 1));
}

fn print_children_tree(children: &[TaxonEntry], prefix: &str) {
    for (i, child) in children.iter().enumerate() {
        let is_last = i == children.len() - 1;
        let current_prefix = if is_last {
            format!("{}└── ", prefix)
        } else {
            format!("{}├── ", prefix)
        };
        println!(
            "{}{}: {} (C{}) (D{})",
            current_prefix,
            child.taxon_id(),
            child.name,
            child.clade_fragments(),
            child.direct_fragments()
        );

        let new_prefix = if is_last {
            format!("{}    ", prefix)
        } else {
            format!("{}│   ", prefix)
        };
        print_children_tree(&child.children, &new_prefix);
    }
}
