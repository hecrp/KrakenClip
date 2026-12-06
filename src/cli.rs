use crate::abundance_matrix::{validate_taxonomic_level, AbundanceMatrix};
use crate::biom::{BiomMatrixType, BiomTable};
use crate::bracken::{filter_bracken, parse_bracken_file, write_bracken_file};
use crate::cami::{self, CamiOptions};
use crate::combine::{self, CombineOptions};
use crate::confidence;
use crate::diversity::{
    alpha_from_bracken, beta_matrix_with, default_sample_name, intern_categories,
    load_category_counts_tsv, load_sample_counts_bracken, load_sample_counts_kreport,
    write_beta_matrix_with_precision, AlphaMetric, BetaMetric,
};
use crate::generate_test_data;
use crate::io_util::{open_buf_writer, STDIO_PATH};
use crate::kreport_builder;
use crate::krk_parser;
use crate::ktaxonomy_builder;
use crate::lineage::{self, LineageOptions};
use crate::logkrk_parser;
use crate::long_table;
use crate::report_filter;
use crate::sequence_processor;
use crate::taxon_query::{find_taxon_info, write_taxon_info};
use clap::{Args, Parser, Subcommand};
use memory_stats::memory_stats;
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::error::Error;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

#[derive(Parser)]
#[command(version = env!("CARGO_PKG_VERSION"), about = "A high-performance toolkit for processing Kraken2 reports, logs, and sequence files")]
struct Cli {
    /// Keep rank codes exactly as written. By default, domains that Kraken2
    /// <= 2.1.6 and make_ktaxonomy.py code as unranked with NCBI's 2025
    /// taxonomy (Bacteria/Archaea/Eukaryota as `R2`) are recoded to `D`,
    /// as Kraken2 >= 2.17 writes them.
    #[arg(long = "raw-ranks", global = true)]
    raw_ranks: bool,
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    Analyze(AnalyzeArgs),
    Extract(ExtractArgs),
    #[command(name = "abundance-matrix")]
    AbundanceMatrix(AbundanceMatrixArgs),
    #[command(name = "combine-kreports")]
    CombineKreports(CombineKreportsArgs),
    #[command(name = "filter-bracken")]
    FilterBracken(FilterBrackenArgs),
    /// Drops taxa with weak k-mer evidence or explained by negative controls
    #[command(name = "filter-kreport")]
    FilterKreport(FilterKreportArgs),
    #[command(name = "alpha-diversity")]
    AlphaDiversity(AlphaDiversityArgs),
    #[command(name = "beta-diversity")]
    BetaDiversity(BetaDiversityArgs),
    #[command(name = "make-kreport")]
    MakeKreport(MakeKreportArgs),
    /// Builds a make-kreport taxonomy from nodes.dmp, names.dmp and seqid2taxid.map
    #[command(name = "make-ktaxonomy")]
    MakeKtaxonomy(MakeKtaxonomyArgs),
    /// Re-calls Kraken2 output at a new confidence threshold, without re-running Kraken2
    Reclassify(ReclassifyArgs),
    #[command(name = "generate-test-data")]
    GenerateTestData(GenerateTestDataArgs),
}

#[derive(Args)]
struct AnalyzeArgs {
    report: String,
    #[arg(long)]
    json: Option<String>,
    #[arg(long = "tax-id")]
    taxon_id: Option<u32>,
}

#[derive(Args)]
struct ExtractArgs {
    sequence: String,
    log: String,
    #[arg(short, long)]
    output: String,
    #[arg(long = "sequence2", visible_alias = "s2")]
    sequence2: Option<String>,
    #[arg(long = "output2", visible_alias = "o2")]
    output2: Option<String>,
    #[arg(long)]
    report: Option<String>,
    #[arg(long)]
    taxids: String,
    #[arg(long = "include-children")]
    include_children: bool,
    #[arg(long = "include-parents")]
    include_parents: bool,
    #[arg(long)]
    exclude: bool,
    #[arg(long = "stats-output")]
    stats_output: Option<String>,
    /// Stop after writing this many matching records
    #[arg(long = "max")]
    max_reads: Option<usize>,
}

#[derive(Args)]
struct AbundanceMatrixArgs {
    #[arg(required = true)]
    input: Vec<String>,
    #[arg(short, long)]
    output: String,
    /// Output format: tsv, biom, mpa, krona, cami (CAMI/OPAL profile) or
    /// long (one row per sample and taxon)
    #[arg(long, default_value = "tsv")]
    format: String,
    #[arg(long = "biom-matrix-type", default_value = "sparse")]
    biom_matrix_type: String,
    /// Rank code of the matrix rows (tsv/biom, default S); restricts the
    /// long table to one rank
    #[arg(long)]
    level: Option<String>,
    #[arg(long = "min-abundance", default_value = "0.0")]
    min_abundance: f64,
    #[arg(long, conflicts_with = "absolute_counts")]
    normalize: bool,
    #[arg(long = "include-unclassified")]
    include_unclassified: bool,
    #[arg(long, conflicts_with = "absolute_counts")]
    proportions: bool,
    #[arg(long = "absolute-counts")]
    absolute_counts: bool,
    /// Include intermediate ranks in MPA/Krona lineages
    #[arg(long = "intermediate-ranks")]
    intermediate_ranks: bool,
    /// Use report percentages instead of clade reads for MPA
    #[arg(long = "percentages")]
    percentages: bool,
    /// Keep spaces in MPA taxon names
    #[arg(long = "keep-spaces")]
    keep_spaces: bool,
    /// Write an MPA header line
    #[arg(long = "display-header")]
    display_header: bool,
}

#[derive(Args)]
struct CombineKreportsArgs {
    #[arg(required = true)]
    input: Vec<String>,
    #[arg(short, long)]
    output: String,
    /// Comma-separated sample names (default: S1, S2, ...)
    #[arg(long = "sample-names", value_delimiter = ',')]
    sample_names: Vec<String>,
    /// Write the header lines (default; kept for KrakenTools compatibility)
    #[arg(long = "display-headers", conflicts_with = "no_headers")]
    display_headers: bool,
    /// Do not write the header lines
    #[arg(long = "no-headers")]
    no_headers: bool,
    /// Only write the combined columns, not one pair per sample
    #[arg(long = "only-combined")]
    only_combined: bool,
}

#[derive(Args)]
struct FilterBrackenArgs {
    #[arg(short, long)]
    input: String,
    #[arg(short, long)]
    output: String,
    #[arg(long = "include", value_delimiter = ',')]
    include: Vec<u32>,
    #[arg(long = "exclude", value_delimiter = ',')]
    exclude: Vec<u32>,
}

#[derive(Args)]
struct FilterKreportArgs {
    /// Kraken2 report with --report-minimizer-data columns, or KrakenUniq report
    input: String,
    #[arg(short, long)]
    output: String,
    /// Minimum distinct minimizers in the clade (KrakenUniq: unique k-mers)
    #[arg(long = "min-distinct-minimizers")]
    min_distinct: Option<u64>,
    /// Minimum reads in the clade
    #[arg(long = "min-reads")]
    min_reads: Option<u64>,
    /// Minimum distinct minimizers per clade read
    #[arg(long = "min-distinct-per-read")]
    min_distinct_per_read: Option<f64>,
    /// Comma-separated rank codes to filter (`S` also covers `S1`); default all
    #[arg(long, value_delimiter = ',')]
    ranks: Vec<String>,
    /// Negative-control report (repeatable): drop taxa whose share of reads
    /// is below --control-fold times their share in a control
    #[arg(long = "control")]
    controls: Vec<String>,
    /// How many times their share in the controls taxa must reach
    #[arg(long = "control-fold", default_value_t = 1.0, requires = "controls")]
    control_fold: f64,
}

#[derive(Args)]
struct AlphaDiversityArgs {
    #[arg(short, long, visible_alias = "filename", short_alias = 'f')]
    input: String,
    /// Alpha metric: shannon (Sh), berger-parker (BP), simpson (Si),
    /// inverse-simpson (ISi), fisher (F), observed (richness), pielou (J)
    /// or chao1
    #[arg(
        long = "type",
        visible_alias = "alpha",
        short_alias = 'a',
        default_value = "shannon"
    )]
    metric: String,
}

#[derive(Args)]
struct BetaDiversityArgs {
    #[arg(short = 'i', long = "input", required = true, num_args = 1..)]
    input: Vec<String>,
    #[arg(short, long)]
    output: String,
    /// Input type: bracken, kreport, or tsv
    #[arg(long = "type", default_value = "bracken")]
    input_type: String,
    /// Taxonomy level for bracken/kreport inputs (e.g. S, G, F, O or all).
    /// As in KrakenTools, rows whose rank code starts with the level are kept
    /// (S also keeps S1) and kreports are compared on direct reads.
    #[arg(long, short = 'l')]
    level: Option<String>,
    /// Category,count columns for generic TSV inputs
    #[arg(long = "cols", default_value = "0,1")]
    cols: String,
    /// Distance: braycurtis (KrakenTools), jaccard (presence/absence) or
    /// aitchison (Euclidean distance of CLR-transformed counts)
    #[arg(long, default_value = "braycurtis")]
    metric: String,
    /// Pseudocount added to every count before the CLR (aitchison only)
    #[arg(long, default_value_t = 1.0)]
    pseudocount: f64,
}

#[derive(Args)]
struct MakeKreportArgs {
    #[arg(short = 'k', long = "log")]
    log: String,
    #[arg(short = 't', long = "taxonomy")]
    taxonomy: String,
    #[arg(short, long)]
    output: String,
    #[arg(long = "use-read-len")]
    use_read_len: bool,
}

#[derive(Args)]
struct MakeKtaxonomyArgs {
    /// nodes.dmp from the database's taxonomy directory
    #[arg(long)]
    nodes: String,
    /// names.dmp from the database's taxonomy directory
    #[arg(long)]
    names: String,
    /// seqid2taxid.map from the database directory
    #[arg(long)]
    seqid2taxid: String,
    #[arg(short, long)]
    output: String,
}

#[derive(Args)]
struct ReclassifyArgs {
    /// Kraken2 per-read output (--output), with its k-mer hit lists
    #[arg(short = 'k', long = "log")]
    log: String,
    /// Database taxonomy in make_ktaxonomy format (see make-ktaxonomy)
    #[arg(short = 't', long = "taxonomy")]
    taxonomy: String,
    /// New confidence threshold (0 to 1), as kraken2 --confidence
    #[arg(short, long)]
    confidence: f64,
    /// Re-called per-read output, in Kraken2's format
    #[arg(short, long)]
    output: String,
    /// Also write a Kraken report of the new calls
    #[arg(long)]
    report: Option<String>,
    /// Also write per-read original and new calls with their confidence (TSV)
    #[arg(long)]
    scores: Option<String>,
}

#[derive(Args)]
struct GenerateTestDataArgs {
    #[arg(short, long)]
    output: String,
    #[arg(short, long)]
    lines: usize,
    #[arg(short, long)]
    r#type: String,
    /// Seed for reproducible data (random when omitted)
    #[arg(long)]
    seed: Option<u64>,
}

pub fn run_cli() {
    let cli = Cli::parse();
    crate::ranks::set_domain_recoding(!cli.raw_ranks);
    let result = match cli.command {
        Commands::Analyze(args) => run_analyze(args),
        Commands::Extract(args) => run_extract(args),
        Commands::AbundanceMatrix(args) => run_abundance_matrix(args),
        Commands::CombineKreports(args) => run_combine_kreports(args),
        Commands::FilterBracken(args) => run_filter_bracken(args),
        Commands::FilterKreport(args) => run_filter_kreport(args),
        Commands::AlphaDiversity(args) => run_alpha_diversity(args),
        Commands::BetaDiversity(args) => run_beta_diversity(args),
        Commands::MakeKreport(args) => run_make_kreport(args),
        Commands::MakeKtaxonomy(args) => run_make_ktaxonomy(args),
        Commands::Reclassify(args) => run_reclassify(args),
        Commands::GenerateTestData(args) => run_generate_test_data(args),
    };
    if let Err(e) = result {
        if is_broken_pipe(e.as_ref()) {
            // The reader went away (e.g. `| head`): stop quietly, like other
            // Unix tools, instead of reporting an error.
            std::process::exit(0);
        }
        eprintln!("Error: {}", e);
        std::process::exit(1);
    }
}

/// At most one of `paths` may be `-`: there is only one stdin and one stdout.
fn check_single_stdio<'a>(
    paths: impl IntoIterator<Item = &'a str>,
    stream: &str,
) -> Result<(), Box<dyn Error>> {
    if paths.into_iter().filter(|path| *path == STDIO_PATH).count() > 1 {
        return Err(
            format!("only one {stream} path may be '-' ({stream} is a single stream)").into(),
        );
    }
    Ok(())
}

fn is_broken_pipe(error: &(dyn Error + 'static)) -> bool {
    error
        .downcast_ref::<std::io::Error>()
        .is_some_and(|error| error.kind() == std::io::ErrorKind::BrokenPipe)
}

fn run_analyze(args: AnalyzeArgs) -> Result<(), Box<dyn Error>> {
    let before_memory = memory_stats().map(|s| s.physical_mem).unwrap_or(0);
    let start_time = Instant::now();
    let (report, parse_time) = krk_parser::parse_kraken2_report(&args.report)
        .map_err(|e| format!("Error parsing Kraken2 report file '{}': {}", args.report, e))?;
    // `--json -` makes stdout pure JSON, so the summary goes to stderr.
    let json_to_stdout = args.json.as_deref() == Some(STDIO_PATH);
    if json_to_stdout && args.taxon_id.is_some() {
        return Err("--json - cannot be combined with --tax-id (both write to stdout)".into());
    }
    // Buffered, locked output: the subtree can be long, and write errors
    // (a closed pipe) must come back as errors, not `println!` panics.
    let mut out: Box<dyn Write> = if json_to_stdout {
        Box::new(std::io::stderr().lock())
    } else {
        Box::new(BufWriter::new(std::io::stdout().lock()))
    };
    if let Some(taxon_id) = args.taxon_id {
        match find_taxon_info(&report.root, taxon_id as u64) {
            Some(taxon_info) => write_taxon_info(&mut out, &taxon_info)?,
            None => writeln!(out, "Taxon with ID {} not found", taxon_id)?,
        }
    }
    if let Some(json_output) = args.json {
        krk_parser::write_json_report(&report, &json_output)
            .map_err(|e| format!("Error writing JSON report '{}': {}", json_output, e))?;
        if !json_to_stdout {
            writeln!(out, "JSON report written to {}", json_output)?;
        }
    }
    let after_memory = memory_stats().map(|s| s.physical_mem).unwrap_or(0);
    writeln!(
        out,
        "Total time: {:.6} seconds",
        start_time.elapsed().as_secs_f64()
    )?;
    writeln!(out, "File parsing time: {:.6} seconds", parse_time)?;
    writeln!(
        out,
        "Memory usage: {} bytes",
        after_memory.saturating_sub(before_memory)
    )?;
    out.flush()?;
    Ok(())
}

fn run_extract(args: ExtractArgs) -> Result<(), Box<dyn Error>> {
    check_single_stdio(
        [
            Some(&args.sequence),
            Some(&args.log),
            args.sequence2.as_ref(),
            args.report.as_ref(),
        ]
        .into_iter()
        .flatten()
        .map(String::as_str),
        "input",
    )?;
    check_single_stdio(
        [
            Some(&args.output),
            args.output2.as_ref(),
            args.stats_output.as_ref(),
        ]
        .into_iter()
        .flatten()
        .map(String::as_str),
        "output",
    )?;
    if args.sequence2.is_some() != args.output2.is_some() {
        return Err(
            "--sequence2/--s2 and --output2/--o2 must be provided together for paired-end extraction."
                .into(),
        );
    }

    let taxids: HashSet<u32> = args
        .taxids
        .split(',')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| {
            s.parse::<u32>()
                .map_err(|_| format!("Invalid taxid '{s}': expected an unsigned integer"))
        })
        .collect::<Result<_, _>>()?;
    if taxids.is_empty() {
        return Err("at least one taxid is required".into());
    }

    let original_taxids = taxids.clone();
    let mut expanded_taxids = taxids.clone();

    if (args.include_children || args.include_parents) && args.report.is_some() {
        let report_file = args.report.clone().unwrap();
        eprintln!("Reading taxonomy from report file: {}", report_file);
        let (report, _) = krk_parser::parse_kraken2_report(&report_file)
            .map_err(|e| format!("Error parsing Kraken2 report file '{}': {}", report_file, e))?;
        let mut expanded_count = 0;
        let mut new_taxids = HashSet::with_capacity(taxids.len() * 10);
        new_taxids.extend(taxids.iter().copied());
        for &taxid in &taxids {
            if args.include_children {
                let children = report.index.all_descendants(taxid);
                expanded_count += children.len();
                new_taxids.extend(children);
            }
            if args.include_parents {
                let parents = report.index.all_ancestors(taxid);
                expanded_count += parents.len();
                new_taxids.extend(parents);
            }
        }
        expanded_taxids = new_taxids;
        eprintln!(
            "Expanded to {} taxids (added {} through hierarchy)",
            expanded_taxids.len(),
            expanded_count
        );
    } else if (args.include_children || args.include_parents) && args.report.is_none() {
        return Err("A report file (--report) is required when using --include-children or --include-parents options.".into());
    }

    let want_stats = args.stats_output.is_some();
    let mut taxid_counts: HashMap<u32, u64> = HashMap::new();
    let readids = if want_stats {
        logkrk_parser::parse_kraken_output_with_taxids(
            &args.log,
            &expanded_taxids,
            &mut taxid_counts,
        )
        .map_err(|e| format!("Error parsing Kraken2 log file: {}", e))?
    } else {
        logkrk_parser::parse_kraken_output(&args.log, &expanded_taxids)
            .map_err(|e| format!("Error parsing Kraken2 log file: {}", e))?
    };

    let stats = if let (Some(sequence2), Some(output2)) = (&args.sequence2, &args.output2) {
        sequence_processor::process_paired_sequence_files(
            &args.sequence,
            sequence2,
            &readids,
            &args.output,
            output2,
            args.exclude,
            args.max_reads,
        )
        .map_err(|e| std::io::Error::other(e.to_string()))?
    } else {
        sequence_processor::process_sequence_files(
            std::slice::from_ref(&args.sequence),
            &readids,
            &args.output,
            args.exclude,
            args.max_reads,
        )
        .map_err(|e| std::io::Error::other(e.to_string()))?
    };

    eprintln!("Sequences extracted successfully to {}", args.output);
    if let Some(output2) = &args.output2 {
        eprintln!("Paired sequences written to {}", output2);
    }
    eprintln!(
        "{} sequences matching {} taxids",
        stats.written_sequences,
        expanded_taxids.len()
    );

    if let Some(ref stats_file) = args.stats_output {
        generate_statistics_file(stats_file, &taxid_counts, &original_taxids, stats, &args)?;
        eprintln!("Statistics written to {}", stats_file);
    }
    Ok(())
}

fn generate_statistics_file(
    stats_file: &str,
    taxid_counts: &HashMap<u32, u64>,
    original_taxids: &HashSet<u32>,
    process_stats: sequence_processor::ProcessStats,
    args: &ExtractArgs,
) -> Result<(), Box<dyn Error>> {
    let mut writer = open_buf_writer(stats_file)?;
    let total_sequences = process_stats.total_sequences;
    // Reads assigned to the selected taxids in the Kraken log. Per-taxid
    // percentages are relative to this total.
    let mut total_matched = 0_u64;
    let mut total_original_taxids = 0;
    let mut total_expanded_taxids = 0;
    let mut orig_sequences = 0;
    let mut expanded_sequences = 0;
    let mut stats: Vec<(u32, u64, bool)> = Vec::with_capacity(taxid_counts.len());
    for (taxid, &count) in taxid_counts {
        total_matched += count;
        let is_original = original_taxids.contains(taxid);
        if is_original {
            total_original_taxids += 1;
            orig_sequences += count;
        } else {
            total_expanded_taxids += 1;
            expanded_sequences += count;
        }
        stats.push((*taxid, count, is_original));
    }
    stats.sort_by_key(|entry| (std::cmp::Reverse(entry.1), entry.0));
    let written = process_stats.written_sequences;
    let percent_written = if total_sequences > 0 {
        (written as f64 / total_sequences as f64) * 100.0
    } else {
        0.0
    };
    writeln!(writer, "# KrakenClip Extraction Statistics")?;
    writeln!(
        writer,
        "# Date: {}",
        jiff::ZonedDateTime::now().strftime("%Y-%m-%d %H:%M:%S")
    )?;
    writeln!(writer, "# Input file: {}", args.sequence)?;
    writeln!(writer, "# Kraken output: {}", args.log)?;
    writeln!(writer, "# Include children: {}", args.include_children)?;
    writeln!(writer, "# Include parents: {}", args.include_parents)?;
    writeln!(writer, "# Exclude mode: {}", args.exclude)?;
    if let Some(max_reads) = args.max_reads {
        writeln!(writer, "# Max records: {}", max_reads)?;
    }
    writeln!(writer, "# Total sequences read: {}", total_sequences)?;
    writeln!(
        writer,
        "# Total sequences written: {} ({:.2}%)",
        written, percent_written
    )?;
    writeln!(
        writer,
        "# Reads matching taxids in Kraken output: {}",
        total_matched
    )?;
    writeln!(
        writer,
        "# Original taxids: {} (sequences: {})",
        total_original_taxids, orig_sequences
    )?;
    writeln!(
        writer,
        "# Expanded taxids: {} (sequences: {})",
        total_expanded_taxids, expanded_sequences
    )?;
    writeln!(writer)?;
    writeln!(
        writer,
        "taxid,sequences,percent_of_extracted,percent_of_total,is_original"
    )?;
    for (taxid, count, is_original) in stats {
        let percent_of_extracted = if total_matched > 0 {
            (count as f64 / total_matched as f64) * 100.0
        } else {
            0.0
        };
        let percent_of_total = if total_sequences > 0 {
            (count as f64 / total_sequences as f64) * 100.0
        } else {
            0.0
        };
        writeln!(
            writer,
            "{},{},{:.4},{:.4},{}",
            taxid, count, percent_of_extracted, percent_of_total, is_original
        )?;
    }
    writer.finish()?;
    Ok(())
}

fn run_abundance_matrix(args: AbundanceMatrixArgs) -> Result<(), Box<dyn Error>> {
    check_single_stdio(args.input.iter().map(String::as_str), "input")?;
    let level = args.level.as_deref().unwrap_or("S");
    if !validate_taxonomic_level(level) {
        return Err(format!(
            "The taxonomic level '{level}' is not valid. Use D/K, P, C, O, F, G or S."
        )
        .into());
    }
    if args.min_abundance < 0.0 {
        return Err("Minimum abundance cannot be negative".into());
    }
    let supported = ["tsv", "biom", "mpa", "krona", "cami", "long"];
    if !supported.contains(&args.format.as_str()) {
        return Err(format!(
            "Unsupported output format '{}'. Use 'tsv', 'biom', 'mpa', 'krona', 'cami' or 'long'.",
            args.format
        )
        .into());
    }

    let lineage_options = LineageOptions {
        intermediate_ranks: args.intermediate_ranks,
        use_percentages: args.percentages,
        replace_spaces: !args.keep_spaces,
        display_header: args.display_header,
    };

    if matches!(args.format.as_str(), "mpa" | "krona") {
        return run_lineage_export(&args, lineage_options);
    }

    if matches!(args.format.as_str(), "cami" | "long") {
        return run_sample_rows_export(&args);
    }

    let jobs = sample_jobs(&args.input);

    let parsed: Result<Vec<_>, String> = jobs
        .par_iter()
        .map(|(file, sample_name)| {
            eprintln!("Processing sample: {sample_name}");
            let (report, _) = krk_parser::parse_kraken2_report(file)
                .map_err(|error| format!("Error parsing Kraken2 report file '{file}': {error}"))?;
            Ok((sample_name.clone(), report))
        })
        .collect();
    let reports = parsed?;

    match args.format.as_str() {
        "tsv" | "biom" => {
            let biom_matrix_type = match args.biom_matrix_type.as_str() {
                "dense" => BiomMatrixType::Dense,
                "sparse" => BiomMatrixType::Sparse,
                other => {
                    return Err(format!(
                        "Unsupported BIOM matrix type '{other}'. Use 'dense' or 'sparse'."
                    )
                    .into())
                }
            };
            let mut matrix = AbundanceMatrix::new(level);
            matrix.set_force_include_unclassified(args.include_unclassified);
            let proportional = args.normalize || args.proportions || !args.absolute_counts;
            for (sample_name, report) in &reports {
                matrix.add_sample(report, sample_name, args.min_abundance, proportional);
            }
            if args.format == "tsv" {
                matrix.write_matrix(&args.output)?;
                eprintln!(
                    "Abundance matrix successfully generated in: {}",
                    args.output
                );
            } else {
                BiomTable::from_abundance_matrix(&matrix, biom_matrix_type)
                    .write_json(&args.output)?;
                eprintln!(
                    "BIOM format output successfully generated in: {}",
                    args.output
                );
            }
        }
        _ => unreachable!(),
    }
    Ok(())
}

/// `(input path, sample name)` pairs: samples are named after the file stem
/// (`sample_<n>` for stdin), with `_<n>` added to repeated names.
fn sample_jobs(inputs: &[String]) -> Vec<(String, String)> {
    let mut used_sample_names = HashSet::new();
    inputs
        .iter()
        .enumerate()
        .map(|(index, file)| {
            let default_name = format!("sample_{}", index + 1);
            let base_name = Path::new(file)
                .file_stem()
                .and_then(|name| name.to_str())
                .filter(|_| file != STDIO_PATH)
                .unwrap_or(&default_name);
            let sample_name = if used_sample_names.insert(base_name.to_string()) {
                base_name.to_string()
            } else {
                format!("{base_name}_{}", index + 1)
            };
            (file.clone(), sample_name)
        })
        .collect()
}

/// Exports written from each report's rows under its sample name: CAMI
/// profiles (one section per report, percentages of classified reads, of
/// all reads with `--include-unclassified`) and long tables.
fn run_sample_rows_export(args: &AbundanceMatrixArgs) -> Result<(), Box<dyn Error>> {
    if args.format == "cami" && args.absolute_counts {
        return Err("CAMI profiles hold percentages; --absolute-counts does not apply".into());
    }
    let parsed: Result<Vec<_>, String> = sample_jobs(&args.input)
        .into_par_iter()
        .map(|(file, sample_name)| {
            let rows = krk_parser::collect_flat_taxons(&file, None)
                .map_err(|error| format!("Error parsing Kraken2 report file '{file}': {error}"))?;
            Ok((sample_name, rows))
        })
        .collect();
    let samples = parsed?;
    if args.format == "long" {
        long_table::write_long_table(&samples, &args.output, args.level.as_deref())?;
        eprintln!("Long table successfully generated in: {}", args.output);
        return Ok(());
    }
    let options = CamiOptions {
        include_unclassified: args.include_unclassified,
        min_percentage: args.min_abundance,
    };
    cami::write_cami(&samples, &args.output, options)?;
    eprintln!("CAMI profile successfully generated in: {}", args.output);
    Ok(())
}

/// MPA / Krona exports, which follow KrakenTools and read reports line by line.
/// Samples are named after the report file name, as kreport2mpa does.
fn run_lineage_export(
    args: &AbundanceMatrixArgs,
    options: LineageOptions,
) -> Result<(), Box<dyn Error>> {
    if args.format == "krona" && args.input.len() != 1 {
        return Err(
            "Krona export supports a single input report (KrakenTools kreport2krona semantics)"
                .into(),
        );
    }
    let parsed: Result<Vec<_>, String> = args
        .input
        .par_iter()
        .map(|file| {
            let rows = krk_parser::collect_flat_taxons(file, None)
                .map_err(|error| format!("Error parsing Kraken2 report file '{file}': {error}"))?;
            let name = Path::new(file)
                .file_name()
                .and_then(|name| name.to_str())
                .unwrap_or(file)
                .to_string();
            Ok((name, rows))
        })
        .collect();
    let samples = parsed?;

    if args.format == "mpa" {
        lineage::write_mpa(&samples, &args.output, options)?;
        eprintln!(
            "MPA format output successfully generated in: {}",
            args.output
        );
    } else {
        lineage::write_krona_file(&samples[0].1, &args.output, options)?;
        eprintln!(
            "Krona format output successfully generated in: {}",
            args.output
        );
    }
    Ok(())
}

fn run_combine_kreports(args: CombineKreportsArgs) -> Result<(), Box<dyn Error>> {
    check_single_stdio(args.input.iter().map(String::as_str), "input")?;
    let _ = args.display_headers;
    let options = CombineOptions {
        sample_names: args.sample_names,
        no_headers: args.no_headers,
        only_combined: args.only_combined,
    };
    combine::combine_kreports(&args.input, &args.output, &options)?;
    eprintln!("Combined report written to {}", args.output);
    Ok(())
}

fn run_filter_bracken(args: FilterBrackenArgs) -> Result<(), Box<dyn Error>> {
    if !args.include.is_empty() && !args.exclude.is_empty() {
        return Err("--include and --exclude are mutually exclusive".into());
    }
    let records = parse_bracken_file(&args.input)?;
    let include = if args.include.is_empty() {
        None
    } else {
        Some(args.include.into_iter().collect::<HashSet<_>>())
    };
    let exclude = if args.exclude.is_empty() {
        None
    } else {
        Some(args.exclude.into_iter().collect::<HashSet<_>>())
    };
    let filtered = filter_bracken(&records, include.as_ref(), exclude.as_ref());
    write_bracken_file(&args.output, &filtered)?;
    eprintln!(
        "Wrote {} Bracken records to {}",
        filtered.len(),
        args.output
    );
    Ok(())
}

fn run_filter_kreport(args: FilterKreportArgs) -> Result<(), Box<dyn Error>> {
    if args.min_distinct.is_none()
        && args.min_reads.is_none()
        && args.min_distinct_per_read.is_none()
        && args.controls.is_empty()
    {
        return Err(
            "give at least one threshold: --min-distinct-minimizers, --min-reads, --min-distinct-per-read or --control"
                .into(),
        );
    }
    if !(args.control_fold > 0.0 && args.control_fold.is_finite()) {
        return Err("--control-fold must be a positive number".into());
    }
    check_single_stdio(
        std::iter::once(args.input.as_str()).chain(args.controls.iter().map(String::as_str)),
        "input",
    )?;
    let controls = if args.controls.is_empty() {
        None
    } else {
        Some(report_filter::ControlProfile::from_reports(&args.controls)?)
    };
    let filter = report_filter::ReportFilter {
        min_distinct: args.min_distinct,
        min_reads: args.min_reads,
        min_distinct_per_read: args.min_distinct_per_read,
        ranks: args.ranks,
        controls,
        control_fold: args.control_fold,
    };
    let summary = report_filter::filter_report(&args.input, &args.output, &filter)?;
    eprintln!(
        "Removed {} of {} taxa ({} direct reads moved to their ancestors); written to {}",
        summary.removed, summary.taxa, summary.moved_reads, args.output
    );
    Ok(())
}

fn run_alpha_diversity(args: AlphaDiversityArgs) -> Result<(), Box<dyn Error>> {
    let metric = AlphaMetric::parse(&args.metric)
        .ok_or_else(|| format!("unsupported alpha metric '{}'", args.metric))?;
    let records = parse_bracken_file(&args.input)?;
    let value = alpha_from_bracken(&records, metric);
    println!("{value:.6}");
    Ok(())
}

fn run_beta_diversity(args: BetaDiversityArgs) -> Result<(), Box<dyn Error>> {
    check_single_stdio(args.input.iter().map(String::as_str), "input")?;
    if !(args.pseudocount > 0.0 && args.pseudocount.is_finite()) {
        return Err("--pseudocount must be a positive number".into());
    }
    let metric = BetaMetric::parse(&args.metric, args.pseudocount).ok_or_else(|| {
        format!(
            "unsupported beta metric '{}' (use braycurtis, jaccard or aitchison)",
            args.metric
        )
    })?;
    type LoadResult<T> = Result<T, Box<dyn Error + Send + Sync>>;
    let send_error = |e: Box<dyn Error>| -> Box<dyn Error + Send + Sync> { e.to_string().into() };
    let names: Vec<String> = args
        .input
        .iter()
        .enumerate()
        .map(|(index, path)| default_sample_name(path, index))
        .collect();

    let samples: LoadResult<Vec<_>> = match args.input_type.as_str() {
        "bracken" | "kreport" => {
            let kreport = args.input_type == "kreport";
            args.input
                .par_iter()
                .zip(&names)
                .map(|(path, name)| {
                    let level = args.level.as_deref();
                    if kreport {
                        load_sample_counts_kreport(path, name, level).map_err(send_error)
                    } else {
                        load_sample_counts_bracken(path, name, level).map_err(send_error)
                    }
                })
                .collect()
        }
        "tsv" => {
            let mut parts = args.cols.split(',');
            let category = parts
                .next()
                .ok_or("cols must be category,count")?
                .trim()
                .parse::<usize>()
                .map_err(|_| "invalid category column")?;
            let count = parts
                .next()
                .ok_or("cols must be category,count")?
                .trim()
                .parse::<usize>()
                .map_err(|_| "invalid count column")?;
            let loaded: LoadResult<Vec<_>> = args
                .input
                .par_iter()
                .zip(&names)
                .map(|(path, name)| {
                    load_category_counts_tsv(path, name, category, count).map_err(send_error)
                })
                .collect();
            loaded.map(|loaded| intern_categories(&loaded))
        }
        other => Err(format!("unsupported beta input type '{other}'").into()),
    };
    let samples = samples.map_err(|e| e.to_string())?;
    let matrix = beta_matrix_with(&samples, metric);
    // Bray–Curtis keeps KrakenTools' three decimals.
    let precision = if metric == BetaMetric::BrayCurtis {
        3
    } else {
        6
    };
    write_beta_matrix_with_precision(&samples, &matrix, &args.output, precision)?;
    eprintln!("Beta diversity matrix written to {}", args.output);
    Ok(())
}

fn run_make_kreport(args: MakeKreportArgs) -> Result<(), Box<dyn Error>> {
    check_single_stdio([args.log.as_str(), args.taxonomy.as_str()], "input")?;
    kreport_builder::make_kreport(&args.log, &args.taxonomy, &args.output, args.use_read_len)?;
    eprintln!("Kraken report written to {}", args.output);
    Ok(())
}

fn run_make_ktaxonomy(args: MakeKtaxonomyArgs) -> Result<(), Box<dyn Error>> {
    check_single_stdio(
        [
            args.nodes.as_str(),
            args.names.as_str(),
            args.seqid2taxid.as_str(),
        ],
        "input",
    )?;
    let summary = ktaxonomy_builder::make_ktaxonomy(
        &args.nodes,
        &args.names,
        &args.seqid2taxid,
        &args.output,
        !crate::ranks::domain_recoding(),
    )?;
    eprintln!(
        "Taxonomy with {} of {} taxa written to {}",
        summary.taxa_written, summary.nodes_read, args.output
    );
    Ok(())
}

fn run_reclassify(args: ReclassifyArgs) -> Result<(), Box<dyn Error>> {
    check_single_stdio([args.log.as_str(), args.taxonomy.as_str()], "input")?;
    check_single_stdio(
        [
            Some(&args.output),
            args.report.as_ref(),
            args.scores.as_ref(),
        ]
        .into_iter()
        .flatten()
        .map(String::as_str),
        "output",
    )?;
    let options = confidence::ReclassifyOptions {
        confidence: args.confidence,
        report: args.report.as_deref(),
        scores: args.scores.as_deref(),
    };
    let summary = confidence::reclassify(&args.log, &args.taxonomy, &args.output, &options)?;
    eprintln!(
        "{} reads: {} classified before, {} at confidence {} ({} calls changed)",
        summary.reads,
        summary.classified_before,
        summary.classified_after,
        args.confidence,
        summary.changed
    );
    if summary.unknown_taxa > 0 {
        eprintln!(
            "Warning: {} reads hit taxa missing from '{}' (placed under the root); is it the database's taxonomy?",
            summary.unknown_taxa, args.taxonomy
        );
    }
    if summary.malformed > 0 {
        eprintln!(
            "Warning: {} lines are not Kraken2 per-read output and were copied unchanged",
            summary.malformed
        );
    }
    Ok(())
}

fn run_generate_test_data(args: GenerateTestDataArgs) -> Result<(), Box<dyn Error>> {
    generate_test_data::generate_data_with_seed(&args.output, args.lines, &args.r#type, args.seed)?;
    eprintln!("Test data generated successfully");
    Ok(())
}
