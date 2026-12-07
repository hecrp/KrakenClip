use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use flate2::write::GzEncoder;
use flate2::Compression;
use serde_json::Value;
use tempfile::tempdir;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures")
        .join(name)
}

fn run(arguments: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_krakenclip"))
        .args(arguments)
        .output()
        .expect("KrakenClip should execute")
}

#[test]
fn help_lists_commands() {
    let output = run(&["--help"]);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(output.status.success());
    assert!(stdout.contains("analyze"));
    assert!(stdout.contains("extract"));
    assert!(stdout.contains("abundance-matrix"));
    assert!(stdout.contains("combine-kreports"));
    assert!(stdout.contains("filter-bracken"));
    assert!(stdout.contains("alpha-diversity"));
    assert!(stdout.contains("beta-diversity"));
    assert!(stdout.contains("make-kreport"));
}

#[test]
fn analyze_reports_real_metrics_and_rejects_invalid_taxid() {
    let report = fixture("report_a.txt");
    let output = run(&["analyze", report.to_str().unwrap()]);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(output.status.success());
    assert!(stdout.contains("File parsing time"));
    assert!(!stdout.contains("Hierarchy build time"));

    let invalid = run(&["analyze", report.to_str().unwrap(), "--tax-id", "abc"]);
    assert!(!invalid.status.success());
    assert!(String::from_utf8(invalid.stderr)
        .unwrap()
        .contains("invalid value"));
}

#[test]
fn analyze_propagates_json_write_failures() {
    let directory = tempdir().unwrap();
    let report = fixture("report_a.txt");
    let output = run(&[
        "analyze",
        report.to_str().unwrap(),
        "--json",
        directory.path().to_str().unwrap(),
    ]);
    assert!(!output.status.success());
    assert!(String::from_utf8(output.stderr)
        .unwrap()
        .contains("Error writing JSON report"));
}

#[test]
fn extracts_complete_fastq_records() {
    let directory = tempdir().unwrap();
    let output_file = directory.path().join("selected.fastq");
    let output = run(&[
        "extract",
        fixture("reads.fastq").to_str().unwrap(),
        fixture("kraken.log").to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
        "--taxids",
        "3",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(
        fs::read_to_string(output_file).unwrap(),
        "@read1 description\nACGT\n+\n!!!!\n"
    );
}

#[test]
fn fasta_exclusion_preserves_following_headers() {
    let directory = tempdir().unwrap();
    let output_file = directory.path().join("selected.fasta");
    let output = run(&[
        "extract",
        fixture("reads.fasta").to_str().unwrap(),
        fixture("kraken.log").to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
        "--taxids",
        "3",
        "--exclude",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(
        fs::read_to_string(output_file).unwrap(),
        ">read2\nTGCA\n>read3\nAAAA\n"
    );
}

#[test]
fn rejects_truncated_fastq_records() {
    let directory = tempdir().unwrap();
    let input = directory.path().join("truncated.fastq");
    let output_file = directory.path().join("output.fastq");
    fs::write(&input, "@read1\nACGT\n+\n").unwrap();
    let output = run(&[
        "extract",
        input.to_str().unwrap(),
        fixture("kraken.log").to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
        "--taxids",
        "3",
    ]);
    assert!(!output.status.success());
    assert!(String::from_utf8(output.stderr)
        .unwrap()
        .contains("truncated FASTQ"));
}

#[test]
fn abundance_threshold_matches_output_units() {
    let directory = tempdir().unwrap();
    let proportional = directory.path().join("proportional.tsv");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        "--output",
        proportional.to_str().unwrap(),
        "--min-abundance",
        "50",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(
        fs::read_to_string(proportional).unwrap(),
        "Taxon\treport_a\n"
    );

    let absolute = directory.path().join("absolute.tsv");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        "--output",
        absolute.to_str().unwrap(),
        "--absolute-counts",
        "--min-abundance",
        "350",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(fs::read_to_string(absolute)
        .unwrap()
        .contains("Species alpha\t400.000000"));
}

#[test]
fn biom_contains_all_samples_with_sparse_data() {
    let directory = tempdir().unwrap();
    let output_file = directory.path().join("matrix.biom");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        fixture("report_b.txt").to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
        "--format",
        "biom",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let biom: Value = serde_json::from_slice(&fs::read(output_file).unwrap()).unwrap();
    assert_eq!(biom["shape"], serde_json::json!([3, 2]));
    assert_eq!(biom["matrix_type"], "sparse");
    assert_eq!(biom["columns"].as_array().unwrap().len(), 2);
    assert!(biom["data"]
        .as_array()
        .unwrap()
        .iter()
        .all(|entry| entry.as_array().unwrap().len() == 3));
}

#[test]
fn biom_dense_contains_row_major_values() {
    let directory = tempdir().unwrap();
    let output_file = directory.path().join("matrix.biom");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        fixture("report_b.txt").to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
        "--format",
        "biom",
        "--biom-matrix-type",
        "dense",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let biom: Value = serde_json::from_slice(&fs::read(output_file).unwrap()).unwrap();
    assert_eq!(biom["matrix_type"], "dense");
    assert!(biom["data"]
        .as_array()
        .unwrap()
        .iter()
        .all(|row| row.as_array().unwrap().len() == 2));
}

#[test]
fn kingdom_alias_selects_kraken_domain_rank() {
    let directory = tempdir().unwrap();
    let output_file = directory.path().join("domain.tsv");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
        "--level",
        "K",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(fs::read_to_string(output_file)
        .unwrap()
        .contains("Bacteria\t90.000000"));
}

#[test]
fn generated_report_has_requested_lines_and_valid_hierarchy() {
    let directory = tempdir().unwrap();
    let report = directory.path().join("generated.txt");
    let output = run(&[
        "generate-test-data",
        "--output",
        report.to_str().unwrap(),
        "--lines",
        "10",
        "--type",
        "dense",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(fs::read_to_string(&report).unwrap().lines().count(), 10);

    let analysis = run(&["analyze", report.to_str().unwrap(), "--tax-id", "1"]);
    assert!(analysis.status.success(), "{:?}", analysis.stderr);
}

#[test]
fn extract_include_children_uses_report_index() {
    let directory = tempdir().unwrap();
    let output_file = directory.path().join("selected.fastq");
    let stats_file = directory.path().join("stats.csv");
    let output = run(&[
        "extract",
        fixture("reads.fastq").to_str().unwrap(),
        fixture("kraken.log").to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
        "--taxids",
        "2",
        "--include-children",
        "--report",
        fixture("report_a.txt").to_str().unwrap(),
        "--stats-output",
        stats_file.to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let selected = fs::read_to_string(output_file).unwrap();
    assert!(selected.contains("@read1"));
    assert!(selected.contains("@read2"));
    let stats = fs::read_to_string(stats_file).unwrap();
    assert!(stats.contains("taxid,sequences"));
}

#[test]
fn extract_supports_gzip_and_paired_outputs() {
    let directory = tempdir().unwrap();
    let r1 = directory.path().join("reads_r1.fastq.gz");
    let r2 = directory.path().join("reads_r2.fastq.gz");
    let out1 = directory.path().join("out_r1.fastq.gz");
    let out2 = directory.path().join("out_r2.fastq");

    for (path, suffix) in [(&r1, "/1"), (&r2, "/2")] {
        let file = fs::File::create(path).unwrap();
        let mut encoder = GzEncoder::new(file, Compression::fast());
        write!(
            encoder,
            "@read1{suffix}\nACGT\n+\n!!!!\n@read2{suffix}\nTGCA\n+\n!!!!\n"
        )
        .unwrap();
        encoder.finish().unwrap();
    }

    let output = run(&[
        "extract",
        r1.to_str().unwrap(),
        fixture("kraken.log").to_str().unwrap(),
        "--sequence2",
        r2.to_str().unwrap(),
        "--output",
        out1.to_str().unwrap(),
        "--output2",
        out2.to_str().unwrap(),
        "--taxids",
        "3",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(out1.exists());
    assert_eq!(
        fs::read_to_string(out2).unwrap(),
        "@read1/2\nACGT\n+\n!!!!\n"
    );
}

#[test]
fn combine_kreports_and_mpa_formats() {
    let directory = tempdir().unwrap();
    let combined = directory.path().join("combined.txt");
    let output = run(&[
        "combine-kreports",
        fixture("report_a.txt").to_str().unwrap(),
        fixture("report_b.txt").to_str().unwrap(),
        "--output",
        combined.to_str().unwrap(),
        "--display-headers",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let contents = fs::read_to_string(combined).unwrap();
    assert!(contents.contains("Species alpha"));
    assert!(contents.contains("tot_all"));
    assert!(contents.contains("S1_all"));
    assert!(contents.contains("#S2\t"));

    let only = directory.path().join("only.txt");
    let output = run(&[
        "combine-kreports",
        fixture("report_a.txt").to_str().unwrap(),
        fixture("report_b.txt").to_str().unwrap(),
        "--output",
        only.to_str().unwrap(),
        "--only-combined",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(fs::read_to_string(only).unwrap().contains("\tR\t1\t"));

    let mpa = directory.path().join("matrix.mpa");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        "--output",
        mpa.to_str().unwrap(),
        "--format",
        "mpa",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let mpa_text = fs::read_to_string(mpa).unwrap();
    assert!(mpa_text.contains("d__Bacteria|s__Species_alpha"));

    let krona = directory.path().join("out.krona");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        "--output",
        krona.to_str().unwrap(),
        "--format",
        "krona",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let krona_text = fs::read_to_string(krona).unwrap();
    assert!(krona_text.contains("400\tk__Bacteria\ts__Species_alpha"));
}

#[test]
fn filter_bracken_and_alpha_diversity() {
    let directory = tempdir().unwrap();
    let filtered = directory.path().join("filtered.tsv");
    let output = run(&[
        "filter-bracken",
        "--input",
        fixture("bracken_sample.tsv").to_str().unwrap(),
        "--output",
        filtered.to_str().unwrap(),
        "--exclude",
        "9606",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let text = fs::read_to_string(filtered).unwrap();
    assert!(!text.contains("9606"));
    assert!(text.contains("0.4444444444") || text.contains("0.5555555556"));

    let alpha = run(&[
        "alpha-diversity",
        "--input",
        fixture("bracken_sample.tsv").to_str().unwrap(),
        "--type",
        "shannon",
    ]);
    assert!(alpha.status.success(), "{:?}", alpha.stderr);
    let stdout = String::from_utf8(alpha.stdout).unwrap();
    let value: f64 = stdout
        .lines()
        .rev()
        .find_map(|line| line.trim().parse().ok())
        .unwrap_or_else(|| panic!("alpha stdout was not numeric: {stdout:?}"));
    assert!(value > 0.0);
}

#[test]
fn beta_diversity_bracken_matrix() {
    let directory = tempdir().unwrap();
    let sample_b = directory.path().join("sample_b.tsv");
    fs::write(
        &sample_b,
        "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\nSpecies alpha\t3\tS\t500\t0\t500\t0.5\nSpecies beta\t4\tS\t500\t0\t500\t0.5\n",
    )
    .unwrap();
    let output_file = directory.path().join("beta.tsv");
    let output = run(&[
        "beta-diversity",
        "--input",
        fixture("bracken_sample.tsv").to_str().unwrap(),
        sample_b.to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
        "--type",
        "bracken",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let matrix = fs::read_to_string(output_file).unwrap();
    assert!(matrix.contains("bracken_sample"));
    assert!(matrix.lines().count() >= 3);
}

#[test]
fn beta_diversity_gives_repeated_file_names_their_own_labels() {
    let directory = tempdir().unwrap();
    let mut inputs = Vec::new();
    for sub in ["x", "y"] {
        let path = directory.path().join(sub);
        fs::create_dir(&path).unwrap();
        let file = path.join("same.tsv");
        fs::copy(fixture("bracken_sample.tsv"), &file).unwrap();
        inputs.push(file);
    }
    let output = run(&[
        "beta-diversity",
        "--input",
        inputs[0].to_str().unwrap(),
        inputs[1].to_str().unwrap(),
        "--output",
        "-",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let matrix = String::from_utf8(output.stdout).unwrap();
    let mut lines = matrix.lines();
    assert_eq!(lines.next(), Some("sample\tsame\tsame_2"));
    assert!(lines.next().unwrap().starts_with("same\t"));
    assert!(lines.next().unwrap().starts_with("same_2\t"));
}

/// Three reports named `a/r`, `b/r` and `c/r_2`: the second repeats a stem and
/// its suffixed name is the third's, which must still get its own label.
fn colliding_reports(directory: &Path) -> Vec<PathBuf> {
    let sources = [
        fixture("report_a.txt"),
        fixture("report_b.txt"),
        fixture("kraken2/report.kreport"),
    ];
    let names = ["a/r.kreport", "b/r.kreport", "c/r_2.kreport"];
    sources
        .iter()
        .zip(names)
        .map(|(source, name)| {
            let path = directory.join(name);
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::copy(source, &path).unwrap();
            path
        })
        .collect()
}

fn matrix_column(matrix: &str, sample: &str) -> Vec<(String, String)> {
    let mut lines = matrix.lines();
    let column = lines
        .next()
        .unwrap()
        .split('\t')
        .position(|name| name == sample)
        .unwrap_or_else(|| panic!("no column {sample} in {matrix}"));
    let mut cells: Vec<_> = lines
        .map(|line| {
            let fields: Vec<_> = line.split('\t').collect();
            (fields[0].to_string(), fields[column].to_string())
        })
        .filter(|(_, value)| value.parse::<f64>().unwrap() != 0.0)
        .collect();
    cells.sort();
    cells
}

#[test]
fn abundance_matrix_keeps_samples_whose_suffixed_names_collide() {
    let directory = tempdir().unwrap();
    let reports = colliding_reports(directory.path());
    let paths: Vec<&str> = reports.iter().map(|path| path.to_str().unwrap()).collect();
    let matrix_of = |inputs: &[&str]| -> String {
        let mut arguments = vec!["abundance-matrix"];
        arguments.extend(inputs);
        arguments.extend(["-o", "-"]);
        let output = run(&arguments);
        assert!(output.status.success(), "{:?}", output.stderr);
        String::from_utf8(output.stdout).unwrap()
    };

    let combined = matrix_of(&paths);
    assert_eq!(combined.lines().next(), Some("Taxon\tr\tr_2\tr_2_3"));
    // Each column holds what the report gives when run alone.
    for (path, sample) in paths.iter().zip(["r", "r_2", "r_2_3"]) {
        assert_eq!(
            matrix_column(&combined, sample),
            matrix_column(&matrix_of(&[path]), &path_stem(path)),
            "{sample}"
        );
    }

    let long_of = |inputs: &[&str]| -> String {
        let mut arguments = vec!["abundance-matrix"];
        arguments.extend(inputs);
        arguments.extend(["--format", "long", "-o", "-"]);
        let output = run(&arguments);
        assert!(output.status.success(), "{:?}", output.stderr);
        String::from_utf8(output.stdout).unwrap()
    };
    let rows_of = |long: &str, sample: &str| {
        long.lines()
            .skip(1)
            .filter(|line| line.split('\t').next() == Some(sample))
            .count()
    };
    let combined = long_of(&paths);
    for (path, sample) in paths.iter().zip(["r", "r_2", "r_2_3"]) {
        let alone = long_of(&[path]);
        assert!(rows_of(&alone, &path_stem(path)) > 0);
        assert_eq!(
            rows_of(&combined, sample),
            rows_of(&alone, &path_stem(path)),
            "{sample}"
        );
    }
    assert_eq!(
        combined.lines().count() - 1,
        paths
            .iter()
            .map(|path| long_of(&[path]).lines().count() - 1)
            .sum::<usize>()
    );
}

fn path_stem(path: &str) -> String {
    Path::new(path)
        .file_stem()
        .unwrap()
        .to_str()
        .unwrap()
        .to_string()
}

#[test]
fn beta_diversity_and_cami_name_samples_like_abundance_matrix() {
    let directory = tempdir().unwrap();
    let mut brackens = Vec::new();
    for name in ["a/r.bracken", "b/r.bracken", "c/r_2.bracken"] {
        let path = directory.path().join(name);
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::copy(fixture("bracken_sample.tsv"), &path).unwrap();
        brackens.push(path);
    }
    let output = run(&[
        "beta-diversity",
        "-i",
        brackens[0].to_str().unwrap(),
        brackens[1].to_str().unwrap(),
        brackens[2].to_str().unwrap(),
        "-o",
        "-",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let matrix = String::from_utf8(output.stdout).unwrap();
    assert_eq!(matrix.lines().next(), Some("sample\tr\tr_2\tr_2_3"));

    let reports = colliding_reports(directory.path());
    let output = run(&[
        "abundance-matrix",
        reports[0].to_str().unwrap(),
        reports[1].to_str().unwrap(),
        reports[2].to_str().unwrap(),
        "--format",
        "cami",
        "-o",
        "-",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let profile = String::from_utf8(output.stdout).unwrap();
    let ids: Vec<_> = profile
        .lines()
        .filter_map(|line| line.strip_prefix("@SampleID:"))
        .collect();
    assert_eq!(ids, ["r", "r_2", "r_2_3"]);
}

#[test]
fn stdin_samples_are_named_by_position_everywhere() {
    let report = fs::read(fixture("kraken2/report.kreport")).unwrap();
    let bracken = fs::read(fixture("bracken_sample.tsv")).unwrap();
    let other = fixture("bracken_sample.tsv");

    let output = run_with_stdin(
        &[
            "beta-diversity",
            "-i",
            other.to_str().unwrap(),
            "-",
            "-o",
            "-",
        ],
        &bracken,
    );
    assert!(output.status.success(), "{:?}", output.stderr);
    let matrix = String::from_utf8(output.stdout).unwrap();
    assert_eq!(
        matrix.lines().next(),
        Some("sample\tbracken_sample\tsample_2")
    );

    let output = run_with_stdin(
        &["abundance-matrix", "-", "-o", "-", "--include-unclassified"],
        &report,
    );
    assert!(output.status.success(), "{:?}", output.stderr);
    let matrix = String::from_utf8(output.stdout).unwrap();
    assert_eq!(matrix.lines().next(), Some("Taxon\tsample_1"));
}

#[test]
fn make_kreport_from_log_and_taxonomy() {
    let directory = tempdir().unwrap();
    let output_file = directory.path().join("made.kreport");
    let output = run(&[
        "make-kreport",
        "--log",
        fixture("kraken.log").to_str().unwrap(),
        "--taxonomy",
        fixture("taxonomy_mini.txt").to_str().unwrap(),
        "--output",
        output_file.to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let report = fs::read_to_string(output_file).unwrap();
    assert!(report.contains("unclassified"));
    assert!(report.contains("Species alpha"));
    assert!(report.contains("\t3\t"));
}

fn write_file(directory: &Path, name: &str, contents: &str) -> PathBuf {
    let path = directory.join(name);
    fs::write(&path, contents).unwrap();
    path
}

fn headers(path: &Path) -> Vec<String> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|line| line.starts_with('@'))
        .map(str::to_string)
        .collect()
}

#[test]
fn extract_matches_kraken_ids_regardless_of_suffix_or_description() {
    let directory = tempdir().unwrap();
    // Kraken2 strips `/1` for pairs and keeps everything up to whitespace.
    let log = write_file(
        directory.path(),
        "k.log",
        "C\tr1\t3\t4\t3:4\nC\tm64011/123/ccs\t3\t4\t3:4\nC\tr3\t9\t4\t9:4\n",
    );
    let reads = write_file(
        directory.path(),
        "r.fastq",
        "@r1/1 extra description\nACGT\n+\n!!!!\n@m64011/123/ccs\nACGT\n+\n!!!!\n@r3\tdesc\nACGT\n+\n!!!!\n",
    );
    let out = directory.path().join("out.fastq");
    let output = run(&[
        "extract",
        reads.to_str().unwrap(),
        log.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--taxids",
        "3",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(
        headers(&out),
        vec!["@r1/1 extra description", "@m64011/123/ccs"]
    );
}

#[test]
fn extract_max_keeps_first_records_in_input_order() {
    let directory = tempdir().unwrap();
    let log = write_file(
        directory.path(),
        "k.log",
        "C\ta\t3\t1\t3:1\nC\tb\t3\t1\t3:1\nC\tc\t9\t1\t9:1\nC\td\t9\t1\t9:1\nC\te\t3\t1\t3:1\n",
    );
    let reads = write_file(
        directory.path(),
        "r.fastq",
        "@a\nA\n+\n!\n@b\nA\n+\n!\n@c\nA\n+\n!\n@d\nA\n+\n!\n@e\nA\n+\n!\n",
    );

    let included = directory.path().join("included.fastq");
    let output = run(&[
        "extract",
        reads.to_str().unwrap(),
        log.to_str().unwrap(),
        "--output",
        included.to_str().unwrap(),
        "--taxids",
        "3",
        "--max",
        "2",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(headers(&included), vec!["@a", "@b"]);

    let excluded = directory.path().join("excluded.fastq");
    let output = run(&[
        "extract",
        reads.to_str().unwrap(),
        log.to_str().unwrap(),
        "--output",
        excluded.to_str().unwrap(),
        "--taxids",
        "3",
        "--exclude",
        "--max",
        "1",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(headers(&excluded), vec!["@c"]);
}

#[test]
fn extract_accepts_logs_written_with_use_names() {
    let directory = tempdir().unwrap();
    let log = write_file(
        directory.path(),
        "named.log",
        "C\tread1\tSpecies alpha (taxid 3)\t4\t3:4\nC\tread2\tSpecies beta (taxid 4)\t4\t4:4\nU\tread3\tunclassified (taxid 0)\t4\t0:4\n",
    );
    let out = directory.path().join("out.fastq");
    let output = run(&[
        "extract",
        fixture("reads.fastq").to_str().unwrap(),
        log.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--taxids",
        "3",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(headers(&out), vec!["@read1 description"]);
}

#[test]
fn extract_rejects_out_of_sync_pairs() {
    let directory = tempdir().unwrap();
    let r1 = write_file(
        directory.path(),
        "r1.fastq",
        "@read1/1\nA\n+\n!\n@read2/1\nA\n+\n!\n",
    );
    let r2 = write_file(
        directory.path(),
        "r2.fastq",
        "@read1/2\nA\n+\n!\n@read3/2\nA\n+\n!\n",
    );
    let output = run(&[
        "extract",
        r1.to_str().unwrap(),
        fixture("kraken.log").to_str().unwrap(),
        "--sequence2",
        r2.to_str().unwrap(),
        "--output",
        directory.path().join("o1.fastq").to_str().unwrap(),
        "--output2",
        directory.path().join("o2.fastq").to_str().unwrap(),
        "--taxids",
        "3",
    ]);
    assert!(!output.status.success());
    assert!(String::from_utf8(output.stderr)
        .unwrap()
        .contains("out of sync"));
}

#[test]
fn extract_stats_report_written_records() {
    let directory = tempdir().unwrap();
    let stats_file = directory.path().join("stats.csv");
    let output = run(&[
        "extract",
        fixture("reads.fastq").to_str().unwrap(),
        fixture("kraken.log").to_str().unwrap(),
        "--output",
        directory.path().join("out.fastq").to_str().unwrap(),
        "--taxids",
        "3",
        "--exclude",
        "--stats-output",
        stats_file.to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let stats = fs::read_to_string(stats_file).unwrap();
    assert!(stats.contains("# Total sequences read: 3"), "{stats}");
    assert!(
        stats.contains("# Total sequences written: 2 (66.67%)"),
        "{stats}"
    );
    assert!(
        stats.contains("# Reads matching taxids in Kraken output: 1"),
        "{stats}"
    );
    assert!(stats.contains("\n3,1,100.0000,33.3333,true"), "{stats}");
}

#[test]
fn analyze_reads_reports_with_minimizer_columns() {
    let directory = tempdir().unwrap();
    let report = write_file(
        directory.path(),
        "minimizer.kreport",
        "10.00\t100\t100\t0\t0\tU\t0\tunclassified\n90.00\t900\t0\t50\t40\tR\t1\troot\n40.00\t400\t400\t30\t20\tS\t3\t  Species alpha\n",
    );
    let output = run(&["analyze", report.to_str().unwrap(), "--tax-id", "3"]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("Species alpha"), "{stdout}");
    assert!(!stdout.contains("not found"), "{stdout}");
}

#[test]
fn analyze_tax_id_prints_each_descendant_once() {
    let directory = tempdir().unwrap();
    let report = write_file(
        directory.path(),
        "deep.kreport",
        "100.00\t10\t0\tR\t1\troot\n100.00\t10\t0\tD\t2\t  Bacteria\n100.00\t10\t0\tP\t3\t    Phylum\n100.00\t10\t0\tC\t4\t      Class\n100.00\t10\t10\tS\t5\t        Species\n",
    );
    let output = run(&["analyze", report.to_str().unwrap(), "--tax-id", "2"]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let stdout = String::from_utf8(output.stdout).unwrap();
    for name in ["1: root", "3: Phylum", "4: Class", "5: Species"] {
        assert_eq!(stdout.matches(name).count(), 1, "{name}\n{stdout}");
    }
    assert!(
        stdout.contains("│   │           └── 5: Species (C10) (D10)"),
        "{stdout}"
    );
}

#[test]
fn analyze_reads_gzip_reports() {
    let directory = tempdir().unwrap();
    let path = directory.path().join("report.kreport.gz");
    let mut encoder = GzEncoder::new(fs::File::create(&path).unwrap(), Compression::fast());
    encoder
        .write_all(b"10.00\t1\t1\tU\t0\tunclassified\n90.00\t9\t0\tR\t1\troot\n90.00\t9\t9\tS\t3\t  Species alpha\n")
        .unwrap();
    encoder.finish().unwrap();
    let output = run(&["analyze", path.to_str().unwrap(), "--tax-id", "3"]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(stdout.contains("Name: Species alpha"), "{stdout}");
}

#[test]
fn mpa_header_is_optional_for_single_reports() {
    let directory = tempdir().unwrap();
    let plain = directory.path().join("plain.mpa");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        "--output",
        plain.to_str().unwrap(),
        "--format",
        "mpa",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(!fs::read_to_string(&plain).unwrap().starts_with('#'));

    let with_header = directory.path().join("header.mpa");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        "--output",
        with_header.to_str().unwrap(),
        "--format",
        "mpa",
        "--display-header",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(fs::read_to_string(&with_header)
        .unwrap()
        .starts_with("#Classification\treport_a.txt\n"));

    let merged = directory.path().join("merged.mpa");
    let output = run(&[
        "abundance-matrix",
        fixture("report_a.txt").to_str().unwrap(),
        fixture("report_b.txt").to_str().unwrap(),
        "--output",
        merged.to_str().unwrap(),
        "--format",
        "mpa",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(fs::read_to_string(&merged)
        .unwrap()
        .starts_with("#Classification\treport_a.txt\treport_b.txt\n"));
}

#[test]
fn krona_never_moves_reads_to_unrelated_taxa() {
    let directory = tempdir().unwrap();
    let report = write_file(
        directory.path(),
        "intermediate.kreport",
        "100.00\t100\t0\tR\t1\troot\n100.00\t100\t0\tD\t2\t  Bacteria\n50.00\t50\t0\tP\t10\t    PhylumA\n50.00\t50\t50\tP1\t11\t      SubphylumA\n50.00\t50\t0\tP\t20\t    PhylumB\n50.00\t50\t50\tS\t21\t      SpeciesB\n",
    );
    let krona = directory.path().join("out.krona");
    let output = run(&[
        "abundance-matrix",
        report.to_str().unwrap(),
        "--output",
        krona.to_str().unwrap(),
        "--format",
        "krona",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(
        fs::read_to_string(krona).unwrap(),
        "0\tk__Bacteria\n50\tk__Bacteria\tp__PhylumA\n0\tk__Bacteria\tp__PhylumB\n50\tk__Bacteria\tp__PhylumB\ts__SpeciesB\n"
    );
}

#[test]
fn make_kreport_keeps_unknown_taxids_and_skips_empty_taxa() {
    let directory = tempdir().unwrap();
    let taxonomy = write_file(
        directory.path(),
        "taxonomy.txt",
        "1\t|\t1\t|\tR\t|\t0\t|\troot\n2\t|\t1\t|\tD\t|\t1\t|\tBacteria\n3\t|\t2\t|\tS\t|\t2\t|\tSp alpha\n4\t|\t2\t|\tS\t|\t2\t|\tSp zero\n5\t|\t2\t|\tS\t|\t2\t|\tSp beta\n",
    );
    let log = write_file(
        directory.path(),
        "k.log",
        "C\tr1\t3\t4\t3:4\nC\tr2\t999\t4\t999:4\nU\tr3\t0\t4\t0:4\nC\tr4\t5\t4\t5:4\nC\tr5\t5\t4\t5:4\n",
    );
    let out = directory.path().join("made.kreport");
    let output = run(&[
        "make-kreport",
        "--log",
        log.to_str().unwrap(),
        "--taxonomy",
        taxonomy.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert!(String::from_utf8(output.stderr).unwrap().contains("999"));
    assert_eq!(
        fs::read_to_string(out).unwrap(),
        concat!(
            " 20.00\t1\t1\tU\t0\tunclassified\n",
            " 80.00\t4\t0\tR\t1\troot\n",
            " 60.00\t3\t0\tD\t2\t  Bacteria\n",
            " 40.00\t2\t2\tS\t5\t    Sp beta\n",
            " 20.00\t1\t1\tS\t3\t    Sp alpha\n",
            " 20.00\t1\t1\t-\t999\t  taxid_999\n",
        )
    );
}

#[test]
fn beta_diversity_kreport_level_uses_direct_reads_of_rank_prefix() {
    // KrakenTools beta_diversity.py compares direct reads of every taxon whose
    // rank starts with the level, so species A (50 direct) and its strain A1
    // (50 direct) are separate categories: BC = 1 - 2*50/200 = 0.5.
    let directory = tempdir().unwrap();
    let with_strain = write_file(
        directory.path(),
        "a.kreport",
        "100.00\t100\t0\tR\t1\troot\n100.00\t100\t50\tS\t3\t  A\n50.00\t50\t50\tS1\t4\t    A1\n",
    );
    let without_strain = write_file(
        directory.path(),
        "b.kreport",
        "100.00\t100\t0\tR\t1\troot\n100.00\t100\t100\tS\t3\t  A\n",
    );
    let out = directory.path().join("beta.tsv");
    let output = run(&[
        "beta-diversity",
        "--input",
        with_strain.to_str().unwrap(),
        without_strain.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--type",
        "kreport",
        "--level",
        "S",
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    assert_eq!(
        fs::read_to_string(out).unwrap(),
        "sample\ta\tb\na\t0.000\t0.500\nb\t0.500\t0.000\n"
    );
}

#[test]
fn alpha_diversity_stdout_is_only_the_value() {
    let output = run(&[
        "alpha-diversity",
        "--input",
        fixture("bracken_sample.tsv").to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{:?}", output.stderr);
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1, "{stdout:?}");
    stdout.trim().parse::<f64>().unwrap();
}

#[test]
fn analyze_exits_quietly_when_stdout_is_closed() {
    use std::io::{BufRead, BufReader};
    use std::process::Stdio;

    // A subtree far larger than a pipe buffer, so writes continue after the
    // reader has gone (`krakenclip analyze ... | head -1`).
    let directory = tempdir().unwrap();
    let mut report = String::from("100.00\t50000\t0\tR\t1\troot\n");
    for taxid in 2..50_002 {
        report.push_str(&format!(
            "0.00\t1\t1\tS\t{taxid}\t  Species number {taxid}\n"
        ));
    }
    let path = write_file(directory.path(), "wide.kreport", &report);

    let mut child = Command::new(env!("CARGO_BIN_EXE_krakenclip"))
        .args(["analyze", path.to_str().unwrap(), "--tax-id", "1"])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdout = BufReader::new(child.stdout.take().unwrap());
    let mut first = String::new();
    stdout.read_line(&mut first).unwrap();
    assert!(first.contains("Taxon Information"), "{first}");
    drop(stdout);

    let output = child.wait_with_output().unwrap();
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{:?}: {stderr}", output.status);
    assert!(stderr.is_empty(), "{stderr}");
}

fn run_with_stdin(arguments: &[&str], input: &[u8]) -> Output {
    use std::process::Stdio;

    let mut child = Command::new(env!("CARGO_BIN_EXE_krakenclip"))
        .args(arguments)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("KrakenClip should execute");
    let mut stdin = child.stdin.take().unwrap();
    let input = input.to_vec();
    // Feed stdin from another thread so a large output cannot deadlock.
    let feeder = std::thread::spawn(move || stdin.write_all(&input));
    let output = child.wait_with_output().unwrap();
    feeder.join().unwrap().unwrap();
    output
}

#[test]
fn make_kreport_reads_gzip_log_from_stdin_and_writes_stdout() {
    let directory = tempdir().unwrap();
    let expected = directory.path().join("expected.kreport");
    let log = fixture("kraken.log");
    let taxonomy = fixture("taxonomy_mini.txt");
    let output = run(&[
        "make-kreport",
        "-k",
        log.to_str().unwrap(),
        "-t",
        taxonomy.to_str().unwrap(),
        "-o",
        expected.to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{output:?}");

    // Compressed stdin is detected from the gzip magic bytes.
    let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
    encoder.write_all(&fs::read(&log).unwrap()).unwrap();
    let gz_log = encoder.finish().unwrap();
    let piped = run_with_stdin(
        &[
            "make-kreport",
            "-k",
            "-",
            "-t",
            taxonomy.to_str().unwrap(),
            "-o",
            "-",
        ],
        &gz_log,
    );
    assert!(piped.status.success(), "{piped:?}");
    assert_eq!(piped.stdout, fs::read(&expected).unwrap());
    // Status messages go to stderr, keeping stdout clean for the report.
    assert!(String::from_utf8_lossy(&piped.stderr).contains("written to -"));
}

#[test]
fn extract_streams_reads_between_stdin_and_stdout() {
    let directory = tempdir().unwrap();
    let expected = directory.path().join("expected.fastq");
    let log = fixture("kraken.log");
    let output = run(&[
        "extract",
        fixture("reads.fastq").to_str().unwrap(),
        log.to_str().unwrap(),
        "--output",
        expected.to_str().unwrap(),
        "--taxids",
        "3",
    ]);
    assert!(output.status.success(), "{output:?}");

    let piped = run_with_stdin(
        &[
            "extract",
            "-",
            log.to_str().unwrap(),
            "--output",
            "-",
            "--taxids",
            "3",
        ],
        &fs::read(fixture("reads.fastq")).unwrap(),
    );
    assert!(piped.status.success(), "{piped:?}");
    assert_eq!(piped.stdout, fs::read(&expected).unwrap());
}

#[test]
fn extract_rejects_two_inputs_from_stdin() {
    let output = run_with_stdin(
        &["extract", "-", "-", "--output", "-", "--taxids", "3"],
        b"",
    );
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("only one input path may be '-'"),
        "{stderr}"
    );
}

#[test]
fn analyze_json_to_stdout_is_pure_json() {
    let report = fixture("report_a.txt");
    let output = run(&["analyze", report.to_str().unwrap(), "--json", "-"]);
    assert!(output.status.success(), "{output:?}");
    let json: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert!(json.is_object() || json.is_array());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("File parsing time"), "{stderr}");
}

#[test]
fn combine_kreports_reads_one_report_from_stdin() {
    let directory = tempdir().unwrap();
    let expected = directory.path().join("combined.txt");
    let a = fixture("report_a.txt");
    let b = fixture("report_b.txt");
    let output = run(&[
        "combine-kreports",
        a.to_str().unwrap(),
        b.to_str().unwrap(),
        "-o",
        expected.to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{output:?}");

    let piped = run_with_stdin(
        &["combine-kreports", "-", b.to_str().unwrap(), "-o", "-"],
        &fs::read(&a).unwrap(),
    );
    assert!(piped.status.success(), "{piped:?}");
    let piped = String::from_utf8(piped.stdout).unwrap();
    let expected = fs::read_to_string(&expected).unwrap();
    // Only the sample label derived from the path may differ.
    assert_eq!(piped.lines().count(), expected.lines().count());
    assert_eq!(piped.lines().last(), expected.lines().last());
}

/// Kraken2 outputs of `tests/kraken2/generate_expected.sh`: the same reads
/// classified at several `--confidence` thresholds.
fn kraken2_fixture(name: &str) -> PathBuf {
    fixture("kraken2").join(name)
}

/// The database's taxonomy, built from its NCBI dump and seqid2taxid.map.
fn kraken2_taxonomy(directory: &Path) -> PathBuf {
    let taxonomy = directory.join("db.ktaxonomy");
    let ncbi = fixture("krakentools").join("ncbi");
    let output = run(&[
        "make-ktaxonomy",
        "--nodes",
        ncbi.join("nodes.dmp").to_str().unwrap(),
        "--names",
        ncbi.join("names.dmp").to_str().unwrap(),
        "--seqid2taxid",
        kraken2_fixture("seqid2taxid.map").to_str().unwrap(),
        "-o",
        taxonomy.to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{output:?}");
    taxonomy
}

fn reclassify(log: &Path, taxonomy: &Path, confidence: &str, extra: &[&str]) -> Vec<u8> {
    let mut arguments = vec![
        "reclassify",
        "-k",
        log.to_str().unwrap(),
        "-t",
        taxonomy.to_str().unwrap(),
        "-c",
        confidence,
        "-o",
        "-",
    ];
    arguments.extend_from_slice(extra);
    let output = run(&arguments);
    assert!(output.status.success(), "{output:?}");
    output.stdout
}

#[test]
fn reclassify_matches_kraken2_at_every_confidence() {
    let directory = tempdir().unwrap();
    let taxonomy = kraken2_taxonomy(directory.path());
    let cases = [
        ("single", &["0.1", "0.35", "0.8"][..]),
        ("paired", &["0.2", "0.5", "1"][..]),
        // --use-names and the default --minimum-hit-groups.
        ("names", &["0.3"][..]),
    ];
    for (mode, thresholds) in cases {
        let base = kraken2_fixture(&format!("{mode}_c0.kraken"));
        for confidence in thresholds {
            let expected =
                fs::read(kraken2_fixture(&format!("{mode}_c{confidence}.kraken"))).unwrap();
            let actual = reclassify(&base, &taxonomy, confidence, &[]);
            assert!(
                actual == expected,
                "{mode} at {confidence} differs from kraken2:\n{}",
                String::from_utf8_lossy(&actual)
            );
        }
    }
    // Thresholds chain: output at 0.2 re-called at 0.5 is Kraken2's 0.5 run.
    let at_02 = kraken2_fixture("paired_c0.2.kraken");
    assert_eq!(
        reclassify(&at_02, &taxonomy, "0.5", &[]),
        fs::read(kraken2_fixture("paired_c0.5.kraken")).unwrap()
    );
}

#[test]
fn reclassify_keeps_read_order_across_batches() {
    // 200 000 reads span two pipelined batches of 131 072 lines.
    let directory = tempdir().unwrap();
    let taxonomy = kraken2_taxonomy(directory.path());
    let repeat = |name: &str| fs::read(kraken2_fixture(name)).unwrap().repeat(1000);
    let log = directory.path().join("big.kraken");
    fs::write(&log, repeat("single_c0.kraken")).unwrap();
    let actual = reclassify(&log, &taxonomy, "0.35", &[]);
    assert!(actual == repeat("single_c0.35.kraken"));
}

#[test]
fn reclassify_writes_report_and_scores() {
    let directory = tempdir().unwrap();
    let taxonomy = kraken2_taxonomy(directory.path());
    let report = directory.path().join("re.kreport");
    let scores = directory.path().join("scores.tsv");
    reclassify(
        &kraken2_fixture("single_c0.kraken"),
        &taxonomy,
        "0.35",
        &[
            "--report",
            report.to_str().unwrap(),
            "--scores",
            scores.to_str().unwrap(),
        ],
    );

    // The report equals make-kreport on Kraken2's own 0.35 output.
    let expected = directory.path().join("expected.kreport");
    let output = run(&[
        "make-kreport",
        "-k",
        kraken2_fixture("single_c0.35.kraken").to_str().unwrap(),
        "-t",
        taxonomy.to_str().unwrap(),
        "-o",
        expected.to_str().unwrap(),
    ]);
    assert!(output.status.success(), "{output:?}");
    assert_eq!(fs::read(&report).unwrap(), fs::read(&expected).unwrap());

    // One row per read; every new call keeps at least 35% of the k-mers.
    let scores = fs::read_to_string(&scores).unwrap();
    let mut lines = scores.lines();
    assert_eq!(
        lines.next(),
        Some("read_id\toriginal_taxid\toriginal_confidence\ttaxid\tconfidence")
    );
    let rows: Vec<Vec<&str>> = lines.map(|line| line.split('\t').collect()).collect();
    assert_eq!(rows.len(), 200);
    for row in &rows {
        let confidence: f64 = row[4].parse().unwrap();
        assert!(row[3] == "0" || confidence >= 0.35, "{row:?}");
        assert!(
            row[1] == "0" || row[2].parse::<f64>().unwrap() > 0.0,
            "{row:?}"
        );
    }
    assert!(rows.iter().any(|row| row[1] != row[3]), "no call changed");
}

#[test]
fn reclassify_rejects_out_of_range_confidence() {
    let directory = tempdir().unwrap();
    let taxonomy = kraken2_taxonomy(directory.path());
    let output = run(&[
        "reclassify",
        "-k",
        kraken2_fixture("single_c0.kraken").to_str().unwrap(),
        "-t",
        taxonomy.to_str().unwrap(),
        "-c",
        "1.5",
        "-o",
        "-",
    ]);
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("between 0 and 1"));
}

fn filter_kreport(report: &Path, flags: &[&str]) -> Output {
    let mut arguments = vec!["filter-kreport", report.to_str().unwrap(), "-o", "-"];
    arguments.extend_from_slice(flags);
    run(&arguments)
}

/// (taxid, direct reads) of each row of a Kraken2 report.
fn direct_reads(report: &str) -> Vec<(String, u64)> {
    report
        .lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (
                fields[fields.len() - 2].to_string(),
                fields[2].parse().unwrap(),
            )
        })
        .collect()
}

#[test]
fn filter_kreport_drops_taxa_without_minimizer_evidence() {
    let report = kraken2_fixture("report_minimizers.kreport");
    let original = fs::read_to_string(&report).unwrap();

    // E. coli K-12 (taxid 83333) has 690 distinct minimizers.
    let output = filter_kreport(&report, &["--min-distinct-minimizers", "700"]);
    assert!(output.status.success(), "{output:?}");
    let filtered = String::from_utf8(output.stdout).unwrap();
    let before = direct_reads(&original);
    let after = direct_reads(&filtered);
    assert_eq!(after.len(), before.len() - 1);
    assert!(!after.iter().any(|(taxid, _)| taxid == "83333"));
    // Its 43 direct reads move to E. coli; the total is unchanged.
    let direct =
        |rows: &[(String, u64)], taxid: &str| rows.iter().find(|(id, _)| id == taxid).unwrap().1;
    assert_eq!(direct(&after, "562"), direct(&before, "562") + 43);
    let total = |rows: &[(String, u64)]| rows.iter().map(|(_, reads)| reads).sum::<u64>();
    assert_eq!(total(&after), total(&before));
    // Every other line is copied byte for byte.
    let changed: Vec<&str> = filtered
        .lines()
        .filter(|line| !original.lines().any(|kept| kept == *line))
        .collect();
    assert_eq!(changed.len(), 1, "{changed:?}");
    assert!(changed[0].ends_with("\t562\t                Escherichia coli"));
}

#[test]
fn filter_kreport_removes_taxa_explained_by_negative_controls() {
    let directory = tempdir().unwrap();
    // 1000 reads; shares: Bacteria 0.9, E. coli 0.5, Staphylococcus 0.4,
    // S. aureus 0.2, S. epidermidis 0.1.
    let sample = write_file(
        directory.path(),
        "sample.kreport",
        " 10.00\t100\t100\tU\t0\tunclassified\n\
         90.00\t900\t0\tR\t1\troot\n\
         90.00\t900\t0\tD\t2\t  Bacteria\n\
         50.00\t500\t0\tG\t561\t    Escherichia\n\
         50.00\t500\t500\tS\t562\t      Escherichia coli\n\
         40.00\t400\t100\tG\t1279\t    Staphylococcus\n\
         20.00\t200\t200\tS\t1280\t      Staphylococcus aureus\n\
         10.00\t100\t100\tS\t1282\t      Staphylococcus epidermidis\n",
    );
    // A blank of 100 reads: Staphylococcus 0.5, S. epidermidis 0.3.
    let blank = write_file(
        directory.path(),
        "blank.kreport",
        " 50.00\t50\t50\tU\t0\tunclassified\n\
         50.00\t50\t0\tR\t1\troot\n\
         50.00\t50\t0\tD\t2\t  Bacteria\n\
         50.00\t50\t20\tG\t1279\t    Staphylococcus\n\
         30.00\t30\t30\tS\t1282\t      Staphylococcus epidermidis\n",
    );
    let control = blank.to_str().unwrap();
    let rows = |flags: &[&str]| {
        let output = filter_kreport(&sample, flags);
        assert!(output.status.success(), "{output:?}");
        direct_reads(&String::from_utf8(output.stdout).unwrap())
    };
    let taxids = |rows: &[(String, u64)]| rows.iter().map(|(id, _)| id.clone()).collect::<Vec<_>>();

    // S. epidermidis (0.1 < 0.3) goes and its reads move to Staphylococcus,
    // which stays for S. aureus although it is below its control share.
    let filtered = rows(&["--control", control]);
    assert_eq!(
        taxids(&filtered),
        ["0", "1", "2", "561", "562", "1279", "1280"]
    );
    assert_eq!(filtered[5], ("1279".to_string(), 200));
    // A lower fold keeps it; a higher one at species level also drops
    // nothing else (S. aureus and E. coli are absent from the blank).
    assert_eq!(
        rows(&["--control", control, "--control-fold", "0.3"]).len(),
        8
    );
    assert_eq!(
        taxids(&rows(&[
            "--control",
            control,
            "--control-fold",
            "10",
            "--ranks",
            "S"
        ])),
        ["0", "1", "2", "561", "562", "1279", "1280"]
    );
    // Controls combine with the other thresholds.
    assert_eq!(
        taxids(&rows(&["--control", control, "--min-reads", "300"])),
        ["0", "1", "2", "561", "562"]
    );
    // --control-fold needs --control.
    assert!(
        !filter_kreport(&sample, &["--min-reads", "1", "--control-fold", "2"])
            .status
            .success()
    );
}

#[test]
fn filter_kreport_limits_ranks_and_checks_minimizers_per_read() {
    let report = kraken2_fixture("report_minimizers.kreport");
    // Phage lambda: 1140 distinct minimizers for 90 reads (12.7 per read).
    let output = filter_kreport(&report, &["--min-distinct-per-read", "13", "--ranks", "S"]);
    assert!(output.status.success(), "{output:?}");
    let filtered = String::from_utf8(output.stdout).unwrap();
    assert!(!filtered.contains("\t10710\t"), "{filtered}");
    assert!(
        filtered.contains("\t90\t90\t2096\t1140\tG\t186765\t"),
        "{filtered}"
    );

    // Without minimizer columns there is nothing to filter on.
    let output = filter_kreport(
        &kraken2_fixture("report.kreport"),
        &["--min-distinct-minimizers", "5"],
    );
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("no minimizer data"));
}

#[test]
fn repairs_rank_codes_of_kraken2_2_1_3_reports() {
    // Kraken2 2.1.3 (Ubuntu 24.04 package) writes `1` for `R1` and an empty
    // code for superkingdoms.
    let report = kraken2_fixture("report.kreport");
    let raw = fs::read_to_string(&report).unwrap();
    assert!(
        raw.contains("\t0\t\t2\t    Bacteria"),
        "fixture lost its broken codes"
    );
    let output = run(&[
        "abundance-matrix",
        report.to_str().unwrap(),
        "--level",
        "D",
        "-o",
        "-",
    ]);
    assert!(output.status.success(), "{output:?}");
    let domains = String::from_utf8(output.stdout).unwrap();
    for name in ["Bacteria", "Archaea", "Eukaryota", "Viruses"] {
        assert!(domains.contains(&format!("\n{name}\t")), "{domains}");
    }
    let output = run(&["analyze", report.to_str().unwrap(), "--tax-id", "131567"]);
    assert!(String::from_utf8_lossy(&output.stdout).contains("Rank Code: R1"));
}

#[test]
fn filter_kreport_uses_unique_kmers_of_krakenuniq_reports() {
    // The fixture's kmers column is 31 per clade read: E. coli K-12 (10
    // reads) has 310 unique k-mers, E. coli (40 reads) 1240.
    let report = fixture("krakentools").join("sample1.krakenuniq");
    let output = filter_kreport(
        &report,
        &["--min-distinct-minimizers", "500", "--ranks", "S"],
    );
    assert!(output.status.success(), "{output:?}");
    let filtered = String::from_utf8(output.stdout).unwrap();
    assert!(filtered.starts_with("# KrakenUniq"), "headers are kept");
    assert!(!filtered.contains("Escherichia coli K-12"), "{filtered}");
    assert!(
        filtered.contains("\t40\t40\t1240\t1.02\t0.0012\t562\tspecies\t"),
        "{filtered}"
    );
}

#[test]
fn diversity_metrics_match_scikit_bio() {
    // Reference values: scikit-bio 0.7.4 on the KrakenTools Bracken
    // fixtures (alpha_diversity with base e; clr(counts + 1) for Aitchison).
    let fixtures = fixture("krakentools");
    let bracken = |name: &str| fixtures.join(name).to_str().unwrap().to_string();
    let alpha = |sample: &str, metric: &str| -> f64 {
        let output = run(&["alpha-diversity", "-i", &bracken(sample), "--type", metric]);
        assert!(output.status.success(), "{output:?}");
        String::from_utf8(output.stdout)
            .unwrap()
            .trim()
            .parse()
            .unwrap()
    };
    for (sample, metric, expected) in [
        ("sample1.bracken", "observed", 5.0),
        ("sample1.bracken", "pielou", 0.9208461759659322),
        ("sample2.bracken", "pielou", 0.745378049869148),
        ("sample2.bracken", "chao1", 6.0),
    ] {
        let value = alpha(sample, metric);
        assert!(
            (value - expected).abs() < 1e-6,
            "{sample} {metric}: {value}"
        );
    }

    let beta = |metric: &str| -> f64 {
        let output = run(&[
            "beta-diversity",
            "-i",
            &bracken("sample1.bracken"),
            &bracken("sample2.bracken"),
            "--metric",
            metric,
            "-o",
            "-",
        ]);
        assert!(output.status.success(), "{output:?}");
        let matrix = String::from_utf8(output.stdout).unwrap();
        matrix
            .lines()
            .nth(1)
            .unwrap()
            .split('\t')
            .nth(2)
            .unwrap()
            .parse()
            .unwrap()
    };
    assert!((beta("aitchison") - 3.3563728784785196).abs() < 1e-6);
    assert!((beta("jaccard") - 0.16666666666666666).abs() < 1e-6);
    // Unknown metrics are rejected.
    let output = run(&[
        "beta-diversity",
        "-i",
        &bracken("sample1.bracken"),
        &bracken("sample2.bracken"),
        "--metric",
        "unknown",
        "-o",
        "-",
    ]);
    assert!(!output.status.success());
}

#[test]
fn abundance_matrix_writes_cami_profiles() {
    // Expected output: a Kraken2 2.1.3 report and a KrakenUniq report; the
    // file loads in OPAL 1.0.14, which scores it against itself with zero
    // L1 and UniFrac error.
    let directory = tempdir().unwrap();
    let output = directory.path().join("profile.cami");
    let result = run(&[
        "abundance-matrix",
        fixture("kraken2/report.kreport").to_str().unwrap(),
        fixture("krakentools/sample1.krakenuniq").to_str().unwrap(),
        "--format",
        "cami",
        "-o",
        output.to_str().unwrap(),
    ]);
    assert!(result.status.success(), "{result:?}");
    assert_eq!(
        fs::read_to_string(&output).unwrap(),
        fs::read_to_string(fixture("cami/report_sample1.cami")).unwrap()
    );

    // Percentages of all reads: each rank sums to at most the classified
    // share; stdin samples are named sample_<n>.
    let report = fs::read(fixture("kraken2/report.kreport")).unwrap();
    let result = run_with_stdin(
        &[
            "abundance-matrix",
            "-",
            "--format",
            "cami",
            "--include-unclassified",
            "--min-abundance",
            "15",
            "-o",
            "-",
        ],
        &report,
    );
    assert!(result.status.success(), "{result:?}");
    let text = String::from_utf8(result.stdout).unwrap();
    assert!(
        text.starts_with("@SampleID:sample_1\n@Version:0.10.0\n"),
        "{text}"
    );
    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|line| !line.is_empty() && !line.starts_with('@'))
        .map(|line| line.split('\t').collect())
        .collect();
    assert!(!rows.is_empty());
    for row in &rows {
        let percentage: f64 = row[4].parse().unwrap();
        assert!((15.0..100.0).contains(&percentage), "{row:?}");
        assert_eq!(row[2].rsplit('|').next(), Some(row[0]));
    }

    let result = run(&[
        "abundance-matrix",
        fixture("kraken2/report.kreport").to_str().unwrap(),
        "--format",
        "cami",
        "--absolute-counts",
        "-o",
        output.to_str().unwrap(),
    ]);
    assert!(!result.status.success());
}

#[test]
fn abundance_matrix_writes_long_tables() {
    let report = fs::read(fixture("kraken2/report.kreport")).unwrap();
    let long = |flags: &[&str]| {
        let mut arguments = vec!["abundance-matrix", "-", "--format", "long", "-o", "-"];
        arguments.extend_from_slice(flags);
        let output = run_with_stdin(&arguments, &report);
        assert!(output.status.success(), "{output:?}");
        String::from_utf8(output.stdout).unwrap()
    };
    let table = long(&[]);
    let mut lines = table.lines();
    assert_eq!(
        lines.next(),
        Some("sample\ttaxid\tparent_taxid\trank\tname\tclade_reads\tdirect_reads\tpercentage")
    );
    let rows: Vec<Vec<&str>> = lines.map(|line| line.split('\t').collect()).collect();
    // Every report row, under the stdin sample name, with its parent.
    let report_rows = String::from_utf8_lossy(&report).lines().count();
    assert_eq!(rows.len(), report_rows);
    assert!(rows
        .iter()
        .all(|row| row.len() == 8 && row[0] == "sample_1"));
    let ecoli = rows.iter().find(|row| row[1] == "562").unwrap();
    assert_eq!(ecoli[2..7], ["561", "S", "Escherichia coli", "115", "72"]);
    let top: f64 = rows
        .iter()
        .filter(|row| row[2].is_empty())
        .map(|row| row[7].parse::<f64>().unwrap())
        .sum();
    assert!((top - 100.0).abs() < 1e-4, "{top}");

    // --level keeps one rank; the matrix still defaults to species.
    let genera = long(&["--level", "G"]);
    assert!(genera
        .lines()
        .skip(1)
        .all(|line| line.split('\t').nth(3) == Some("G")));
    assert_eq!(genera.lines().count(), 6);
    let matrix = run_with_stdin(&["abundance-matrix", "-", "-o", "-"], &report);
    assert!(String::from_utf8(matrix.stdout)
        .unwrap()
        .contains("Escherichia coli"));
}
