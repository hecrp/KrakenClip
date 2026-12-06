//! Parity tests against real KrakenTools outputs.
//!
//! The expected files in `tests/fixtures/krakentools/expected` were produced by
//! running KrakenTools (commit in `expected/KRAKENTOOLS_VERSION`) on the inputs
//! in `tests/fixtures/krakentools`, with `tests/krakentools/generate_expected.sh`.
//! Commands run inside the fixture directory with relative paths, as the
//! generator does, because some outputs record input file names.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use tempfile::{tempdir, TempDir};

fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/krakentools")
}

fn expected(name: &str) -> String {
    fs::read_to_string(fixtures().join("expected").join(name))
        .unwrap_or_else(|error| panic!("missing expected file {name}: {error}"))
}

/// Run KrakenClip inside the fixture directory and return stdout.
fn krakenclip(arguments: &[&str]) -> String {
    let output = Command::new(env!("CARGO_BIN_EXE_krakenclip"))
        .current_dir(fixtures())
        .args(arguments)
        .output()
        .expect("KrakenClip should execute");
    assert!(
        output.status.success(),
        "krakenclip {arguments:?} failed:\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

struct Out {
    _directory: TempDir,
    path: PathBuf,
}

impl Out {
    fn new(name: &str) -> Self {
        let directory = tempdir().unwrap();
        let path = directory.path().join(name);
        Self {
            _directory: directory,
            path,
        }
    }

    fn arg(&self) -> &str {
        self.path.to_str().unwrap()
    }

    fn read(&self) -> String {
        fs::read_to_string(&self.path).unwrap()
    }
}

/// Compare line by line so a failure points at the first differing line.
fn assert_same_text(actual: &str, expected: &str, label: &str) {
    let actual_lines: Vec<&str> = actual.lines().collect();
    let expected_lines: Vec<&str> = expected.lines().collect();
    for (index, (got, want)) in actual_lines.iter().zip(&expected_lines).enumerate() {
        assert_eq!(
            got,
            want,
            "{label}: line {} differs\n--- actual ---\n{actual}\n--- expected ---\n{expected}",
            index + 1
        );
    }
    assert_eq!(
        actual_lines.len(),
        expected_lines.len(),
        "{label}: line count differs\n--- actual ---\n{actual}\n--- expected ---\n{expected}"
    );
    assert_eq!(
        actual.ends_with('\n'),
        expected.ends_with('\n'),
        "{label}: trailing newline differs"
    );
}

fn assert_output_matches(arguments: &[&str], out: &Out, expected_name: &str) {
    krakenclip(arguments);
    assert_same_text(&out.read(), &expected(expected_name), expected_name);
}

// ---------------------------------------------------------------- kreport2mpa

#[test]
fn mpa_matches_kreport2mpa() {
    let cases: &[(&str, &[&str], &str)] = &[
        ("sample1.kreport", &[], "mpa_sample1.txt"),
        (
            "sample1.kreport",
            &["--display-header"],
            "mpa_sample1_header.txt",
        ),
        (
            "sample1.kreport",
            &["--intermediate-ranks"],
            "mpa_sample1_intermediate.txt",
        ),
        (
            "sample1.kreport",
            &["--percentages"],
            "mpa_sample1_percentages.txt",
        ),
        (
            "sample1.kreport",
            &["--keep-spaces"],
            "mpa_sample1_keep_spaces.txt",
        ),
        (
            "sample2_minimizer.kreport",
            &[],
            "mpa_sample2_minimizer.txt",
        ),
    ];
    for (report, flags, expected_name) in cases {
        let out = Out::new("out.mpa");
        let mut arguments = vec![
            "abundance-matrix",
            report,
            "--format",
            "mpa",
            "--output",
            out.arg(),
        ];
        arguments.extend_from_slice(flags);
        assert_output_matches(&arguments, &out, expected_name);
    }
}

#[test]
fn multi_sample_mpa_matches_combine_mpa() {
    for (flags, expected_name) in [
        (&[][..], "mpa_combined.txt"),
        (
            &["--intermediate-ranks"][..],
            "mpa_combined_intermediate.txt",
        ),
    ] {
        let out = Out::new("combined.mpa");
        let mut arguments = vec![
            "abundance-matrix",
            "sample1.kreport",
            "sample2_minimizer.kreport",
            "--format",
            "mpa",
            "--output",
            out.arg(),
        ];
        arguments.extend_from_slice(flags);
        assert_output_matches(&arguments, &out, expected_name);
    }
}

// --------------------------------------------------------------- kreport2krona

#[test]
fn krona_matches_kreport2krona() {
    let cases: &[(&str, &[&str], &str)] = &[
        ("sample1.kreport", &[], "krona_sample1.txt"),
        (
            "sample1.kreport",
            &["--intermediate-ranks"],
            "krona_sample1_intermediate.txt",
        ),
        (
            "sample2_minimizer.kreport",
            &[],
            "krona_sample2_minimizer.txt",
        ),
    ];
    for (report, flags, expected_name) in cases {
        let out = Out::new("out.krona");
        let mut arguments = vec![
            "abundance-matrix",
            report,
            "--format",
            "krona",
            "--output",
            out.arg(),
        ];
        arguments.extend_from_slice(flags);
        assert_output_matches(&arguments, &out, expected_name);
    }
}

// ------------------------------------------------------------ combine_kreports

#[test]
fn combine_kreports_matches_krakentools() {
    let cases: &[(&[&str], &str)] = &[
        (&[], "combine_kreports.txt"),
        (&["--only-combined"], "combine_kreports_only_combined.txt"),
        (&["--no-headers"], "combine_kreports_no_headers.txt"),
        (
            &["--sample-names", "gut,skin"],
            "combine_kreports_names.txt",
        ),
    ];
    for (flags, expected_name) in cases {
        let out = Out::new("combined.kreport");
        let mut arguments = vec![
            "combine-kreports",
            "sample1.kreport",
            "sample2_minimizer.kreport",
            "--output",
            out.arg(),
        ];
        arguments.extend_from_slice(flags);
        assert_output_matches(&arguments, &out, expected_name);
    }
}

// ---------------------------------------------------------------- make_kreport

#[test]
fn make_kreport_matches_krakentools() {
    for sample in ["sample1", "sample2"] {
        let out = Out::new("made.kreport");
        let log = format!("{sample}.kraken");
        assert_output_matches(
            &[
                "make-kreport",
                "--log",
                &log,
                "--taxonomy",
                "taxonomy.k2",
                "--output",
                out.arg(),
            ],
            &out,
            &format!("../{sample}.kreport"),
        );
    }
}

// ------------------------------------------------------------- make_ktaxonomy

fn make_ktaxonomy_args<'a>(nodes: &'a str, out: &'a Out) -> Vec<&'a str> {
    vec![
        "make-ktaxonomy",
        "--nodes",
        nodes,
        "--names",
        "ncbi/names.dmp",
        "--seqid2taxid",
        "ncbi/seqid2taxid.map",
        "--output",
        out.arg(),
    ]
}

#[test]
fn make_ktaxonomy_matches_krakentools() {
    // A taxonomy with `superkingdom`: identical output, with or without
    // domain recoding. The fixture covers condensation, child-before-parent
    // lines, synonyms listed before the scientific name, a missing leaf and a
    // taxon not linked to the root.
    let out = Out::new("taxonomy.k2");
    assert_output_matches(
        &make_ktaxonomy_args("ncbi/nodes.dmp", &out),
        &out,
        "make_ktaxonomy.txt",
    );

    // NCBI 2025 taxonomy (`domain`, `cellular root`, `acellular root`,
    // `realm`): byte-identical to make_ktaxonomy.py with --raw-ranks.
    let out = Out::new("taxonomy_2025.k2");
    let mut arguments = vec!["--raw-ranks"];
    arguments.extend(make_ktaxonomy_args("ncbi/nodes_2025.dmp", &out));
    assert_output_matches(&arguments, &out, "make_ktaxonomy_2025.txt");
}

#[test]
fn make_ktaxonomy_codes_2025_domains_as_kraken2_2_17() {
    // By default `domain` maps to `D` like `superkingdom`, as in Kraken2
    // 2.17, so the output equals the pre-2025 one except for Viruses, which
    // NCBI no longer ranks as a superkingdom (`acellular root`).
    let out = Out::new("taxonomy_2025.k2");
    krakenclip(&make_ktaxonomy_args("ncbi/nodes_2025.dmp", &out));
    let legacy = expected("make_ktaxonomy.txt");
    let recoded = out.read();
    let differing: Vec<(&str, &str)> = legacy
        .lines()
        .zip(recoded.lines())
        .filter(|(old, new)| old != new)
        .collect();
    assert_eq!(legacy.lines().count(), recoded.lines().count());
    assert_eq!(
        differing,
        [
            (
                "10239\t|\t1\t|\tD\t|\t1\t|\tViruses",
                "10239\t|\t1\t|\tR1\t|\t1\t|\tViruses"
            ),
            (
                "2731341\t|\t10239\t|\tD1\t|\t2\t|\tDuplodnaviria",
                "2731341\t|\t10239\t|\tR2\t|\t2\t|\tDuplodnaviria"
            ),
        ]
    );
}

#[test]
fn reports_from_2025_taxonomy_get_their_domains_back() {
    // make_kreport.py with a make_ktaxonomy.py taxonomy built from the 2025
    // NCBI dump codes Bacteria as `R2`, and kreport2mpa.py then drops the
    // `d__` level. Read with domain recoding, the same report gives the MPA
    // KrakenTools writes for the pre-2025 taxonomy, minus the Viruses level.
    let out = Out::new("out.mpa");
    krakenclip(&[
        "abundance-matrix",
        "expected/make_kreport_ncbi_2025.kreport",
        "--format",
        "mpa",
        "--output",
        out.arg(),
    ]);
    let without_viruses = |text: &str| {
        text.lines()
            .map(|line| line.replace("d__Viruses|", ""))
            .filter(|line| !line.starts_with("d__Viruses\t"))
            .collect::<Vec<_>>()
    };
    let mpa = out.read();
    assert!(mpa.contains("d__Bacteria\t100\n"), "{mpa}");
    assert_eq!(
        without_viruses(&mpa),
        without_viruses(&expected("mpa_ncbi.txt"))
    );

    // --raw-ranks keeps make_kreport.py's codes untouched.
    let out = Out::new("made.kreport");
    assert_output_matches(
        &[
            "--raw-ranks",
            "make-kreport",
            "--log",
            "sample1.kraken",
            "--taxonomy",
            "expected/make_ktaxonomy_2025.txt",
            "--output",
            out.arg(),
        ],
        &out,
        "make_kreport_ncbi_2025.kreport",
    );
}

// ------------------------------------------------------------------ KrakenUniq

/// Lineage export of `sample1.krakenuniq`, the NCBI-taxonomy report in
/// KrakenUniq's layout (taxID before a rank name, `#`/`%` header lines).
fn krakenuniq_export(flags: &[&str]) -> String {
    let out = Out::new("out.txt");
    let mut arguments = vec![
        "abundance-matrix",
        "sample1.krakenuniq",
        "--output",
        out.arg(),
    ];
    arguments.extend_from_slice(flags);
    krakenclip(&arguments);
    out.read()
}

#[test]
fn krakenuniq_mpa_matches_kreport2mpa() {
    assert_same_text(
        &krakenuniq_export(&["--format", "mpa"]),
        &expected("mpa_krakenuniq.txt"),
        "mpa_krakenuniq.txt",
    );
}

#[test]
fn krakenuniq_root_and_unclassified_are_read_as_in_kraken2_reports() {
    // KrakenTools maps every KrakenUniq rank name it does not know (including
    // `no rank` on root and unclassified) to `-`. It then lists root as an
    // intermediate rank (`x__root|...`) and loses the unclassified reads in
    // Krona. KrakenClip reads taxid 1 as `R` and taxid 0 as `U`, giving the
    // same output as for the equivalent Kraken2 report.
    let intermediate: Vec<String> = expected("mpa_krakenuniq_intermediate.txt")
        .lines()
        .filter(|line| !line.starts_with("x__root\t"))
        .map(|line| line.replacen("x__root|", "", 1) + "\n")
        .collect();
    assert_same_text(
        &krakenuniq_export(&["--format", "mpa", "--intermediate-ranks"]),
        &intermediate.concat(),
        "mpa_krakenuniq_intermediate.txt without x__root",
    );
    assert_same_text(
        &krakenuniq_export(&["--format", "krona"]),
        &format!("21\tUnclassified\n{}", expected("krona_krakenuniq.txt")),
        "krona_krakenuniq.txt with the unclassified line",
    );
}

#[test]
fn krakenuniq_reports_combine_with_kraken2_reports() {
    // combine_kreports.py fails on KrakenUniq reports with an unclassified
    // line; KrakenClip combines them with the codes of a Kraken2 report.
    let out = Out::new("combined.txt");
    krakenclip(&[
        "combine-kreports",
        "sample1.krakenuniq",
        "sample2.kreport",
        "--output",
        out.arg(),
    ]);
    let combined = out.read();
    for row in [
        "21\t21\t40\t40\tU\t0\tunclassified",
        "129\t3\t100\t5\tR\t1\troot",
        "100\t4\t44\t6\tD\t2\t    Bacteria",
    ] {
        assert!(combined.contains(row), "missing {row:?} in\n{combined}");
    }
}

// --------------------------------------------------------------- filter_bracken

#[test]
fn filter_bracken_matches_krakentools() {
    let out = Out::new("include.bracken");
    assert_output_matches(
        &[
            "filter-bracken",
            "--input",
            "sample1.bracken",
            "--output",
            out.arg(),
            "--include",
            "562,1280",
        ],
        &out,
        "filter_bracken_include.txt",
    );

    let out = Out::new("exclude.bracken");
    assert_output_matches(
        &[
            "filter-bracken",
            "--input",
            "sample2.bracken",
            "--output",
            out.arg(),
            "--exclude",
            "9606",
        ],
        &out,
        "filter_bracken_exclude.txt",
    );
}

// ------------------------------------------------------------- alpha_diversity

/// alpha_diversity.py prints `Label: value` (Fisher prints a loading line first).
fn krakentools_alpha(name: &str) -> f64 {
    let text = expected(name);
    let line = text.lines().last().unwrap();
    line.rsplit(": ")
        .next()
        .unwrap()
        .trim()
        .parse()
        .unwrap_or_else(|_| panic!("unparseable alpha output in {name}: {line:?}"))
}

#[test]
fn alpha_diversity_matches_krakentools() {
    for sample in ["sample1", "sample2"] {
        for metric in ["Sh", "BP", "Si", "ISi", "F"] {
            let input = format!("{sample}.bracken");
            let stdout = krakenclip(&["alpha-diversity", "--input", &input, "--type", metric]);
            let actual: f64 = stdout.trim().parse().unwrap();
            let want = krakentools_alpha(&format!("alpha_{sample}_{metric}.txt"));
            assert!(
                (actual - want).abs() <= 1e-6 * want.abs().max(1.0),
                "{sample} {metric}: krakenclip {actual} vs KrakenTools {want}"
            );
        }
    }
}

// -------------------------------------------------------------- beta_diversity

/// Upper triangle (including the diagonal) of a beta_diversity.py matrix.
fn krakentools_beta(name: &str) -> Vec<Vec<String>> {
    expected(name)
        .lines()
        .filter(|line| !line.starts_with('#') && !line.starts_with('x'))
        .enumerate()
        .map(|(row, line)| line.split('\t').skip(1 + row).map(str::to_string).collect())
        .collect()
}

/// Upper triangle (including the diagonal) of a KrakenClip beta matrix.
fn krakenclip_beta(text: &str) -> Vec<Vec<String>> {
    text.lines()
        .skip(1)
        .enumerate()
        .map(|(row, line)| line.split('\t').skip(1 + row).map(str::to_string).collect())
        .collect()
}

#[test]
fn beta_diversity_matches_krakentools() {
    let out = Out::new("beta.tsv");
    krakenclip(&[
        "beta-diversity",
        "--input",
        "sample1.bracken",
        "sample2.bracken",
        "--type",
        "bracken",
        "--output",
        out.arg(),
    ]);
    assert_eq!(
        krakenclip_beta(&out.read()),
        krakentools_beta("beta_bracken.txt"),
        "bracken"
    );

    for level in ["all", "S", "G", "F"] {
        let out = Out::new("beta.tsv");
        krakenclip(&[
            "beta-diversity",
            "--input",
            "sample1.kreport",
            "sample2.kreport",
            "--type",
            "kreport",
            "--level",
            level,
            "--output",
            out.arg(),
        ]);
        assert_eq!(
            krakenclip_beta(&out.read()),
            krakentools_beta(&format!("beta_kreport_{level}.txt")),
            "kreport level {level}"
        );
    }
}

// ---------------------------------------------------------- extract_kraken_reads

#[test]
fn extract_matches_krakentools() {
    let cases: &[(&str, &[&str], &str)] = &[
        (
            "sample1.fastq",
            &[
                "--taxids",
                "561",
                "--include-children",
                "--report",
                "sample1.kreport",
            ],
            "extract_children.fastq",
        ),
        (
            "sample1.fastq",
            &[
                "--taxids",
                "562",
                "--include-parents",
                "--report",
                "sample1.kreport",
            ],
            "extract_parents.fastq",
        ),
        (
            "sample1.fastq",
            &["--taxids", "9606,0", "--exclude"],
            "extract_exclude.fastq",
        ),
        (
            "sample1.fastq",
            &[
                "--taxids",
                "2",
                "--include-children",
                "--report",
                "sample1.kreport",
                "--max",
                "7",
            ],
            "extract_max.fastq",
        ),
        (
            "sample1.fasta",
            &["--taxids", "9606,10710"],
            "extract_fasta.fasta",
        ),
    ];
    for (reads, flags, expected_name) in cases {
        let out = Out::new("out.seq");
        let mut arguments = vec!["extract", reads, "sample1.kraken", "--output", out.arg()];
        arguments.extend_from_slice(flags);
        assert_output_matches(&arguments, &out, expected_name);
    }
}

#[test]
fn paired_extract_matches_krakentools() {
    let out1 = Out::new("out_R1.fastq");
    let out2 = Out::new("out_R2.fastq");
    krakenclip(&[
        "extract",
        "sample1_R1.fastq",
        "sample1.kraken",
        "--sequence2",
        "sample1_R2.fastq",
        "--output",
        out1.arg(),
        "--output2",
        out2.arg(),
        "--taxids",
        "1280,28901",
    ]);
    assert_same_text(
        &out1.read(),
        &expected("extract_paired_R1.fastq"),
        "paired R1",
    );
    assert_same_text(
        &out2.read(),
        &expected("extract_paired_R2.fastq"),
        "paired R2",
    );
}
