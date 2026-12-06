#!/usr/bin/env bash
# Regenerate the KrakenTools reference outputs used by tests/krakentools_parity.rs.
#
# Usage:
#   KRAKENTOOLS_DIR=/path/to/KrakenTools PYTHON=python3 tests/krakentools/generate_expected.sh
#
# Needs a KrakenTools checkout and a Python with biopython, numpy and scipy.
# Every command runs inside tests/fixtures/krakentools with relative paths,
# because some outputs (combine_kreports headers) record the input paths.
set -euo pipefail

: "${KRAKENTOOLS_DIR:?set KRAKENTOOLS_DIR to a KrakenTools checkout}"
PYTHON="${PYTHON:-python3}"
KT="$(cd "$KRAKENTOOLS_DIR" && pwd)"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
cd "$ROOT/tests/fixtures/krakentools"
mkdir -p expected

kt() {
    local script="$1"
    shift
    "$PYTHON" "$KT/$script" "$@" >/dev/null
}

# Reports. make_kreport.py output doubles as the kreport input of the other
# tools; sample2 is also converted to the 8-column --report-minimizer-data layout.
kt make_kreport.py -k sample1.kraken -t taxonomy.k2 -o sample1.kreport
kt make_kreport.py -k sample2.kraken -t taxonomy.k2 -o sample2.kreport
awk 'BEGIN { FS = OFS = "\t" } { print $1, $2, $3, $2 * 3, $2 * 2, $4, $5, $6 }' \
    sample2.kreport > sample2_minimizer.kreport

# make_ktaxonomy.py on a pre-2025 (superkingdom) and a 2025 (domain) NCBI
# taxonomy, and make_kreport.py/kreport2mpa.py with the resulting taxonomies.
kt make_ktaxonomy.py --nodes ncbi/nodes.dmp --names ncbi/names.dmp \
    --seqid2taxid ncbi/seqid2taxid.map -o expected/make_ktaxonomy.txt
kt make_ktaxonomy.py --nodes ncbi/nodes_2025.dmp --names ncbi/names.dmp \
    --seqid2taxid ncbi/seqid2taxid.map -o expected/make_ktaxonomy_2025.txt
kt make_kreport.py -k sample1.kraken -t expected/make_ktaxonomy.txt -o expected/make_kreport_ncbi.kreport
kt make_kreport.py -k sample1.kraken -t expected/make_ktaxonomy_2025.txt -o expected/make_kreport_ncbi_2025.kreport
kt kreport2mpa.py -r expected/make_kreport_ncbi.kreport -o expected/mpa_ncbi.txt

# The same report in KrakenUniq's 9-column layout (taxID before a rank name),
# with KrakenUniq's comment and column-header lines.
"$PYTHON" - <<'PY'
ranks = {}
for line in open("ncbi/nodes.dmp"):
    fields = line.split("\t|\t")
    ranks[fields[0]] = fields[2]
with open("sample1.krakenuniq", "w") as out:
    out.write("# KrakenUniq v1.0.4 DATE:2026-01-01T00:00:00Z DB:db DB_SIZE:1000 WD:/data\n")
    out.write("# CL:krakenuniq --db db --report-file sample1.krakenuniq sample1.fastq\n\n")
    out.write("%\treads\ttaxReads\tkmers\tdup\tcov\ttaxID\trank\ttaxName\n")
    for line in open("expected/make_kreport_ncbi.kreport"):
        pct, clade, direct, code, taxid, name = line.rstrip("\n").split("\t")
        rank = "no rank" if taxid in ("0", "1") else ranks[taxid]
        cov = "NA" if taxid == "0" else "0.0012"
        out.write(f"{float(pct):.4g}\t{clade}\t{direct}\t{int(clade) * 31}\t1.02\t{cov}\t{taxid}\t{rank}\t{name}\n")
PY
kt kreport2mpa.py -r sample1.krakenuniq -o expected/mpa_krakenuniq.txt
kt kreport2mpa.py -r sample1.krakenuniq -o expected/mpa_krakenuniq_intermediate.txt --intermediate-ranks
kt kreport2krona.py -r sample1.krakenuniq -o expected/krona_krakenuniq.txt

# kreport2mpa.py / combine_mpa.py
kt kreport2mpa.py -r sample1.kreport -o expected/mpa_sample1.txt
kt kreport2mpa.py -r sample1.kreport -o expected/mpa_sample1_header.txt --display-header
kt kreport2mpa.py -r sample1.kreport -o expected/mpa_sample1_intermediate.txt --intermediate-ranks
kt kreport2mpa.py -r sample1.kreport -o expected/mpa_sample1_percentages.txt --percentages
kt kreport2mpa.py -r sample1.kreport -o expected/mpa_sample1_keep_spaces.txt --keep-spaces
kt kreport2mpa.py -r sample2_minimizer.kreport -o expected/mpa_sample2_minimizer.txt
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
for flags in "" "--intermediate-ranks"; do
    suffix="${flags:+_intermediate}"
    kt kreport2mpa.py -r sample1.kreport -o "$tmp/s1.mpa" --display-header $flags
    kt kreport2mpa.py -r sample2_minimizer.kreport -o "$tmp/s2.mpa" --display-header $flags
    kt combine_mpa.py -i "$tmp/s1.mpa" "$tmp/s2.mpa" -o "expected/mpa_combined${suffix}.txt"
done

# kreport2krona.py
kt kreport2krona.py -r sample1.kreport -o expected/krona_sample1.txt
kt kreport2krona.py -r sample1.kreport -o expected/krona_sample1_intermediate.txt --intermediate-ranks
kt kreport2krona.py -r sample2_minimizer.kreport -o expected/krona_sample2_minimizer.txt

# combine_kreports.py
kt combine_kreports.py -r sample1.kreport sample2_minimizer.kreport -o expected/combine_kreports.txt
kt combine_kreports.py -r sample1.kreport sample2_minimizer.kreport -o expected/combine_kreports_only_combined.txt --only-combined
kt combine_kreports.py -r sample1.kreport sample2_minimizer.kreport -o expected/combine_kreports_no_headers.txt --no-headers
kt combine_kreports.py -r sample1.kreport sample2_minimizer.kreport -o expected/combine_kreports_names.txt --sample-names gut skin

# filter_bracken.out.py
kt filter_bracken.out.py -i sample1.bracken -o expected/filter_bracken_include.txt --include 562 1280
kt filter_bracken.out.py -i sample2.bracken -o expected/filter_bracken_exclude.txt --exclude 9606

# alpha_diversity.py (prints the value on stdout)
for metric in Sh BP Si ISi F; do
    for sample in sample1 sample2; do
        "$PYTHON" "$KT/DiversityTools/alpha_diversity.py" -f "$sample.bracken" -a "$metric" \
            > "expected/alpha_${sample}_${metric}.txt"
    done
done

# beta_diversity.py (prints the matrix on stdout)
"$PYTHON" "$KT/DiversityTools/beta_diversity.py" -i sample1.bracken sample2.bracken --type bracken \
    > expected/beta_bracken.txt
# beta_diversity.py reads fixed columns, so it cannot read the 8-column layout.
for level in all S G F; do
    "$PYTHON" "$KT/DiversityTools/beta_diversity.py" -i sample1.kreport sample2.kreport \
        --type kreport --level "$level" > "expected/beta_kreport_${level}.txt"
done

# extract_kraken_reads.py
kt extract_kraken_reads.py -k sample1.kraken -s sample1.fastq -o expected/extract_children.fastq \
    -t 561 --include-children -r sample1.kreport --fastq-output
kt extract_kraken_reads.py -k sample1.kraken -s sample1.fastq -o expected/extract_parents.fastq \
    -t 562 --include-parents -r sample1.kreport --fastq-output
kt extract_kraken_reads.py -k sample1.kraken -s sample1.fastq -o expected/extract_exclude.fastq \
    -t 9606 0 --exclude --fastq-output
kt extract_kraken_reads.py -k sample1.kraken -s sample1.fastq -o expected/extract_max.fastq \
    -t 2 --include-children -r sample1.kreport --max 7 --fastq-output
kt extract_kraken_reads.py -k sample1.kraken -s sample1.fasta -o expected/extract_fasta.fasta \
    -t 9606 10710
kt extract_kraken_reads.py -k sample1.kraken -s sample1_R1.fastq -s2 sample1_R2.fastq \
    -o expected/extract_paired_R1.fastq -o2 expected/extract_paired_R2.fastq \
    -t 1280 28901 --fastq-output

git -C "$KT" rev-parse HEAD > expected/KRAKENTOOLS_VERSION 2>/dev/null \
    || echo "unknown" > expected/KRAKENTOOLS_VERSION
