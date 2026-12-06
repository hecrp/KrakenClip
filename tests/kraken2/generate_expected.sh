#!/usr/bin/env bash
# Regenerate the Kraken2 outputs used by the reclassify tests in
# tests/integration_tests.rs.
#
# Usage: tests/kraken2/generate_expected.sh   (needs kraken2 and python3)
#
# Builds a tiny database from simulated genomes on the NCBI-style taxonomy in
# tests/fixtures/krakentools/ncbi, classifies simulated single and paired
# reads at several --confidence thresholds, and keeps the first 200 reads of
# each run. Genomes share segments so that hits land on internal taxa.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
OUT="$ROOT/tests/fixtures/kraken2"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
cd "$WORK"

mkdir -p db/taxonomy
cp "$ROOT"/tests/fixtures/krakentools/ncbi/{nodes,names}.dmp db/taxonomy/
python3 "$ROOT/tests/kraken2/simulate.py"
kraken2-build --add-to-library library.fa --db db --no-masking > /dev/null
kraken2-build --build --db db --threads 4 > /dev/null

mkdir -p "$OUT"
keep() { head -n 200 "$1" > "$OUT/$2"; }
classify() {
    local name="$1"
    shift
    kraken2 --db db "$@" --output "$WORK/out.kraken" 2> /dev/null
    keep "$WORK/out.kraken" "$name.kraken"
}
for c in 0 0.1 0.35 0.8; do
    classify "single_c$c" --confidence "$c" --minimum-hit-groups 1 reads.fq
done
for c in 0 0.2 0.5 1; do
    classify "paired_c$c" --confidence "$c" --minimum-hit-groups 1 --paired reads_1.fq reads_2.fq
done
for c in 0 0.3; do
    # Default --minimum-hit-groups, and the --use-names taxon column.
    classify "names_c$c" --confidence "$c" --use-names --paired reads_1.fq reads_2.fq
done
# Reports for all reads. Kraken2 2.1.3 builds rank codes with undefined
# behaviour; some builds (Ubuntu 24.04) write `1` for `R1` and an empty code
# for superkingdoms, which the report reader repairs.
kraken2 --db db --report "$OUT/report.kreport" --output /dev/null reads.fq 2> /dev/null
kraken2 --db db --report-minimizer-data --report "$OUT/report_minimizers.kreport" \
    --output /dev/null reads.fq 2> /dev/null
cp db/seqid2taxid.map "$OUT/seqid2taxid.map"
kraken2 --version | head -n 1 > "$OUT/KRAKEN2_VERSION"
