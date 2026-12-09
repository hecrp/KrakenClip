#!/bin/bash
# Generate the benchmark data (see gen.py), then build the taxonomy and the
# per-sample reports with KrakenClip, and the compressed copies of the inputs.
#
# Needs the NCBI taxdump at $BENCH_DIR/data/taxdump/{nodes,names}.dmp, e.g.
#   curl -O https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz
#   tar -xzf taxdump.tar.gz -C data/taxdump nodes.dmp names.dmp
# and Biopython in $PY for the BGZF copy (bgzip from htslib gives the same layout).
set -euo pipefail
BENCH=${BENCH_DIR:-$(cd "$(dirname "$0")/.." && pwd)}
DATA="$BENCH/data"
KC=${KC:-$BENCH/bin/krakenclip}
PY=${BENCH_PYTHON:-$BENCH/venv/bin/python}
GEN="python3 -I $BENCH/scripts/gen.py --data $DATA --taxdump $DATA/taxdump"
SECONDS=0
$GEN db
"$KC" make-ktaxonomy --nodes "$DATA/taxdump/nodes.dmp" --names "$DATA/taxdump/names.dmp" \
    --seqid2taxid "$DATA/seqid2taxid.map" -o "$DATA/db.ktaxonomy"
echo "ktaxonomy: $(wc -l < "$DATA/db.ktaxonomy") taxa ($SECONDS s)"
$GEN reads
# Plain gzip (one member) and BGZF copies of the Kraken output, gzip FASTQ.
gzip -c -1 "$DATA/reads.kraken" > "$DATA/reads.kraken.gz"
"$PY" -I "$BENCH/scripts/mkbgzf.py" "$DATA/reads.kraken" "$DATA/reads.kraken.bgz.gz"
gzip -c -6 "$DATA/reads_R1.fq" > "$DATA/reads_R1.fq.gz"
gzip -c -6 "$DATA/reads_R2.fq" > "$DATA/reads_R2.fq.gz"
echo "reads done ($SECONDS s)"
$GEN samples
for log in "$DATA"/samples/*.log; do
    "$KC" make-kreport -k "$log" -t "$DATA/db.ktaxonomy" -o "${log%.log}.kreport"
    rm "$log"
done
echo "samples done ($SECONDS s)"
du -sh "$DATA"
echo DATA_DONE
