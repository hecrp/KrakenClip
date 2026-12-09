#!/bin/bash
# Run KrakenTools and KrakenClip once on the benchmark inputs and compare outputs.
# Usage: parity.sh [KRAKENCLIP_BINARY]
set -uo pipefail
BENCH=${BENCH_DIR:-$(cd "$(dirname "$0")/.." && pwd)}
cd "$BENCH"
KC=${1:-bin/krakenclip}
PY=${BENCH_PYTHON:-venv/bin/python}
KT=${KRAKENTOOLS_DIR:-krakentools}
O=results/parity
rm -rf "$O" && mkdir -p "$O/kt" "$O/kc"
R=data/reads.kreport
B=data/samples/s000.bracken
T=data/db.ktaxonomy

same() { if cmp -s "$1" "$2"; then echo "$3: identical"; else echo "$3: DIFFERS"; diff "$1" "$2" | head -6; fi; }

$PY $KT/make_ktaxonomy.py --nodes data/taxdump/nodes.dmp --names data/taxdump/names.dmp \
    --seqid2taxid data/seqid2taxid.map -o $O/kt/tax >/dev/null 2>&1
$KC make-ktaxonomy --nodes data/taxdump/nodes.dmp --names data/taxdump/names.dmp \
    --seqid2taxid data/seqid2taxid.map -o $O/kc/tax --raw-ranks >/dev/null 2>&1
same $O/kt/tax $O/kc/tax "make_ktaxonomy (--raw-ranks)"
# By default NCBI's 2025 `domain` rank is coded D, as Kraken2 2.17 does;
# make_ktaxonomy.py codes it R2 and the unranked levels below R3, R4, ...
$KC make-ktaxonomy --nodes data/taxdump/nodes.dmp --names data/taxdump/names.dmp \
    --seqid2taxid data/seqid2taxid.map -o $O/kc/tax-d >/dev/null 2>&1
echo "make_ktaxonomy (default): $(diff $O/kt/tax $O/kc/tax-d | grep -c '^<') of $(wc -l < $O/kt/tax) lines recoded"

$PY $KT/make_kreport.py -i data/reads.kraken -t $T -o $O/kt/report >/dev/null 2>&1
$KC make-kreport -k data/reads.kraken -t $T -o $O/kc/report >/dev/null 2>&1
same $O/kt/report $O/kc/report make_kreport
$KC make-kreport -k data/reads.kraken.bgz.gz -t $T -o $O/kc/report-bgzf >/dev/null 2>&1
same $O/kc/report $O/kc/report-bgzf "make-kreport plain vs BGZF input"

$PY $KT/kreport2mpa.py -r $R -o $O/kt/r.mpa >/dev/null 2>&1
$KC abundance-matrix $R --format mpa -o $O/kc/r.mpa >/dev/null 2>&1
same $O/kt/r.mpa $O/kc/r.mpa kreport2mpa

$PY $KT/kreport2krona.py -r $R -o $O/kt/r.krona >/dev/null 2>&1
$KC abundance-matrix $R --format krona -o $O/kc/r.krona >/dev/null 2>&1
same $O/kt/r.krona $O/kc/r.krona kreport2krona

S=(data/samples/s00*.kreport)
mkdir -p $O/kt/mpa
for r in "${S[@]}"; do $PY $KT/kreport2mpa.py -r "$r" -o "$O/kt/mpa/$(basename "$r").mpa" >/dev/null 2>&1; done
$PY $KT/combine_mpa.py -i $O/kt/mpa/*.mpa -o $O/kt/combined.mpa >/dev/null 2>&1
$KC abundance-matrix "${S[@]}" --format mpa -o $O/kc/combined.mpa >/dev/null 2>&1
# Only the header differs: combine_mpa names samples #1..#n, KrakenClip by file.
same <(tail -n +2 $O/kt/combined.mpa) <(tail -n +2 $O/kc/combined.mpa) "combine_mpa body (10 reports)"

$PY $KT/DiversityTools/alpha_diversity.py -f $B -a Sh > $O/kt/alpha.txt 2>&1
$KC alpha-diversity -i $B --type shannon > $O/kc/alpha.txt 2>&1
echo "alpha: KT $(tr '\n' ' ' < $O/kt/alpha.txt) | KC $(tr '\n' ' ' < $O/kc/alpha.txt)"

TAXA=$(tail -n +2 $B | cut -f2 | awk 'NR % 10 == 1')
$PY $KT/filter_bracken.out.py -i $B -o $O/kt/f.bracken --exclude $TAXA >/dev/null 2>&1
$KC filter-bracken -i $B -o $O/kc/f.bracken --exclude "$(echo $TAXA | tr ' ' ',')" >/dev/null 2>&1
same $O/kt/f.bracken $O/kc/f.bracken filter_bracken

# The largest genus of the report, as in bench.py.
G=$(awk -F'\t' '$4 == "G" && $2 > best { best = $2; id = $5 } END { print id }' $R)
$PY $KT/extract_kraken_reads.py -k data/reads1M.kraken -s data/reads_R1.fq.gz -s2 data/reads_R2.fq.gz \
    -o $O/kt/x1.fq -o2 $O/kt/x2.fq -t $G --include-children -r $R --fastq-output >/dev/null 2>&1
$KC extract data/reads_R1.fq.gz data/reads1M.kraken --sequence2 data/reads_R2.fq.gz -o $O/kc/x1.fq \
    --output2 $O/kc/x2.fq --taxids $G --include-children --report $R >/dev/null 2>&1
same $O/kt/x1.fq $O/kc/x1.fq "extract gz R1"
same $O/kt/x2.fq $O/kc/x2.fq "extract gz R2"

$KC reclassify -k data/reads.kraken -t $T -c 0.1 -o $O/kc/rc-plain.out >/dev/null 2>&1
$KC reclassify -k data/reads.kraken.bgz.gz -t $T -c 0.1 -o $O/kc/rc-bgzf.out >/dev/null 2>&1
same $O/kc/rc-plain.out $O/kc/rc-bgzf.out "reclassify plain vs BGZF input"
rm -f $O/kc/rc-*.out
echo PARITY_DONE
