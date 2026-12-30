#!/usr/bin/env bash
# AllelePeak 1.2: explicit ChIP control, independent primary-BAM preparation, and
# optional pooled_multimap sensitive peak calling for high-ploidy genomes.
set -euo pipefail
R1=""; R2=""; BAM=""; INDEX=""; OUT=""; NAME=""; CONTROL=""
THREADS=8; K=20; MAXINS=1000; GSIZE=1e10; Q=0.05; ASSAY=""; PRESET=""; EXTRA=""; SKIP=0
PEAK_MODE="primary"; AS_SLACK=2; MAX_PEAK_HITS=20
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
while (( $# )); do
 case "$1" in
 --r1) R1="$2"; shift 2;; --r2) R2="$2"; shift 2;; --bam) BAM="$2"; shift 2;;
 --index) INDEX="$2"; shift 2;; --outdir) OUT="$2"; shift 2;; --sample) NAME="$2"; shift 2;;
 --control) CONTROL="$2"; shift 2;; --threads) THREADS="$2"; shift 2;; --k) K="$2"; shift 2;;
 --maxins) MAXINS="$2"; shift 2;; --gsize) GSIZE="$2"; shift 2;; --qvalue) Q="$2"; shift 2;;
 --assay) ASSAY="$2"; shift 2;; --preset) PRESET="$2"; shift 2;; --extra) EXTRA="$2"; shift 2;;
 --peak-mode) PEAK_MODE="$2"; shift 2;; --as-slack) AS_SLACK="$2"; shift 2;;
 --max-peak-hits) MAX_PEAK_HITS="$2"; shift 2;; --skip-peaks) SKIP=1; shift;;
 *) echo "Unknown option: $1" >&2; exit 2;;
 esac
done
[[ -n "$OUT" && -n "$NAME" ]] || { echo 'Missing output directory or sample.' >&2; exit 2; }
[[ "$ASSAY" == chip || "$ASSAY" == atac ]] || { echo "Explicit --assay chip|atac is required." >&2; exit 2; }
[[ "$PRESET" == sensitive || "$PRESET" == very-sensitive ]] || { echo "Explicit --preset sensitive|very-sensitive is required." >&2; exit 2; }
[[ "$PEAK_MODE" == primary || "$PEAK_MODE" == pooled_multimap ]] || { echo "Explicit --peak-mode primary|pooled_multimap is required." >&2; exit 2; }
mkdir -p "$OUT"
TMP=$(mktemp -d "$OUT/tmp.XXXXXXXX")
trap 'rm -rf -- "$TMP"' EXIT
if [[ -z "$BAM" ]]; then
 [[ -n "$R1" && -n "$R2" && -n "$INDEX" ]] || exit 2
 bowtie2 -p "$THREADS" --"$PRESET" -k "$K" -X "$MAXINS" --no-mixed --no-discordant \
   -x "$INDEX" -1 "$R1" -2 "$R2" 2>"$OUT/bowtie2.log" |
   samtools view -b - |
   samtools collate -@ "$THREADS" -O -u - "$TMP/collate" |
   samtools fixmate -@ "$THREADS" -m -u - - |
   samtools sort -@ "$THREADS" -m 512M -T "$TMP/sort" -u - |
   samtools markdup -@ "$THREADS" -T "$TMP/markdup" - "$OUT/marked.bam"
 BAM="$OUT/marked.bam"
 samtools index -@ "$THREADS" "$BAM"
fi
printf '%s\n' "$BAM" > "$OUT/quant_bam.txt"
PAIRED=$(samtools view -c -f 1 -F 4 "$BAM")
PROPER=$(samtools view -c -f 66 -F 0xD04 "$BAM")
[[ "$PAIRED" -gt 0 && "$PROPER" -gt 0 ]] || { echo "No retained primary proper-pair read1; paired-end input is required." >&2; exit 2; }
# Always prepare primary.bam, including Input-only mapping runs.
samtools view -@ "$THREADS" -b -f 2 -F 0xD04 -o "$OUT/primary.bam" "$BAM"
samtools index -@ "$THREADS" "$OUT/primary.bam"
PEAKBAM="$OUT/primary.bam"
if [[ "$PEAK_MODE" == pooled_multimap ]]; then
 python3 "$SCRIPT_DIR/prepare_peak_bam.py" --bam "$BAM" --out "$OUT/pooled_peak.bam" \
   --threads "$THREADS" --as-slack "$AS_SLACK" --max-hits "$MAX_PEAK_HITS" --tmpdir "$TMP"
 PEAKBAM="$OUT/pooled_peak.bam"
fi
printf '%s\n' "$PEAKBAM" > "$OUT/peak_bam.txt"
if (( SKIP )); then exit 0; fi
if [[ "$ASSAY" == atac ]]; then
 alignmentSieve -b "$PEAKBAM" -o "$TMP/shift.bam" --ATACshift -p "$THREADS"
 samtools sort -@ "$THREADS" -T "$TMP/shift" -o "$OUT/peak.shifted.bam" "$TMP/shift.bam"
 PEAKBAM="$OUT/peak.shifted.bam"
fi
CMD=(macs2 callpeak -t "$PEAKBAM" -f BAMPE -g "$GSIZE" -n "$NAME" --outdir "$OUT" -q "$Q" --keep-dup all)
if [[ -n "$CONTROL" ]]; then CMD+=(-c "$CONTROL"); fi
if [[ -n "$EXTRA" ]]; then
 read -r -a EXTRA_ARGS <<< "$EXTRA"
 CMD+=("${EXTRA_ARGS[@]}")
fi
"${CMD[@]}"
