#!/usr/bin/env bash
# skim_count.sh — the local (no drive) step after skim_sample_only.sh: nested 6x, 4x,
# 2x subsets drawn from the 10x subset, then for every depth the article's k-mer
# tools (Buerki et al. 2026; 04_Jellyfish/code.txt):
#   jellyfish 2.3.0 count -C -m 21 + histo, read bases, GenomeScope 2 (-k 21 -p 4).
#   mamba run -n lepa_kmers bash skim_count.sh <sample> [<sample> ...]
set -euo pipefail
OUT="${OUT:-$HOME/Documents/Current_projects/LEPA_genomics_skims}"
THREADS="${THREADS:-6}"
for s in "$@"; do
  cd "$OUT/$s"
  [ -s "${s}_D10_R2.fastq.gz" ] || { echo "[$s] no 10x subset yet"; continue; }
  for d in 6 4 2; do
    for r in R1 R2; do
      [ -s "${s}_D${d}_$r.fastq.gz" ] && continue
      seqtk sample -s11 "${s}_D10_$r.fastq.gz" "$(python3 -c "print($d / 10)")" \
        | pigz -p 2 > "${s}_D${d}_$r.fastq.gz.tmp" && mv "${s}_D${d}_$r.fastq.gz.tmp" "${s}_D${d}_$r.fastq.gz"
    done
  done
  for d in 2 4 6 10; do
    p="${s}_D${d}"
    if [ ! -s "$p.histo" ]; then
      echo "[$s] jellyfish ${d}x"
      jellyfish count -t "$THREADS" -C -m 21 -s 1G -o "$p.jf" \
        <(gzip -dc "${p}_R1.fastq.gz") <(gzip -dc "${p}_R2.fastq.gz")
      jellyfish histo -t "$THREADS" -o "$p.histo" "$p.jf"
      gzip -dc "${p}_R1.fastq.gz" "${p}_R2.fastq.gz" | awk 'NR % 4 == 2 {b += length($0)} END {print b}' > "$p.bases"
    fi
    if [ ! -s "$p.gs/summary.txt" ]; then
      genomescope2 -i "$p.histo" -o "$p.gs" -k 21 -p 4 > "$p.gs.log" 2>&1 \
        || echo "[$s] GenomeScope did not fit at ${d}x (expected at low coverage)"
    fi
  done
  echo "[$s] counts done"
done
