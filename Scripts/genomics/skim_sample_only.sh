#!/usr/bin/env bash
# skim_sample_only.sh — the drive-dependent step of skim_subsets.sh only: draw the
# 10x random read-pair subset of a sample from the Slickspot_WGS drive, writing to
# .tmp and renaming when complete (safe to interrupt; rerun to resume from scratch).
#   mamba run -n lepa_kmers bash skim_sample_only.sh <sample> <raw_Gbp>
set -euo pipefail
SRC="/Volumes/Seagate Backup Plus Drive/Slickspot_WGS/03_Trimmed"
OUT="${OUT:-$HOME/Documents/Current_projects/LEPA_genomics_skims}"
s=$1; f=$(python3 -c "print(min(1, 0.62 * 10 / $2))")
mkdir -p "$OUT/$s"; cd "$OUT/$s"
for r in R1 R2; do
  [ -s "${s}_D10_$r.fastq.gz" ] && continue
  ( seqtk sample -s11 "$SRC/${s}_${r}_trimmed.fastq.gz" "$f" | pigz -p 2 > "${s}_D10_$r.fastq.gz.tmp" \
    && mv "${s}_D10_$r.fastq.gz.tmp" "${s}_D10_$r.fastq.gz" ) &
done
wait
echo "[$s] 10x subset done"
