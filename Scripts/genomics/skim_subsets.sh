#!/usr/bin/env bash
# skim_subsets.sh — turn deep L. papilliferum genome skims (Buerki et al. 2026,
# PRJNA1305001; Trimmomatic-trimmed reads on the Slickspot_WGS drive) into
# skim-depth subsets and count their k-mers with the article's tools:
#   seqtk sample (random read pairs, same seed for R1 and R2)
#   -> 10x subset, then nested 6x, 4x, 2x subsets drawn from it
#   -> jellyfish 2.3.0 count -C -m 21 + histo (as in 04_Jellyfish/code.txt)
#   -> GenomeScope 2 (-k 21 -p 4)
# Depth D = nuclear coverage per sub-pool as in Population_genomics.md:
# Gbp of reads = 0.62 x D (1C = 596 Mbp). Run in the lepa_kmers env:
#   mamba run -n lepa_kmers bash Scripts/genomics/skim_subsets.sh [sample ...]
set -euo pipefail

SRC="/Volumes/Seagate Backup Plus Drive/Slickspot_WGS/03_Trimmed"
OUT="${OUT:-$HOME/Documents/Current_projects/LEPA_genomics_skims}"
THREADS="${THREADS:-6}"
SEED=11
# raw Gbp per sample (NCBI run info); the 10x fraction is computed from it,
# and the true depth of every subset is measured afterwards
raw_gbp() { case "$1" in Bea) echo 74.66 ;; 115) echo 24.72 ;; 35_S2) echo 31.94 ;;
            34_merged) echo 197 ;;   # estimated from file size; true depth measured below
            *) echo "unknown sample $1" >&2; exit 1 ;; esac; }    # bash 3 safe
# 35_S2 and 34_merged have full-depth Smudgeplot pairs on the drive (05_Smudgeplot)
if [ $# -eq 0 ]; then SAMPLES=(Bea 35_S2 34_merged); else SAMPLES=("$@"); fi

mkdir -p "$OUT"
cd "$OUT"
for s in "${SAMPLES[@]}"; do
  mkdir -p "$s"
  f10=$(python3 -c "print(min(1, 0.62 * 10 / $(raw_gbp "$s")))")
  if [ ! -s "$s/${s}_D10_R2.fastq.gz" ]; then
    echo "[$s] sampling 10x (fraction $f10)"
    seqtk sample -s$SEED "$SRC/${s}_R1_trimmed.fastq.gz" "$f10" | pigz -p 2 > "$s/${s}_D10_R1.fastq.gz" &
    seqtk sample -s$SEED "$SRC/${s}_R2_trimmed.fastq.gz" "$f10" | pigz -p 2 > "$s/${s}_D10_R2.fastq.gz" &
    wait
  fi
  for d in 6 4 2; do                       # nested in the 10x subset
    if [ ! -s "$s/${s}_D${d}_R2.fastq.gz" ]; then
      f=$(python3 -c "print($d / 10)")
      echo "[$s] sampling ${d}x"
      seqtk sample -s$SEED "$s/${s}_D10_R1.fastq.gz" "$f" | pigz -p 2 > "$s/${s}_D${d}_R1.fastq.gz" &
      seqtk sample -s$SEED "$s/${s}_D10_R2.fastq.gz" "$f" | pigz -p 2 > "$s/${s}_D${d}_R2.fastq.gz" &
      wait
    fi
  done
  for d in 2 4 6 10; do
    p="$s/${s}_D${d}"
    if [ ! -s "$p.histo" ]; then
      echo "[$s] jellyfish ${d}x"
      jellyfish count -t "$THREADS" -C -m 21 -s 1G -o "$p.jf" \
        <(gzip -dc "${p}_R1.fastq.gz") <(gzip -dc "${p}_R2.fastq.gz")
      jellyfish histo -o "$p.histo" "$p.jf"
      gzip -dc "${p}_R1.fastq.gz" "${p}_R2.fastq.gz" | awk 'NR % 4 == 2 {b += length($0)} END {print b}' > "$p.bases"
    fi
    if [ ! -s "$p.gs/summary.txt" ]; then
      genomescope2 -i "$p.histo" -o "$p.gs" -k 21 -p 4 > "$p.gs.log" 2>&1 || echo "[$s] GenomeScope failed at ${d}x (expected at low coverage)"
    fi
  done
done
echo "done"
