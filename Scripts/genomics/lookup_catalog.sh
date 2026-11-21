#!/usr/bin/env bash
# lookup_catalog.sh — query the marker k-mers (marker_lookup.py prep: 4 canonical
# k-mers per AB marker) in each Jellyfish table of a sample's skim subsets
# (skim_count.sh) -> <sample>_D<d>.query.txt; then summarize with
#   python marker_lookup.py summary <catalog.tsv> - <sample>_D*.query.txt
#   mamba run -n lepa_kmers bash lookup_catalog.sh <markers.fa> <sample> [...]
set -euo pipefail
OUT="${OUT:-$HOME/Documents/Current_projects/LEPA_genomics_skims}"
fa=$1; shift
for s in "$@"; do
  for d in 2 4 6 10; do
    jf="$OUT/$s/${s}_D$d.jf"; o="$OUT/$s/${s}_D$d.query.txt"
    [ -s "$jf" ] || { echo "[$s] no ${d}x table"; continue; }
    [ -s "$o" ] && continue
    jellyfish query -s "$fa" "$jf" > "$o.tmp" && mv "$o.tmp" "$o"
    echo "[$s] ${d}x queried"
  done
done
