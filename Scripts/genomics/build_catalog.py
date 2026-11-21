"""build_catalog.py — marker catalog from a full-depth Smudgeplot run (smudge_pairs
output of 05_Smudgeplot): k-mer pairs that differ at one base = biallelic markers.

Filters
  1. one pair per SNP: keep pairs whose difference is the central base (position 11
     of 21; central in both orientations, so canonical k-mers keep it central);
  2. coverage class, with kcov = k-mer coverage of one gene copy (GenomeScope, p = 4):
     AB   (two alleles within one subgenome)  sum ~ 2 kcov -> keep
     AABB / AAAB (homeologs, exchanges)       sum ~ 4 kcov -> drop
     anything else (repeats, errors)          -> drop
  3. plastome: drop pairs with a k-mer found in any assembled plastome (both strands).
Output: <out>.tsv  (kmer_x, kmer_y, cov_x, cov_y, class) and a summary on stdout.
Usage: python build_catalog.py pairs.tsv coverages.tsv kcov out_prefix plastome.fasta [...]
"""
import sys

K = 21
COMP = str.maketrans("ACGT", "TGCA")


def canon(s):
    r = s.translate(COMP)[::-1]
    return min(s, r)


def plastome_kmers(paths):
    out = set()
    for p in paths:
        seq = "".join(l.strip() for l in open(p) if not l.startswith(">")).upper()
        seq = seq + seq[:K - 1]                       # circular
        for i in range(len(seq) - K + 1):
            out.add(canon(seq[i:i + K]))
    return out


def main():
    pairs, covs, kcov, prefix = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    plast = plastome_kmers(sys.argv[5:])
    n = dict(all=0, central=0, plastid=0, AB=0, AABB=0, other=0)
    with open(pairs) as fp, open(covs) as fc, open(prefix + ".tsv", "w") as out:
        out.write("kmer_x\tkmer_y\tcov_x\tcov_y\tclass\n")
        for lp, lc in zip(fp, fc):
            n["all"] += 1
            x, y = lp.split()
            if x[10] == y[10] or x[:10] != y[:10] or x[11:] != y[11:]:
                continue                               # not a central-base pair
            n["central"] += 1
            if x in plast or y in plast:
                n["plastid"] += 1
                continue
            cx, cy = (int(v) for v in lc.split())
            r = (cx + cy) / kcov
            lo = min(cx, cy) / (cx + cy)
            if 1.4 <= r <= 2.8 and lo >= 0.25:
                cls = "AB"
            elif 3.0 <= r <= 5.5:
                cls = "AABB" if lo >= 0.375 else "AAAB"
            else:
                n["other"] += 1
                continue
            n["AB" if cls == "AB" else "AABB"] += 1
            out.write(f"{x}\t{y}\t{cx}\t{cy}\t{cls}\n")
    print(f"plastome k-mers: {len(plast):,}")
    for k, v in n.items():
        print(f"{k:>8}: {v:,}")


if __name__ == "__main__":
    main()
