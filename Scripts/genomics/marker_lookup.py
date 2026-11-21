"""marker_lookup.py — allele counts of the AB markers (build_catalog.py) in skim
subsets, plus the two other bases at the SNP (k-mers that should not exist: their
counts measure the false-allele rate at a SNP base).

  python marker_lookup.py prep <catalog.tsv> <out.fa>
      FASTA of 4 canonical k-mers per AB marker: allele x, allele y, other base 1, 2
  python marker_lookup.py summary <catalog.tsv> - <query.txt> [...]
      query.txt = `jellyfish query -s out.fa table.jf` output (same order); per library:
      reads per marker, markers seen, both alleles seen, repeats and third-copy markers
      dropped, sequencing error (other-base k-mers seen once), and the AA / AB / BB
      fractions (EM on read counts; A, B = the catalog plant's alleles x, y)
"""
import sys
from math import lgamma

import numpy as np

COMP = str.maketrans("ACGT", "TGCA")


def canon(s):
    r = s.translate(COMP)[::-1]
    return min(s, r)


def markers(cat):
    with open(cat) as f:
        next(f)
        for line in f:
            x, y, cx, cy, cls = line.rstrip("\n").split("\t")
            if cls == "AB":
                yield x, y, int(cx), int(cy)


def prep(cat, out):
    with open(out, "w") as o:
        for i, (x, y, _, _) in enumerate(markers(cat)):
            others = [b for b in "ACGT" if b not in (x[10], y[10])]
            ks = [x, y] + [x[:10] + b + x[11:] for b in others]
            for j, k in enumerate(ks):
                o.write(f">{i}_{j}\n{canon(k)}\n")


def load(qf):
    """Counts (marker x [x, y, other1, other2]), minus repeats and third-k-mer markers."""
    c = np.loadtxt(qf, usecols=1, dtype=np.int64).reshape(-1, 4)
    d_exp = c[:, :2].sum(1).mean()
    rep = c.max(1) > max(10, 5 * d_exp)            # repeats / paralogs
    third = ~rep & (c[:, 2:].max(1) >= 2)           # a real third copy (seen twice or more)
    return c, rep, third


def genotype_fractions(x, n, e, iters=1000):
    """EM over AA (only x), AB, BB (only y) from read counts; e = allele-swap error."""
    u, cnt = np.unique(np.stack([x, n], 1), axis=0, return_counts=True)
    ux, un = u[:, 0].astype(float), u[:, 1].astype(float)
    lc = np.vectorize(lgamma)
    comb = lc(un + 1) - lc(ux + 1) - lc(un - ux + 1)
    L = np.exp(np.stack([comb + ux * np.log(p) + (un - ux) * np.log(1 - p)
                         for p in (1 - e, 0.5, e)], 1))
    f = np.full(3, 1 / 3)
    for _ in range(iters):
        w = L * f
        w /= w.sum(1, keepdims=True)
        f = (w * cnt[:, None]).sum(0) / cnt.sum()
    return f


def summary(cat, bases, queries):
    print("library                   Gbp   reads/mk  seen   both(all/>=4)  repeats third   "
          "raw-other  error(singletons)  AA    AB    BB")
    for qf in queries:
        c, rep, third = load(qf)
        gbp = float(open(qf.replace(".query.txt", ".bases")).read()) / 1e9
        raw = c[~rep]
        raw_other = raw[:, 2:].sum() / 2 / max(raw[:, :2].sum(), 1)
        k = c[~rep & ~third]
        x, y, o = k[:, 0], k[:, 1], k[:, 2:]
        tot = x + y
        err = (o == 1).sum() / 2 / max(tot.sum(), 1)   # error: other-base k-mers seen once
        both = (x > 0) & (y > 0)
        k4 = tot >= 4
        m = tot > 0
        f = genotype_fractions(x[m], tot[m], max(err, 1e-5))
        print(f"{qf.split('/')[-1]:<24} {gbp:5.2f}  {tot.mean():5.2f}   {m.mean():.3f}  "
              f"{both.mean():.3f}/{both[k4].mean():.3f}   {rep.mean():.3f}  {third.mean():.4f}  "
              f"{raw_other:.2e}  {err:.2e}           {f[0]:.3f} {f[1]:.3f} {f[2]:.3f}")


if __name__ == "__main__":
    if sys.argv[1] == "prep":
        prep(sys.argv[2], sys.argv[3])
    else:
        summary(sys.argv[2], sys.argv[3], sys.argv[4:])
