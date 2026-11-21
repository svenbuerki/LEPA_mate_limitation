"""pool_sim.py — can two seed sub-pools per mother (genome skims, k-mer pairs,
no mother tissue, disomic) recover the mother, her outcrossing rate and her
correlated paternity (-> effective number of sires)?

One replicate = one population: a pollen-donor pool of M plants, 8 mothers,
each with 2 sub-pools of n seeds. Per site (one AB-class k-mer pair, i.e. one
biallelic site within a subgenome):
  population allele frequency q ~ folded neutral SFS (sample of 100 genes)
  mother, sires ~ HWE(q); seed = maternal gamete + (selfed ? maternal gamete :
  gamete of one of K sires, drawn per seed, same sire at every site)
  sub-pool frequency = weighted mean over seeds (Dirichlet DNA shares), mixed
  with a fraction c of maternal (seed-coat) DNA; reads ~ Poisson(0.8 D) k-mer
  coverage, alt ~ Binomial with symmetric k-mer error e.
Estimation per mother (her own genotype is never used):
  q from the other 7 mothers' pools (two disjoint halves -> unbiased q^2),
  mother genotype g in {0,1,2} by likelihood from both sub-pools,
  sites with confident g = 0 (or 2, flipped) carry paternal alleles only:
    u  = mean paternal read fraction / q  ->  outcrossing t = 2u / (1 - c)
    E[yA yB] = u^2 [q^2 + rp q(1-q)/2]   ->  correlated paternity rp, Nep = 1/rp
"""
from __future__ import annotations

import itertools
import sys
import time

import numpy as np
import pandas as pd

L = 20_000          # informative sites (real skims: far more; t and rp are seed-limited, not site-limited)
M = 60              # pollen donors in the population
N_MOTHERS = 8
C = 0.10            # maternal (seed-coat) DNA share in a pool, assumed calibrated
ERR = 5e-4          # chance a read shows the other k-mer of the pair by error
KCOV = 0.8          # k-mer coverage / base coverage (k = 31, 150 bp reads)
ALPHA = 20.0        # Dirichlet concentration of seed DNA shares (unequal seeds)
REPS = 20


def sfs_q(rng, n=None, two_n=100):
    n = n or L
    i = np.arange(1, two_n)
    w = 1 / i + 1 / (two_n - i)
    return rng.choice(i, size=n, p=w / w.sum()) / two_n


def subpool(rng, g_m, sires, k_sires, n, s):
    """Returns the true sub-pool alt frequency, seed weights, sire of each seed (-1 = selfed)."""
    w = rng.dirichlet(np.full(n, ALPHA))
    mat = rng.random((n, L)) < g_m / 2                       # maternal gametes
    selfed = rng.random(n) < s
    sire = np.where(selfed, -1, rng.integers(0, k_sires, n))
    pat = np.empty((n, L), bool)
    for j in range(n):
        h = g_m if sire[j] < 0 else sires[sire[j]]
        pat[j] = rng.random(L) < h / 2
    emb = (w[:, None] * (mat.astype(float) + pat) / 2).sum(0)
    return (1 - C) * emb + C * g_m / 2, w, sire


BAL = None          # optional per-marker capture share of the alt allele (0.5 = balanced)
MCOV = None         # optional per-marker coverage factor (mean 1), the same in every library


def reads(rng, f, depth):
    lam = KCOV * depth if MCOV is None else KCOV * depth * MCOV
    tot = rng.poisson(lam, L)
    if BAL is not None:                                       # allele imbalance (catalog-like)
        f = f * BAL / (f * BAL + (1 - f) * (1 - BAL))
    alt = rng.binomial(tot, f * (1 - ERR) + (1 - f) * ERR)
    return alt, tot


def realized_rp(wA, sA, wB, sB):
    oa, ob = sA >= 0, sB >= 0
    den = np.outer(wA * oa, wB * ob).sum()
    if den == 0:
        return np.nan
    return (np.outer(wA * oa, wB * ob) * (sA[:, None] == sB[None, :])).sum() / den


def call_mother(a, t, q, s_hat):
    qc = np.clip(q, 0.01, 0.99)
    ll = []
    for g in (0, 1, 2):
        f = C * g / 2 + (1 - C) * (g / 4 + (1 - s_hat) * qc / 2 + s_hat * g / 4)
        f = f * (1 - ERR) + (1 - f) * ERR
        prior = np.log([(1 - qc) ** 2, 2 * qc * (1 - qc), qc ** 2][g])
        ll.append(a * np.log(f) + (t - a) * np.log(1 - f) + prior)
    ll = np.array(ll)
    post = np.exp(ll - ll.max(0))
    post /= post.sum(0)
    return post.argmax(0), post.max(0)


def estimate(aA, tA, aB, tB, q, qX, qY):
    s_hat = 0.0
    for _ in range(3):                                       # iterate selfing for the calls
        g, pmax = call_mother(aA + aB, tA + tB, q, s_hat)
        ok = (pmax > 0.99) & (tA > 0) & (tB > 0)
        z0, z2 = ok & (g == 0), ok & (g == 2)
        yA = np.concatenate([aA[z0] / tA[z0], 1 - aA[z2] / tA[z2]])
        yB = np.concatenate([aB[z0] / tB[z0], 1 - aB[z2] / tB[z2]])
        qq = np.concatenate([q[z0], 1 - q[z2]])
        q2 = np.concatenate([qX[z0] * qY[z0], (1 - qX[z2]) * (1 - qY[z2])])
        u = (yA.sum() + yB.sum() - 2 * ERR * len(yA)) / (2 * qq.sum())
        t_hat = float(np.clip(2 * u / (1 - C), 0, 1.2))
        s_hat = float(np.clip(1 - t_hat, 0, 1))
    rp = np.nan
    if t_hat > 0.2:
        rp = ((yA * yB).sum() / u ** 2 - q2.sum()) / ((qq - q2).sum() / 2)
    return g, ok, t_hat, rp


def population(rng, s, k_sires, n, depth):
    q = sfs_q(rng)
    donors = rng.binomial(2, q, (M, L))
    fams, out = [], []
    for _ in range(N_MOTHERS):
        g_m = rng.binomial(2, q)
        sires = donors[rng.choice(M, k_sires, replace=False)]
        fA, wA, sA = subpool(rng, g_m, sires, k_sires, n, s)
        fB, wB, sB = subpool(rng, g_m, sires, k_sires, n, s)
        aA, tA = reads(rng, fA, depth)
        aB, tB = reads(rng, fB, depth)
        fams.append((g_m, aA, tA, aB, tB, realized_rp(wA, sA, wB, sB),
                     np.mean(np.r_[sA, sB] >= 0)))
    freq = np.array([[f[1] / np.maximum(f[2], 1), f[3] / np.maximum(f[4], 1)] for f in fams])
    for i, (g_m, aA, tA, aB, tB, rp_true, t_true) in enumerate(fams):
        others = [j for j in range(N_MOTHERS) if j != i]
        X, Y = others[:3], others[3:]
        q_all = freq[others].mean((0, 1))
        qX, qY = freq[X].mean((0, 1)), freq[Y].mean((0, 1))
        g, ok, t_hat, rp = estimate(aA, tA, aB, tB, q_all, qX, qY)
        out.append(dict(geno_acc=(g[ok] == g_m[ok]).mean(), frac_called=ok.mean(),
                        t_true=t_true, t_hat=t_hat, rp_true=rp_true, rp_hat=rp))
    return pd.DataFrame(out)


def main():
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    grid = [(s, k) for s in (0.0, 0.5) for k in (1, 2, 5, 20)] + [(1.0, 5)]
    rows, t0 = [], time.time()
    for (s, k), n, depth in itertools.product(grid, (5, 10), (10, 20, 30, 40)):
        for rep in range(REPS):
            d = population(rng, s, k, n, depth)
            pop_rp = d["rp_hat"].mean()
            rows.append(dict(s=s, K=k, n=n, D=depth, rep=rep,
                             geno_acc=d["geno_acc"].mean(), frac_called=d["frac_called"].mean(),
                             t_true=d["t_true"].mean(), t_hat=d["t_hat"].mean(),
                             t_err_mother=(d["t_hat"] - d["t_true"]).abs().mean(),
                             rp_true=d["rp_true"].mean(), rp_hat=pop_rp,
                             rp_err_mother=(d["rp_hat"] - d["rp_true"]).abs().mean()))
        print(f"s={s} K={k} n={n} D={depth}  ({time.time() - t0:.0f}s)", flush=True)
    pd.DataFrame(rows).to_csv(sys.argv[2] if len(sys.argv) > 2 else "pool_sim.tsv",
                              sep="\t", index=False)


if __name__ == "__main__":
    main()
