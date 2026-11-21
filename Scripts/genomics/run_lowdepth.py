"""Low-depth grid: 2 sub-pools x 5 seeds per mother, D = 2-10x, k = 21 (k-mer cov 0.87),
100 000 informative sites, 12 mothers per population (q from the other 11)."""
import itertools, numpy as np, pandas as pd
from multiprocessing import Pool
import pool_sim as p, pool_fit as pf
p.L, p.KCOV = 100_000, 0.87
NM, REPS, N = 12, 5, 5

def one(args):
    s, k, D, rep = args
    rng = np.random.default_rng(abs(hash(("low", s, k, D, rep))) % 2**32)
    q = p.sfs_q(rng); donors = rng.binomial(2, q, (p.M, p.L)); fams = []
    for _ in range(NM):
        g = rng.binomial(2, q); sires = donors[rng.choice(p.M, k, replace=False)]
        fA, wA, sA = p.subpool(rng, g, sires, k, N, s); fB, wB, sB = p.subpool(rng, g, sires, k, N, s)
        aA, tA = p.reads(rng, fA, D); aB, tB = p.reads(rng, fB, D)
        fams.append((g, aA, tA, aB, tB, p.realized_rp(wA, sA, wB, sB), np.mean(np.r_[sA, sB] >= 0)))
    fr = np.array([[f[1] / np.maximum(f[2], 1), f[3] / np.maximum(f[4], 1)] for f in fams])
    cov = np.array([[f[2], f[4]] for f in fams])
    rows, cache = [], {}
    for i, (g, aA, tA, aB, tB, rpt, tt) in enumerate(fams):
        o = [j for j in range(NM) if j != i]
        q_hat = (fr[o] * cov[o]).sum((0, 1)) / np.maximum(cov[o].sum((0, 1)), 1)   # read-weighted
        keep = (tA > 0) & (tB > 0)                       # sites seen in both sub-pools
        r = pf.fit_family(aA[keep], tA[keep], aB[keep], tB[keep], q_hat[keep], N, cache=cache)
        gk = g[keep]; gc = r["g_post"].argmax(1); conf = r["g_post"].max(1) > 0.95
        rows.append(dict(s=s, K=k, D=D, rep=rep, mother=i, t_true=tt, t_hat=r["t_hat"],
                         rp_true=rpt, rp_hat=r["rp_hat"], K_hat=r["K_hat"], sites=int(keep.sum()),
                         geno_acc=(gc[conf] == gk[conf]).mean() if conf.any() else np.nan,
                         called=conf.mean()))
    return rows

if __name__ == "__main__":
    grid = [(0.0, 1), (0.0, 2), (0.0, 3), (0.0, 20), (0.5, 2), (0.5, 20), (1.0, 5)]
    jobs = [(s, k, D, r) for (s, k) in grid for D in (2, 4, 6, 10) for r in range(REPS)]
    out = []
    with Pool(9) as pool:
        for i, rows in enumerate(pool.imap_unordered(one, jobs)):
            out += rows; print(f"{i + 1}/{len(jobs)}", flush=True)
    pd.DataFrame(out).to_csv("pool_lowdepth.tsv", sep="\t", index=False); print("done")
