"""sim_mothers.py — how many mothers per population? Design A (2 sub-pools x
5 seeds per mother, ~4x per sub-pool, k-mer pairs, no mother tissue) applied
to whole simulated populations whose deme structure is copied from real
population-seasons (deme sizes only, from tables/step29a_demes_per_population_year.tsv).

One replicate = one population:
  - every fertile plant is simulated (N plants in its real demes);
    deme allele frequencies drift from the population's (Balding-Nichols, F_deme);
    plants carry inbreeding F = s / (2 - s) under their status' selfing rate;
  - every plant has its own mating parameters: selfing rate s_i and number of
    fathers K_i (heterogeneous across plants, mean set by the status);
    fathers come from the mother's deme, or from another deme with prob. MIG;
  - the population truth is taken over ALL plants: expected heterozygosity
    (He) from all genotypes, outcrossing t = 1 - mean(s_i), correlated
    paternity rp = mean(1 / K_i);
  - M_MAX mothers are sampled across demes (proportional allocation),
    sequenced (design A) and fitted once (pool_fit joint family model); then
    m = 4, 6, ... M_MAX mothers are subsampled by computer, stratified by deme,
    and He, t and rp are re-estimated from the subsample — the same curves the
    pilot will produce from real data.
Output: sim_mothers.tsv (one row per replicate x m x subsample).
Run from Scripts/genomics:  python sim_mothers.py [reps] [workers]
Scenario settings (environment; defaults = the original run, output sim_mothers.tsv):
  SCEN    name -> output sim_mothers_<SCEN>.tsv
  READS   k-mer reads per marker per sub-pool (measured: 2.4 at 2.5 Gbp; 3.3 at 3.4 Gbp)
  C_TRUE  seed-coat (maternal) share of pool DNA in the simulation (0.10 -> mother 55 %;
          0.40 -> mother 70 %);  C_FIT  the share the family model assumes
  C_SD    each mother draws her own seed-coat share, normal(C_TRUE, C_SD) clipped to
          0 - 0.6 (default 0 = the same share for every mother); the model is told C_FIT
  IMBAL   1 = per-marker allele imbalance drawn from the sample-34 catalog (model unaware)
  FDEME   deme differentiation values, comma-separated (default 0.02,0.10)
  SEEDS   seeds per sub-pool (default 5; 25 = the 2 x 25 design)
  OVERDISP  squared CV of per-marker coverage, fixed across libraries (measured 0.04 in
            sample 34 at 10x; default 0 = Poisson only)
  SAVE    directory: each replicate's simulated pools are saved there (npz), so a changed
          family model can be refitted without re-simulating
  FIT     0 = simulate and save only (no family-model fit, no rows); default 1
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd

import pool_fit as pf
import pool_sim as ps

L = 30_000                 # biallelic AB-class markers (real skims: far more)
N_SEEDS = 5                # seeds per sub-pool
DEPTH = 4.0                # nuclear coverage per sub-pool
M_MAX = 20                 # mothers sequenced per simulated population
M_GRID = (4, 6, 8, 10, 12, 16, 20)
SUBS = 30                  # random subsamples per m
MIG = 0.10                 # share of fathers from another deme
ps.L, ps.KCOV = L, 0.87
SCEN = os.environ.get("SCEN", "")
if "READS" in os.environ:
    DEPTH = float(os.environ["READS"]) / ps.KCOV
N_SEEDS = int(os.environ.get("SEEDS", N_SEEDS))
C_TRUE = float(os.environ.get("C_TRUE", 0.10))
C_FIT = float(os.environ.get("C_FIT", C_TRUE))
C_SD = float(os.environ.get("C_SD", 0.0))
ps.C = C_TRUE
FDEME = tuple(float(v) for v in os.environ.get("FDEME", "0.02,0.10").split(","))
# minor-allele share of AB markers in the sample-34 catalog (vigintiles, 773 489 markers)
BAL_Q = [0.25, 0.356, 0.404, 0.422, 0.433, 0.441, 0.448, 0.453, 0.458, 0.463, 0.467,
         0.471, 0.475, 0.478, 0.481, 0.485, 0.488, 0.491, 0.494, 0.497, 0.5]
if os.environ.get("IMBAL") == "1":
    _r = np.random.default_rng(2026)
    _m = np.interp(_r.random(L), np.linspace(0, 1, 21), BAL_Q)
    ps.BAL = np.where(_r.random(L) < 0.5, _m, 1 - _m)
_od = float(os.environ.get("OVERDISP", 0))
if _od > 0:
    ps.MCOV = np.random.default_rng(2027).gamma(1 / _od, _od, L)
SAVE = os.environ.get("SAVE")
FIT = os.environ.get("FIT", "1") != "0"
OUT = f"sim_mothers_{SCEN}.tsv" if SCEN else "sim_mothers.tsv"

STATUS = {                 # mean selfing, its spread (beta concentration), mean extra fathers
    "intact": dict(s=0.02, kappa=50.0, k=14.0),
    "mate-limited": dict(s=0.02, kappa=50.0, k=2.0),
    "over-producing": dict(s=0.50, kappa=4.0, k=6.0),
}
# real deme structures (population-season): fertile plants per deme
STRUCT_FROM = {"P6_2026": (6, 2026), "P43_2025": (43, 2025), "P42_2026": (42, 2026),
               "P13_2026": (13, 2026), "P34_2026": (34, 2026), "P16_2026": (16, 2026)}


def deme_sizes(table="../../tables/step29a_demes_per_population_year.tsv"):
    d = pd.read_csv(table, sep="\t")
    return {k: d[(d.populationID == p) & (d.year == y)]["component_N_fertile"].astype(int).tolist()
            for k, (p, y) in STRUCT_FROM.items()}


def allocate(m, sizes):
    """Proportional allocation (largest remainder), at most one mother per plant."""
    sizes = np.asarray(sizes, float)
    m = int(min(m, sizes.sum()))
    raw = m * sizes / sizes.sum()
    a = np.minimum(np.floor(raw).astype(int), sizes.astype(int))
    for i in np.argsort(-(raw - a)):
        if a.sum() >= m:
            break
        if a[i] < sizes[i]:
            a[i] += 1
    while a.sum() < m:                                  # any rounding shortfall
        i = int(np.argmax(sizes - a))
        a[i] += 1
    return a


def population(rng, sizes, status, f_deme):
    par = STATUS[status]
    q = ps.sfs_q(rng)
    deme_of = np.repeat(np.arange(len(sizes)), sizes)
    N = len(deme_of)
    # deme frequencies (Balding-Nichols) and genotypes with inbreeding
    if f_deme > 0:
        a = q * (1 - f_deme) / f_deme
        b = (1 - q) * (1 - f_deme) / f_deme
        qd = rng.beta(a[None, :], b[None, :], (len(sizes), L))
    else:
        qd = np.repeat(q[None, :], len(sizes), 0)
    s_i = rng.beta(par["s"] * par["kappa"], (1 - par["s"]) * par["kappa"], N)
    F_i = s_i / (2 - s_i)
    G = np.empty((N, L), np.int8)
    for d in range(len(sizes)):                         # per deme, float32, to save memory
        rows = np.flatnonzero(deme_of == d)
        qp = qd[d].astype(np.float32)[None, :]
        for c in range(0, len(rows), 100):
            r = rows[c:c + 100]
            n = len(r)
            auto = rng.random((n, L), dtype=np.float32) < F_i[r, None]
            g_hwe = ((rng.random((n, L), dtype=np.float32) < qp).astype(np.int8)
                     + (rng.random((n, L), dtype=np.float32) < qp))
            g_auto = 2 * (rng.random((n, L), dtype=np.float32) < qp).astype(np.int8)
            G[r] = np.where(auto, g_auto, g_hwe)
    K_i = 1 + rng.poisson(par["k"], N)
    K_i = np.minimum(K_i, max(N - 1, 1))
    q_true = G.mean(0) / 2
    truth = dict(He=float((2 * q_true * (1 - q_true)).mean()), t=float(1 - s_i.mean()),
                 rp=float((1 / K_i).mean()))
    return G, deme_of, s_i, K_i, truth


def pick_fathers(rng, i, K, deme_of, sizes):
    own = np.flatnonzero(deme_of == deme_of[i])
    own = own[own != i]
    other = np.flatnonzero(deme_of != deme_of[i])
    out = []
    for _ in range(K):
        if (rng.random() < MIG and len(other)) or not len(own):
            out.append(rng.choice(other) if len(other) else rng.choice(own))
        else:
            out.append(rng.choice(own))
    return np.array(out)


def he_unbiased(fr, mother_of, cov):
    """He from library allele fractions, per marker over the libraries with reads there,
    using only pairs of libraries from different mothers (read noise and the
    shared-mother term cancel)."""
    w = (cov > 0).astype(float)
    x = fr * w
    S, W = x.sum(0), w.sum(0)
    Sm2, Wm2 = np.zeros(fr.shape[1]), np.zeros(fr.shape[1])
    for m in np.unique(mother_of):
        k = mother_of == m
        Sm2 += x[k].sum(0) ** 2
        Wm2 += w[k].sum(0) ** 2
    pairs = W * W - Wm2
    ok = pairs > 0
    p2 = (S * S - Sm2)[ok] / pairs[ok]                  # E[x_i x_j], i, j different mothers
    q = S[ok] / W[ok]
    return float((2 * (q - p2)).mean())


def replicate(args):
    struct, sizes, status, f_deme, rep = args
    rng = np.random.default_rng(abs(hash((struct, status, f_deme, rep))) % 2 ** 32)
    G, deme_of, s_i, K_i, truth = population(rng, sizes, status, f_deme)
    alloc = allocate(M_MAX, sizes)
    mothers = np.concatenate([rng.choice(np.flatnonzero(deme_of == d), a, replace=False)
                              for d, a in enumerate(alloc) if a])
    libs, fams, c_m = [], [], []
    for i in mothers:
        fathers = G[pick_fathers(rng, i, K_i[i], deme_of, sizes)]
        ps.C = float(np.clip(rng.normal(C_TRUE, C_SD), 0, 0.6)) if C_SD > 0 else C_TRUE
        c_m.append(ps.C)
        pools = []
        for _ in range(2):
            f, _, _ = ps.subpool(rng, G[i], fathers, K_i[i], N_SEEDS, s_i[i])
            pools.append(ps.reads(rng, f, DEPTH))
        fams.append(pools)
    ps.C = C_TRUE
    if SAVE:
        import json
        os.makedirs(SAVE, exist_ok=True)
        np.savez_compressed(
            os.path.join(SAVE, f"{struct}_{status}_{f_deme}_{rep}.npz"),
            alt=np.minimum([[a for a, _ in fam] for fam in fams], 255).astype(np.uint8),
            tot=np.minimum([[t for _, t in fam] for fam in fams], 255).astype(np.uint8),
            mother_deme=deme_of[mothers], deme_sizes=np.asarray(sizes),
            mother_G=G[mothers].astype(np.int8), mother_s=s_i[mothers], mother_K=K_i[mothers],
            mother_c=np.array(c_m),
            bal=ps.BAL if ps.BAL is not None else np.array([]),
            truth=json.dumps(truth), settings=json.dumps(dict(
                seeds=N_SEEDS, reads=ps.KCOV * DEPTH, c_true=C_TRUE, c_sd=C_SD, c_fit=C_FIT,
                imbal=ps.BAL is not None, overdisp=_od, mig=MIG, f_deme=f_deme)))
    if not FIT:
        return []
    fr = np.array([[a / np.maximum(t, 1) for a, t in fam] for fam in fams])     # (m, 2, L)
    cov = np.array([[t for _, t in fam] for fam in fams])
    est, cache = [], {}
    for j, ((aA, tA), (aB, tB)) in enumerate(fams):
        o = [k for k in range(len(fams)) if k != j]
        qh = (fr[o] * cov[o]).sum((0, 1)) / np.maximum(cov[o].sum((0, 1)), 1)
        keep = (tA > 0) & (tB > 0)
        r = pf.fit_family(aA[keep], tA[keep], aB[keep], tB[keep], qh[keep], N_SEEDS, c=C_FIT, cache=cache)
        est.append((r["t_hat"], r["rp_hat"]))
    est = np.array(est, float)
    meta = dict(struct=struct, N=int(sum(sizes)), demes=len(sizes), status=status,
                f_deme=f_deme, rep=rep)
    return summarize(rng, est, fr, cov, deme_of[mothers], sizes, truth, meta)


def summarize(rng, est, fr, cov, mdeme, sizes, truth, meta):
    """Subsample m mothers (stratified by deme) and re-estimate He, t and rp.
    est: (mothers, 2) per-mother (t_hat, rp_hat); fr, cov: (mothers, 2, L)."""
    rows = []
    nm, nL = fr.shape[0], fr.shape[2]
    msizes = np.array([np.sum(mdeme == d) for d in range(len(sizes))])
    for m in M_GRID:
        if m > nm:
            continue
        for sub in range(SUBS if m < nm else 1):
            a = allocate(m, np.where(msizes > 0, sizes, 0))
            a = np.minimum(a, msizes)
            while a.sum() < m:
                a[np.argmax(msizes - a)] += 1
            idx = np.concatenate([rng.choice(np.flatnonzero(mdeme == d), k, replace=False)
                                  for d, k in enumerate(a) if k])
            lib_fr, lib_cov = fr[idx].reshape(-1, nL), cov[idx].reshape(-1, nL)
            lib_m = np.repeat(np.arange(len(idx)), 2)
            t_hat = est[idx, 0].mean()
            rp_hat = np.nanmean(est[idx, 1]) if np.isfinite(est[idx, 1]).any() else np.nan
            rows.append(dict(**meta, m=m, sub=sub,
                             He_true=truth["He"], He_hat=he_unbiased(lib_fr, lib_m, lib_cov),
                             t_true=truth["t"], t_hat=t_hat,
                             rp_true=truth["rp"], rp_hat=rp_hat))
    return rows


def main():
    from multiprocessing import Pool
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 9
    sz = deme_sizes()
    jobs = [(k, v, st, fd, r) for k, v in sz.items() for st in STATUS
            for fd in FDEME for r in range(reps)]
    out = []
    with Pool(workers) as pool:
        for n, rows in enumerate(pool.imap_unordered(replicate, jobs)):
            out += rows
            print(f"{n + 1}/{len(jobs)}", flush=True)
            if (n + 1) % 20 == 0:
                pd.DataFrame(out).to_csv(OUT, sep="\t", index=False)
    pd.DataFrame(out).to_csv(OUT, sep="\t", index=False)
    print("done")


if __name__ == "__main__":
    main()
