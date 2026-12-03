"""refit.py — fit the family model (pool_fit) to simulated populations saved by
sim_mothers.py (SAVE=...), without re-simulating; same output rows as sim_mothers.

  python refit.py <saved_dir> <out.tsv> [workers] [options]
options (key=value):
  c=0.10        maternal (seed-coat) share assumed by the model
  theta=0       mating-among-relatives correction (Balding-Nichols F_ST);
                theta=true uses each population's simulated deme differentiation;
                theta=ml estimates it from the pools: profile likelihood over
                THETA_GRID on a random subset of markers (all mothers), then the
                full fit at the best value (column theta_hat)
  bal=0         1 = give the model each marker's allele balance (saved with the data)
  motherF=0     1 = fit each mother's own inbreeding F (pool_fit f_grid), so that
                theta describes only the fathers' relatedness to her
  q=pop         allele frequencies for mother j: other mothers' pools (pop), or the
                other mothers of her deme where >= 2, shrunk to the population (deme)
"""
from __future__ import annotations

import json
import os
import sys
import zlib
from multiprocessing import Pool

import numpy as np
import pandas as pd

import pool_fit as pf
import sim_mothers as sm

OPT = dict(c="0.10", theta="0", bal="0", q="pop", motherF="0")
THETA_GRID = (0.0, 0.02, 0.05, 0.10, 0.20)
PROFILE_MARKERS = 5000
F_GRID = (0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8)    # mother's own inbreeding (motherF=1)


def _init(opt, tables=()):
    OPT.update(opt)                       # module-level OPT in each worker process
    for n, theta, path in tables:         # shared prior tables (pool_fit.build_shared)
        pf.load_shared(n, theta, path)


def fit_file(path):
    z = np.load(path)
    truth, st = json.loads(str(z["truth"])), json.loads(str(z["settings"]))
    alt, tot = z["alt"].astype(np.int64), z["tot"].astype(np.int64)        # (m, 2, L)
    mdeme, sizes = z["mother_deme"], z["deme_sizes"]
    n = st["seeds"]
    bal = z["bal"] if OPT["bal"] == "1" and z["bal"].size else None
    fr = alt / np.maximum(tot, 1)
    nm = alt.shape[0]
    qhs = []
    for j in range(nm):
        o = np.array([k for k in range(nm) if k != j])
        qp = (fr[o] * tot[o]).sum((0, 1)) / np.maximum(tot[o].sum((0, 1)), 1)
        qh = qp
        if OPT["q"] == "deme":
            od = o[mdeme[o] == mdeme[j]]
            if len(od) >= 2:
                w = tot[od].sum((0, 1))
                qd = (fr[od] * tot[od]).sum((0, 1)) / np.maximum(w, 1)
                k = w / (w + 20.0)                         # shrink toward the population
                qh = k * qd + (1 - k) * qp
        qhs.append(qh)
    cache = {}

    def fit(j, theta, sub=None):
        keep = (tot[j, 0] > 0) & (tot[j, 1] > 0)
        if sub is not None:
            keep &= sub
        return pf.fit_family(alt[j, 0][keep], tot[j, 0][keep], alt[j, 1][keep], tot[j, 1][keep],
                             qhs[j][keep], n, c=float(OPT["c"]), cache=cache, theta=theta,
                             bal=None if bal is None else bal[keep],
                             f_grid=F_GRID if OPT["motherF"] == "1" else None)

    if OPT["theta"] == "ml":
        L = alt.shape[2]
        sub = np.zeros(L, bool)
        sub[np.random.default_rng(7).choice(L, min(PROFILE_MARKERS, L), replace=False)] = True
        lls = [sum(fit(j, th, sub)["ll"] for j in range(nm)) for th in THETA_GRID]
        theta = THETA_GRID[int(np.argmax(lls))]
    elif OPT["theta"] == "true":
        theta = st["f_deme"]
    else:
        theta = float(OPT["theta"])
    est = []
    for j in range(nm):
        r = fit(j, theta)
        est.append((r["t_hat"], r["rp_hat"]))
    name = os.path.basename(path)[:-4]
    struct = "_".join(name.split("_")[:2])
    status = name.split("_")[2]
    rng = np.random.default_rng(zlib.crc32(name.encode()))   # reproducible subsamples
    meta = dict(struct=struct, N=int(sizes.sum()), demes=len(sizes), status=status,
                f_deme=st["f_deme"], rep=int(name.split("_")[-1]))
    meta["theta_hat"] = theta
    meta["c_used"] = float(OPT["c"])
    return sm.summarize(rng, np.array(est, float), fr, tot, mdeme, sizes, truth, meta)


def main():
    d, out = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    for kv in sys.argv[4:]:
        k, v = kv.split("=")
        OPT[k] = v
    files = sorted(os.path.join(d, f) for f in os.listdir(d) if f.endswith(".npz"))
    # theta fixed (a number or each file's true deme differentiation): build the prior
    # tables once and share them; theta=ml profiles a grid, so tables stay per file
    tables = []
    if OPT["theta"] != "ml":
        combos = set()
        for f in files:
            st = json.loads(str(np.load(f)["settings"]))
            th = st["f_deme"] if OPT["theta"] == "true" else float(OPT["theta"])
            combos.add((int(st["seeds"]), float(th)))
        for n, th in sorted(combos):
            tables.append((n, th, pf.build_shared(n, th, d, workers)))
            print("tables ready", n, th, flush=True)
    rows = []
    with Pool(workers, initializer=_init, initargs=(dict(OPT), tables)) as pool:
        for i, r in enumerate(pool.imap_unordered(fit_file, files)):
            rows += r
            print(f"{i + 1}/{len(files)}", flush=True)
    df = pd.DataFrame(rows)
    for k, v in OPT.items():
        df[f"opt_{k}"] = v
    df.to_csv(out, sep="\t", index=False)
    print("done")


if __name__ == "__main__":
    main()
