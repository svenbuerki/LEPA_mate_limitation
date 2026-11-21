"""maternal_share_profile.py — can the mother's share of pool DNA (c) be estimated
from the pools? Profile likelihood of the family model (pool_fit, theta = 0) over c,
summed over all mothers of a saved population (sim_mothers.py SAVE=), on 5 000 markers.
Prints: file, true c, best c, log-likelihood relative to the best, mean outcrossing per c.
  python maternal_share_profile.py <saved.npz> [...]
Result (2026-11-20, 12 populations): best c = 0 for a true 0.10, 0 - 0.2 for a true
0.40: c is confounded with selfing and must be measured in the lab.
"""
import sys, os, json
from multiprocessing import Pool
import numpy as np
import pool_fit as pf
CS = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6)

def prof(path):
    z = np.load(path); st = json.loads(str(z["settings"]))
    alt, tot = z["alt"].astype(np.int64), z["tot"].astype(np.int64)
    fr = alt / np.maximum(tot, 1); nm = alt.shape[0]; n = st["seeds"]
    sub = np.zeros(alt.shape[2], bool)
    sub[np.random.default_rng(7).choice(alt.shape[2], 5000, replace=False)] = True
    out = []
    for c in CS:
        ll = 0; ts = []
        cache = {}
        for j in range(nm):
            o = np.array([k for k in range(nm) if k != j])
            q = (fr[o] * tot[o]).sum((0, 1)) / np.maximum(tot[o].sum((0, 1)), 1)
            k = (tot[j, 0] > 0) & (tot[j, 1] > 0) & sub
            r = pf.fit_family(alt[j, 0][k], tot[j, 0][k], alt[j, 1][k], tot[j, 1][k], q[k], n, c=c, cache=cache)
            ll += r["ll"]; ts.append(r["t_hat"])
        out.append((c, ll, np.mean(ts)))
    best = max(out, key=lambda x: x[1])
    return os.path.basename(path), st["c_true"], best[0], [round(x[1] - best[1], 1) for x in out], [round(x[2], 2) for x in out]

if __name__ == "__main__":
    with Pool(8) as p:
        for r in p.imap(prof, sys.argv[1:]):
            print(r, flush=True)
