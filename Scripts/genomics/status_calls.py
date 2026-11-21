"""status_calls.py — share of simulated populations whose reproductive status is
called correctly from the pool estimates, against the number of mothers sampled.

Rule: over-producing if outcrossing < T_t, else mate-limited if correlated
paternity > T_rp, else intact.
  fixed       T_t = 0.5, T_rp = 0.3 (the a-priori rule)
  calibrated  thresholds set at m = 8 on replicates 0-3 (midpoint between the
              median estimates of the two statuses each threshold separates),
              scored on replicates 4-7 only
  python status_calls.py results.tsv [...]
"""
import sys

import numpy as np
import pandas as pd


def call(d, tt, trp):
    return np.where(d.t_hat < tt, "over-producing",
                    np.where(d.rp_hat > trp, "mate-limited", "intact"))


for f in sys.argv[1:]:
    d = pd.read_csv(f, sep="\t")
    train = d[(d.rep < 4) & (d.m == 8)]
    med = train.groupby("status")[["t_hat", "rp_hat"]].median()
    tt = (med.t_hat["over-producing"] + med.t_hat[["intact", "mate-limited"]].min()) / 2
    trp = (med.rp_hat["intact"] + med.rp_hat["mate-limited"]) / 2
    d["ok_fixed"] = call(d, 0.5, 0.3) == d.status
    test = d[d.rep >= 4].copy()
    test["ok_cal"] = call(test, tt, trp) == test.status
    print(f"== {f.split('/')[-1]}   calibrated thresholds: outcrossing {tt:.2f}, "
          f"correlated paternity {trp:.2f}")
    a = d.groupby(["m", "f_deme"]).ok_fixed.mean().unstack()
    b = test.groupby(["m", "f_deme"]).ok_cal.mean().unstack()
    out = pd.concat({"fixed": a, "calibrated": b}, axis=1).loc[[4, 8, 12, 20]]
    print((100 * out).round(1).to_string())
    w = test[test.m == 8]
    print("calibrated, m = 8, errors by true status:",
          (100 * (1 - w.groupby("status").ok_cal.mean())).round(1).to_dict())
