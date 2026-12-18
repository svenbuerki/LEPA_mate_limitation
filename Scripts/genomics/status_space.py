"""status_space.py — Figure G2: how H1 - H3 show up across populations. Each simulated
population (refit.py output, 8 mothers, one subsample) is a point: its mothers' mean
correlated paternity (x) against their mean calibrated outcrossing (y), colored by
true status, with the status thresholds and the true values.

Every population is scored with nothing fitted on itself (leave-one-replicate-out):
  1. calibration of outcrossing with correlated paternity, fitted on the other
     replicates (all mothers counts), as in grid_calls.py / status_calls.py:
       t_cal = a + b t_hat + c rp_hat + d t_hat rp_hat    (least squares on t_true)
  2. thresholds from the other replicates at 8 mothers: midpoint between the median
     estimates of the two statuses each threshold separates (status_calls.py rule).
The lines drawn are the mean of the per-replicate thresholds.

  python status_space.py [results.tsv]
Default: the current design run (2 x 25 whole seeds, measured depth, theta fixed at the
deme differentiation, whole seeds with the mother at 67 %): s25_whole67_th.tsv.
Output: ../../figures_genomics/status_space.png (run from Scripts/genomics).
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

IN = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser(
    "~/Documents/Current_projects/LEPA_genomics_skims/sims/results/s25_whole67_th.tsv")
COL = {"intact": "#2E7D32", "mate-limited": "#F57C00", "over-producing": "#C62828"}
MK = {"intact": "o", "mate-limited": "s", "over-producing": "^"}
LAB = {"intact": "H1: intact", "mate-limited": "H2: mate-limited",
       "over-producing": "H3: over-producing (selfing)"}

a = pd.read_csv(IN, sep="\t")
a["rp_hat"] = a.rp_hat.fillna(1.0)          # no foreign alleles shared: one father


def X(x):
    return np.column_stack([np.ones(len(x)), x.t_hat, x.rp_hat, x.t_hat * x.rp_hat])


def call(x, tt, trp):
    return np.where(x.t_cal < tt, "over-producing",
                    np.where(x.rp_hat > trp, "mate-limited", "intact"))


a["t_cal"] = np.nan
for r in sorted(a.rep.unique()):
    tr, m = a[a.rep != r], a.rep == r
    a.loc[m, "t_cal"] = X(a[m]) @ np.linalg.lstsq(X(tr), tr.t_true, rcond=None)[0]
d = a[(a.m == 8) & (a["sub"] == 0)].copy()
e = a[a.m == 8].copy()                      # all subsamples, for the accuracy
ths = []
for r in sorted(d.rep.unique()):
    med = e[e.rep != r].groupby("status")[["t_cal", "rp_hat"]].median()
    tt = (med.t_cal["over-producing"] + med.t_cal[["intact", "mate-limited"]].min()) / 2
    trp = (med.rp_hat["intact"] + med.rp_hat["mate-limited"]) / 2
    ths.append((tt, trp))
    for x in (d, e):
        x.loc[x.rep == r, "call"] = call(x[x.rep == r], tt, trp)
T_T, T_RP = np.mean(ths, axis=0)
for x in (d, e):
    x["ok"] = x.call == x.status
print("thresholds per left-out replicate:", [(round(p, 2), round(q, 2)) for p, q in ths])
print(f"correct at 8 mothers: {100 * e.ok.mean():.1f} % (all subsamples); "
      f"by deme differentiation {(100 * e.groupby('f_deme').ok.mean()).round(1).to_dict()}; "
      f"plotted points {100 * d.ok.mean():.1f} %")
print("errors by true status (%):", (100 * (1 - e.groupby("status").ok.mean())).round(1).to_dict())
print("mean bias, calibrated outcrossing:", (d.t_cal - d.t_true).groupby(d.status).mean().round(3).to_dict(),
      " raw:", (d.t_hat - d.t_true).groupby(d.status).mean().round(3).to_dict())
print("mean bias, correlated paternity:", (d.rp_hat - d.rp_true).groupby(d.status).mean().round(3).to_dict())

fig, ax = plt.subplots(figsize=(6.4, 6.0))
XMAX = 0.85
# status regions (the calling rule)
ax.axhspan(0, T_T, color=COL["over-producing"], alpha=0.06, lw=0)
ax.fill_between([0, T_RP], T_T, 1.1, color=COL["intact"], alpha=0.06, lw=0)
ax.fill_between([T_RP, XMAX], T_T, 1.1, color=COL["mate-limited"], alpha=0.06, lw=0)
ax.axhline(T_T, color="#777", lw=1, ls="--")
ax.plot([T_RP, T_RP], [T_T, 1.1], color="#777", lw=1, ls="--")
for st in COL:
    g = d[d.status == st]
    ax.scatter(g.rp_hat.clip(upper=XMAX), g.t_cal, s=18, color=COL[st], marker=MK[st],
               alpha=0.55, edgecolor="none", label=f"{LAB[st]}: estimated")
    ax.scatter(g.rp_true.mean(), g.t_true.mean(), s=150, facecolor="white",
               edgecolor=COL[st], lw=2.2, marker=MK[st], zorder=5)
ax.scatter([], [], s=110, facecolor="white", edgecolor="#555", lw=2, label="true value (mean)")
ax.text(XMAX + 0.005, T_T, f"{T_T:.2f}", fontsize=8, color="#555", va="center", clip_on=False)
ax.text(T_RP, 1.115, f"{T_RP:.2f}", fontsize=8, color="#555", ha="center", clip_on=False)
ax.text(XMAX - 0.02, 0.03, "called over-producing", ha="right", fontsize=9,
        color=COL["over-producing"])
ax.text(0.02, T_T + 0.03, "called intact", fontsize=9, color=COL["intact"])
ax.text(XMAX - 0.02, T_T + 0.03, "called mate-limited", ha="right", fontsize=9,
        color=COL["mate-limited"])
ax.set_xlim(0, XMAX)
ax.set_ylim(0, 1.1)
ax.set_xlabel("Correlated paternity (mean of 8 mothers)\nfew fathers →")
ax.set_ylabel("Outcrossing, calibrated (mean of 8 mothers)\n← selfing")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig("../../figures_genomics/status_space.png", dpi=200)
print("wrote ../../figures_genomics/status_space.png;", len(d), "populations")
