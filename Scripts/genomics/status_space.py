"""status_space.py — how H1 - H3 show up across populations: each simulated population
(refit.py output, 8 mothers, one subsample) as its mean correlated paternity (x) and
mean outcrossing (y), colored by true status, with the status thresholds of
status_calls.py and the true values.

  python status_space.py [results.tsv] [threshold_t] [threshold_rp]
Default: the design run (2 x 10 seeds, 2.5 Gbp, theta estimated), thresholds 0.60 / 0.35.
Output: ../../figures_genomics/status_space.png (run from Scripts/genomics).
"""
import os
import sys

import matplotlib.pyplot as plt
import pandas as pd

IN = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser(
    "~/Documents/Current_projects/LEPA_genomics_skims/sims/results/s10_meas_ml.tsv")
T_T = float(sys.argv[2]) if len(sys.argv) > 2 else 0.60
T_RP = float(sys.argv[3]) if len(sys.argv) > 3 else 0.35
COL = {"intact": "#2E7D32", "mate-limited": "#F57C00", "over-producing": "#C62828"}
MK = {"intact": "o", "mate-limited": "s", "over-producing": "^"}
LAB = {"intact": "H1: intact", "mate-limited": "H2: mate-limited",
       "over-producing": "H3: over-producing (selfing)"}

d = pd.read_csv(IN, sep="\t")
d = d[(d.m == 8) & (d["sub"] == 0)]

fig, ax = plt.subplots(figsize=(6.4, 6.0))
# status regions (the calling rule)
ax.axhspan(0, T_T, color=COL["over-producing"], alpha=0.06, lw=0)
ax.fill_between([0, T_RP], T_T, 1.02, color=COL["intact"], alpha=0.06, lw=0)
ax.fill_between([T_RP, 0.85], T_T, 1.02, color=COL["mate-limited"], alpha=0.06, lw=0)
ax.axhline(T_T, color="#777", lw=1, ls="--")
ax.plot([T_RP, T_RP], [T_T, 1.02], color="#777", lw=1, ls="--")
for st in COL:
    g = d[d.status == st]
    ax.scatter(g.rp_hat, g.t_hat, s=18, color=COL[st], marker=MK[st], alpha=0.55,
               edgecolor="none", label=f"{LAB[st]}: estimated")
    ax.scatter(g.rp_true.mean(), g.t_true.mean(), s=150, facecolor="white",
               edgecolor=COL[st], lw=2.2, marker=MK[st], zorder=5)
ax.scatter([], [], s=110, facecolor="white", edgecolor="#555", lw=2, label="true value (mean)")
ax.text(0.855, T_T, f"{T_T:.2f}", fontsize=8, color="#555", va="center", clip_on=False)
ax.text(T_RP, 1.035, f"{T_RP:.2f}", fontsize=8, color="#555", ha="center", clip_on=False)
ax.text(0.83, 0.03, "called over-producing", ha="right", fontsize=9, color=COL["over-producing"])
ax.text(0.02, 0.66, "called intact", fontsize=9, color=COL["intact"])
ax.text(0.83, 0.66, "called mate-limited", ha="right", fontsize=9, color=COL["mate-limited"])
ax.set_xlim(0, 0.85)
ax.set_ylim(0, 1.02)
ax.set_xlabel("Correlated paternity (mean of 8 mothers)\nfew fathers →")
ax.set_ylabel("Outcrossing (mean of 8 mothers)\n← selfing")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=8)
fig.tight_layout()
fig.savefig("../../figures_genomics/status_space.png", dpi=200)
print("wrote ../../figures_genomics/status_space.png;", len(d), "populations")
