"""grid_calls.py — status calls across the whole range from intact to self-compatible
(sim_grid.py + refit.py). One row per population (8 mothers).

True status (from the simulated truth of each population):
  over-producing (self-compatible)  outcrossing t < T_TRUE_T (at least 25 % of seeds selfed)
  mate-limited                      otherwise, correlated paternity rp > T_TRUE_RP
  intact                            otherwise
Estimated status: the same rule on the estimates, after two steps learned on the
other replicates only (leave-one-replicate-out), so no population is scored with
anything fitted on itself:
  1. calibration of outcrossing with correlated paternity (the raw estimate reads low
     when a mother has few fathers):
       t_cal = a + b t_hat + c rp_hat + d t_hat rp_hat    (least squares on t_true)
  2. thresholds on (t_cal, rp_hat) chosen to maximize correct calls.
Default input: theta fixed at the deme differentiation (0.02), not estimated in the fit
(the fitted theta is confounded with selfing).

  python grid_calls.py [results.tsv] [figure.png]
Output: ../../figures_genomics/grid_calls.png and a summary on stdout.
"""
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

IN = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser(
    "~/Documents/Current_projects/LEPA_genomics_skims/sims/results/grid_whole67_s25_th0.02.tsv")
FIG = sys.argv[2] if len(sys.argv) > 2 else "../../figures_genomics/grid_calls.png"
T_TRUE_T, T_TRUE_RP = 0.75, 0.30
COL = {"intact": "#2E7D32", "mate-limited": "#F57C00", "over-producing": "#C62828"}
SHORT = {"intact": "I", "mate-limited": "ML", "over-producing": "SC"}

d = pd.read_csv(IN, sep="\t")
d = d[d.m == d.groupby(["status", "rep"]).m.transform("max")].copy()   # all 8 mothers
d["selfing"] = d.status.str.extract(r"s(\d+)-")[0].astype(int)
d["k"] = d.status.str.extract(r"-k(\d+)")[0].astype(int)


def rule(t, rp, tt, trp):
    return np.where(t < tt, "over-producing", np.where(rp > trp, "mate-limited", "intact"))


d["truth"] = rule(d.t_true, d.rp_true, T_TRUE_T, T_TRUE_RP)
d["rp_hat"] = d.rp_hat.fillna(1.0)          # no foreign alleles shared: one father


def design(x):
    return np.column_stack([np.ones(len(x)), x.t_hat, x.rp_hat, x.t_hat * x.rp_hat])


d["t_cal"] = np.nan
for r in sorted(d.rep.unique()):
    tr, m = d[d.rep != r], d.rep == r
    beta = np.linalg.lstsq(design(tr), tr.t_true, rcond=None)[0]
    d.loc[m, "t_cal"] = design(d[m]) @ beta
grid_t = np.arange(0.30, 0.96, 0.01)
grid_rp = np.arange(0.10, 0.61, 0.01)


def loro(tcol):
    """Leave-one-replicate-out thresholds on (tcol, rp_hat); returns calls, thresholds."""
    calls, chosen = pd.Series("", index=d.index), []
    for r in sorted(d.rep.unique()):
        tr = d[d.rep != r]
        best = max(((tt, trp) for tt in grid_t for trp in grid_rp),
                   key=lambda th: (rule(tr[tcol], tr.rp_hat, *th) == tr.truth).mean())
        chosen.append(best)
        m = d.rep == r
        calls[m] = rule(d[tcol][m], d.rp_hat[m], *best)
    return calls, chosen


raw, _ = loro("t_hat")
print(f"without calibration: {100 * (raw == d.truth).mean():.1f} % correct")
d["call"], chosen = loro("t_cal")
d["ok"] = d.call == d.truth
print("thresholds (calibrated outcrossing, correlated paternity) per left-out replicate:",
      [(round(a, 2), round(b, 2)) for a, b in chosen])
print(f"with calibration: {100 * d.ok.mean():.1f} % correct of {len(d)} populations")
print(pd.crosstab(d.truth, d.call, margins=True))
print("% correct by selfing:", (100 * d.groupby("selfing").ok.mean()).round(0).to_dict())
far = ~d.selfing.isin([20, 30])
print(f"away from the 20-30 % selfing boundary: {100 * d.ok[far].mean():.1f} %")

# figure: rows = selfing, columns = fathers
cells = d.groupby(["selfing", "k"]).agg(t_hat=("t_cal", "mean"), t_true=("t_true", "mean"),
                                        rp_hat=("rp_hat", "mean"), rp_true=("rp_true", "mean"),
                                        ok=("ok", "mean"),
                                        truth=("truth", lambda s: s.mode()[0]))
S = sorted(d.selfing.unique())[::-1]
K = sorted(d.k.unique())
fathers = [(lambda x: f"{x:.1f}" if x < 3 else f"{x:.0f}")(1 / cells.loc[(S[-1], k), "rp_true"])
           for k in K]                                                   # effective fathers

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.9))
panels = [("t_hat", "t_true", "Outcrossing, calibrated: estimated (true)", "Greens", (0, 1)),
          ("rp_hat", "rp_true", "Correlated paternity: estimated (true)", "Oranges", (0, 0.8))]
for ax, (v, vt, title, cmap, lim) in zip(axes[:2], panels):
    M = np.array([[cells.loc[(s, k), v] for k in K] for s in S])
    T = np.array([[cells.loc[(s, k), vt] for k in K] for s in S])
    ax.imshow(M, cmap=cmap, vmin=lim[0], vmax=lim[1], aspect="auto")
    for i in range(len(S)):
        for j in range(len(K)):
            dark = (M[i, j] - lim[0]) / (lim[1] - lim[0]) > 0.6
            ax.text(j, i, f"{M[i, j]:.2f}\n({T[i, j]:.2f})", ha="center", va="center",
                    fontsize=7, color="white" if dark else "#222")
    ax.set_title(title, fontsize=10)
ax = axes[2]
OK = np.array([[cells.loc[(s, k), "ok"] for k in K] for s in S])
TR = [[cells.loc[(s, k), "truth"] for k in K] for s in S]
for i in range(len(S)):
    for j in range(len(K)):
        ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, color=COL[TR[i][j]],
                                   alpha=0.15 + 0.6 * OK[i, j], lw=0))
        ax.text(j, i, f"{SHORT[TR[i][j]]}\n{100 * OK[i, j]:.0f} %", ha="center", va="center",
                fontsize=7.5, color="#222")
ax.set_xlim(-0.5, len(K) - 0.5)
ax.set_ylim(len(S) - 0.5, -0.5)
ax.set_title("True status and % called correctly\n(darker = more correct)", fontsize=10)
for ax in axes:
    ax.set_xticks(range(len(K)), fathers)
    ax.set_yticks(range(len(S)), [f"{s} %" for s in S])
    ax.set_xlabel("Effective fathers per mother")
axes[0].set_ylabel("Seeds selfed (mean)")
fig.tight_layout()
fig.savefig(FIG, dpi=200)
print("wrote", FIG)
