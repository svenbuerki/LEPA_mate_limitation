"""sim_mothers_summary.py — summarize sim_mothers.tsv: for each deme structure,
status and deme differentiation, the 90 % range of the population estimate's
error against the number of mothers, and the smallest number of mothers that
brings it within the target:
  He (genome-wide diversity): within +/- 5 % of the truth
  t (outcrossing): within +/- 0.10, after removing the low-depth bias (calibrated
    in the pilot with single seedlings; bias = mean error at 20 mothers)
  rp (correlated paternity): within +/- 0.10 (half the intact / mate-limited gap)
  python sim_mothers_summary.py [results.tsv] [figure.png] [needed.tsv]
Defaults: sim_mothers.tsv -> sim_mothers.png, sim_mothers_needed.tsv (run from
Scripts/genomics). For the 2 x 10-seed refits (refit.py), pass the results file.
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sys

COL = {"intact": "#2E7D32", "mate-limited": "#F57C00", "over-producing": "#C62828"}
MK = {"intact": "o", "mate-limited": "s", "over-producing": "^"}
TARGET = {"He": 5.0, "t": 0.10, "rp": 0.10}
LABEL = {"He": "Diversity (He)\nerror, % of truth", "t": "Outcrossing\nerror (bias removed)",
         "rp": "Correlated paternity\nerror"}

ARGS = sys.argv[1:] + [None] * 3
IN = ARGS[0] or "sim_mothers.tsv"
FIG = ARGS[1] or "sim_mothers.png"
NEED = ARGS[2] or "sim_mothers_needed.tsv"
d = pd.read_csv(IN, sep="\t")
d["He"] = 100 * (d.He_hat / d.He_true - 1)
d["t"] = d.t_hat - d.t_true
d["rp"] = d.rp_hat - d.rp_true
keys = ["struct", "status", "f_deme"]
top = d.groupby(keys)["m"].transform("max")              # 20, or all plants if fewer
bias = d[d.m == top].groupby(keys)["t"].mean().rename("t_bias")
d = d.join(bias, on=keys)
d["t"] -= d["t_bias"]

q = d.groupby(keys + ["m"])[["He", "t", "rp"]].quantile([0.05, 0.95]).unstack()
rows = []
for k, g in q.groupby(level=[0, 1, 2]):
    r = dict(zip(keys, k))
    for v, tgt in TARGET.items():
        ok = [m for m, row in g.droplevel([0, 1, 2]).iterrows()
              if abs(row[(v, 0.05)]) <= tgt and abs(row[(v, 0.95)]) <= tgt]
        r[f"m_{v}"] = min(ok) if ok else ">" + str(int(g.index.get_level_values(3).max()))
    rows.append(r)
need = pd.DataFrame(rows)
sizes = d.groupby("struct")[["N", "demes"]].first()
need = need.join(sizes, on="struct").sort_values(["N", "status", "f_deme"])
need.to_csv(NEED, sep="\t", index=False)
print(need.to_string(index=False))

order = sizes.sort_values("N").index.tolist()
fig, axes = plt.subplots(3, len(order), figsize=(2.6 * len(order), 7.2), sharex=True, sharey="row")
FD = 0.10                                                  # stronger deme differentiation
for j, s in enumerate(order):
    for i, v in enumerate(["He", "t", "rp"]):
        ax = axes[i, j]
        ax.axhspan(-TARGET[v], TARGET[v], color="#EEEEEE", zorder=0, lw=0)
        ax.axhline(0, color="#999", lw=0.8)
        for st in COL:
            g = q.loc[(s, st, FD)]
            m = g.index.values
            ax.fill_between(m, g[(v, 0.05)], g[(v, 0.95)], color=COL[st], alpha=0.12, lw=0)
            for lev in (0.05, 0.95):
                ax.plot(m, g[(v, lev)], color=COL[st], lw=1.6, marker=MK[st], ms=4,
                        label=st if (lev == 0.05 and i == 0 and j == 0) else None)
        ax.spines[["top", "right"]].set_visible(False)
        if i == 0:
            n, k = sizes.loc[s]
            ax.set_title(f"{s.split('_')[0]}-like\n{n} plants, {k} deme{'s' if k > 1 else ''}",
                         fontsize=10)
        if j == 0:
            ax.set_ylabel(LABEL[v], fontsize=9)
        if i == 2:
            ax.set_xlabel("Mothers sampled")
            ax.set_xticks([4, 8, 12, 16, 20])
axes[0, 0].set_ylim(-20, 20)
axes[1, 0].set_ylim(-0.3, 0.3)
axes[2, 0].set_ylim(-0.3, 0.4)
fig.legend(loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig(FIG, dpi=200)
print(f"wrote {FIG}, {NEED}")
