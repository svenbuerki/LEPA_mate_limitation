"""Step 35 — D1 germination by germplasm ID (91 mothers of P34 and P36).

First germination cohort (25 seeds per mother) from tables/Pilot Study - Sheet1.csv,
joined per germplasm ID to the mother's deme, seed lot, seed set for size, raceme
class (step 34) and role in the genomics pilot.

Columns
  germinated_of_25   seeds germinated after the first temperature ramp (first cohort,
                     germinated_cohort_1); the seedlings went to the greenhouse and the
                     ungerminated seeds got a second cold stratification (not yet
                     counted); count_11_30 = the earlier
                     count of 11/30, which is not always lower (check with the lab)
  low_for_population binomial probability of so few germinated, at the mean rate of
                     the mother's population and season; "low" if < 0.01
  seed_for_size      observed / expected seed for crown width (pooled log-log curve
                     over all cleaned mothers of both seasons, with a 2026 offset;
                     a simple version of step 13). DB seed numbers come from lot
                     weight at 0.425 mg per seed, so empty seeds lower them too
  seed_fill          what is known of the seeds, from tables/seed_fill_log.tsv, else
                     "not checked". Low germination alone does not separate dormant,
                     dead and empty seeds

Output
  tables/step35_D1_germination_by_mother.tsv  (no coordinates)
  figures/step35_D1_germination.png (+ .pdf)   germination per germplasm ID, by
                                               population and season
"""
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "Scripts"))
from project_paths import LEPA_DB  # noqa: E402
from step28_model_population_design import load_mothers  # noqa: E402
from srk_units import load_event_units  # noqa: E402

FILL = pd.read_csv(ROOT / "tables/seed_fill_log.tsv", sep="\t")
SEED_FILL = {int(r.germplasmID): f"{r.observation} ({r.observed_by}, {r.logged_date})"
             for r in FILL.itertuples()}

lab = pd.read_csv(ROOT / "tables/step30_D_model_design_lab_sheet.tsv", sep="\t")
germ = pd.read_csv(ROOT / "tables/Pilot Study - Sheet1.csv").dropna(subset=["germplasm"])
germ["germplasmID"] = germ.germplasm.astype(int)
racemes = pd.read_csv(ROOT / "tables/step34_D1_raceme_classes.tsv", sep="\t")
pilot = pd.read_csv(ROOT / "tables/genomics_pilot_D1_mothers.tsv", sep="\t")

con = sqlite3.connect(f"file:{LEPA_DB}?mode=ro", uri=True)
crown = pd.read_sql("SELECT occurrenceID, occurrenceCrownSize AS crown_cm FROM vOccurrenceTraits", con)
weight = pd.read_sql("SELECT germplasmID, germplasmWeight AS lot_weight_g FROM Germplasm", con)
con.close()

units = pd.concat([load_event_units(y)[["eventID", "populationID", "demeID", "deme_N_fertile"]]
                   .assign(year=y) for y in (2025, 2026)])
m = (load_mothers().drop(columns=["germplasmID"]).merge(units, on="eventID")
     .merge(crown, on="occurrenceID", how="left"))

# seed for size: pooled log-log curve with a 2026 offset, all cleaned mothers
a = m[(m.cleaned == 1) & (m.seeds > 0) & (m.crown_cm > 0)].copy()
X = np.column_stack([np.ones(len(a)), np.log10(a.crown_cm), (a.year == 2026).astype(float)])
b, *_ = np.linalg.lstsq(X, np.log10(a.seeds), rcond=None)
a["seed_for_size"] = 10 ** (np.log10(a.seeds) - X @ b)

d = (lab[["germplasmID", "occurrenceID"]]
     .merge(germ[["germplasmID", "germinated_cohort_1", "germ_11_30", "percival"]], on="germplasmID")
     .merge(a[["occurrenceID", "populationID", "year", "demeID", "deme_N_fertile", "seeds",
               "crown_cm", "seed_for_size"]], on="occurrenceID", how="left")
     .merge(weight, on="germplasmID", how="left")
     .merge(racemes[["germplasmID", "raceme_class"]], on="germplasmID", how="left")
     .merge(pilot[["germplasmID", "role_pilot"]], on="germplasmID", how="left"))
assert len(d) == 91 and d.populationID.notna().all()

d["germinated_of_25"] = d.germinated_cohort_1.astype(int)
rate = d.groupby(["populationID", "year"]).germinated_of_25.transform("mean") / 25
d["p_low"] = stats.binom.cdf(d.germinated_of_25, 25, rate)
d["low_for_population"] = np.where(d.p_low < 0.01, "low", "")
d["seed_fill"] = d.germplasmID.map(SEED_FILL).fillna("not checked")
d["population"] = "P" + d.populationID.astype(int).astype(str)
d["genomics_pilot"] = d.role_pilot.fillna("")

out = (d.sort_values(["population", "year", "germinated_of_25"])
       [["population", "year", "demeID", "deme_N_fertile", "germplasmID", "occurrenceID",
         "germinated_of_25", "germ_11_30", "percival", "p_low", "low_for_population",
         "seeds", "lot_weight_g", "crown_cm", "seed_for_size", "raceme_class", "seed_fill",
         "genomics_pilot"]]
       .rename(columns={"germ_11_30": "count_11_30", "percival": "chamber"}))
out["p_low"] = out.p_low.round(5)
out["seeds"] = out.seeds.round()
out["seed_for_size"] = out.seed_for_size.round(2)
out.to_csv(ROOT / "tables/step35_D1_germination_by_mother.tsv", sep="\t", index=False)

print(f"seed ~ crown slope {b[1]:.2f}, 2026 offset {b[2]:+.2f} (log10), n = {len(a)}")
print(out.groupby(["population", "year"]).agg(
    mothers=("germinated_of_25", "size"), mean=("germinated_of_25", "mean"),
    median=("germinated_of_25", "median"), at_most_5=("germinated_of_25", lambda x: (x <= 5).sum()),
    low=("low_for_population", lambda x: (x == "low").sum())).round(1).to_string())
for y in (2025, 2026):
    s = out[(out.year == y) & (out.population == "P34")]
    r, p = stats.spearmanr(s.seed_for_size, s.germinated_of_25)
    print(f"P34 {y}: germination vs seed for size, Spearman rho {r:+.2f} (p = {p:.3f})")


# ---------------------------------------------------------------- figure
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

INTACT, MATE_LIM = "#2E7D32", "#F57C00"     # traffic-light type colors (restoration_cartoon)
INK, MUTED, GRID = "#222222", "#666666", "#E6E6E6"
GROUPS = [("P34", 2025), ("P34", 2026), ("P36", 2025), ("P36", 2026)]
XPOS = [0, 1, 2.4, 3.4]
EMPTY = set(FILL.loc[FILL.enough_filled.eq("no") | FILL.empty_share.notna()
                     | FILL.observation.str.contains("empty"), "germplasmID"].astype(int))

fig, ax = plt.subplots(figsize=(8.2, 5.2), dpi=200)
rng = np.random.default_rng(7)
for (pop, yr), x0 in zip(GROUPS, XPOS):
    g = out[(out.population == pop) & (out.year == yr)].copy()
    col = INTACT if pop == "P34" else MATE_LIM
    pct = g.germinated_of_25 / 25 * 100
    # spread dots of equal value side by side (deterministic beeswarm)
    offs = np.zeros(len(g))
    for v, idx in pd.Series(range(len(g)), index=pct.values).groupby(level=0):
        k = len(idx)
        offs[idx.values] = (np.arange(k) - (k - 1) / 2) * 0.055
    xs = x0 + offs
    empty = g.germplasmID.isin(EMPTY).values
    ax.scatter(xs[~empty], pct.values[~empty], s=46, color=col, edgecolor="white", lw=1.0, zorder=3)
    ax.scatter(xs[empty], pct.values[empty], s=46, facecolor="white", edgecolor=col, lw=1.8,
               zorder=3)
    med = pct.median()
    ax.plot([x0 - 0.3, x0 + 0.3], [med, med], color=INK, lw=1.6, zorder=4)
    ax.text(x0 + 0.33, med, f"median {med:.0f} %", va="center", ha="left", fontsize=7.5,
            color=MUTED)
    # direct labels: every P36 mother; P34 mothers with at most 1 of 25
    lab_rows = g if pop == "P36" else g[g.germinated_of_25 <= 1]
    pos = {r: i for i, r in enumerate(g.index)}
    for v, rows in lab_rows.groupby("germinated_of_25"):       # one label per value
        ii = [pos[r] for r in rows.index]
        ax.annotate(", ".join(str(x) for x in sorted(rows.germplasmID)),
                    (min(xs[ii]), v / 25 * 100), xytext=(-6, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=7, color=INK, zorder=5,
                    bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"))
    ax.text(x0, -12.5, f"{yr}\n{len(g)} mothers", ha="center", va="top", fontsize=8.5,
            color=INK)

for x, lab_, col in ((0.5, "Intact model, P34 (EO18)", INTACT),
                     (2.9, "Mate-limited model, P36 (EO25-B)", MATE_LIM)):
    ax.text(x, -24, lab_, ha="center", va="top", fontsize=9.5, color=INK, fontweight="bold")
ax.set_xlim(-0.6, 4.1)
ax.set_ylim(-3, 100)
ax.set_xticks([])
ax.set_ylabel("Seeds germinated after the first\ntemperature ramp (% of 25)", fontsize=9, color=INK)
ax.set_yticks(range(0, 101, 20))
ax.tick_params(axis="y", labelsize=8, colors=MUTED)
ax.grid(axis="y", color=GRID, lw=0.8, zorder=0)
ax.axvline(1.7, color=GRID, lw=1)
for sp in ("top", "right", "bottom"):
    ax.spines[sp].set_visible(False)
ax.spines["left"].set_color(GRID)
handles = [Line2D([], [], ls="", marker="o", ms=7, color=INTACT, mec="white", label="P34 mother"),
           Line2D([], [], ls="", marker="o", ms=7, color=MATE_LIM, mec="white", label="P36 mother"),
           Line2D([], [], ls="", marker="o", ms=7, mfc="white", mec=MUTED, mew=1.8,
                  label="most seeds empty (seed-fill log)"),
           Line2D([], [], color=INK, lw=1.6, label="median")]
ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.13), ncol=4, frameon=False,
          fontsize=8, handletextpad=0.4, columnspacing=1.2)
fig.subplots_adjust(bottom=0.2, top=0.88, left=0.09, right=0.97)
for ext in ("png", "pdf"):
    fig.savefig(ROOT / f"figures/step35_D1_germination.{ext}", bbox_inches="tight")
plt.close(fig)
