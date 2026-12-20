"""Select the D1 mothers (germplasm IDs) for seed-pool DNA extraction, stage 1 of the pilot.

Intact model (P34) and mate-limited model (P36), Status_genomics.md § 7.2.

Inputs
  tables/step30_D_model_design_lab_sheet.tsv   the 91 D1 mothers (frozen, read only)
  tables/Pilot Study - Sheet1.csv              germination, first cohort (of 25 seeds)
  LEPA DB (read only, via load_mothers)        current seed counts per lot
  ../LEPA_bet-hedging/Raceme_rollout/results/6_plants.csv
                                               raceme tips per mother (photo scores of
                                               small and medium plants; read only,
                                               annotation, not used to choose mothers)

Rules
  seeds left   = DB seed count - 25 taken for D1 germination; a pool mother needs
                 at least NEED (50 = 2 sub-pools of 25 whole seeds)
  big pop      per season 4 mothers: 2 in the largest deme, 1 in each of the next
               two (demes ranked by fertile plants), as in § 7.2
  small pop    every D1 mother with enough seed (P36: 7, 4 + 3 by season); the
               pilot stays within the 91 D1 mothers (Sven, 2026-12-18), so no
               mothers from outside D1 are added
  within deme  the mothers with the most germinated seedlings (a full family for
               validation); ties broken at random (fixed seed); next 2 = backups
  phase        this list is for seed-pool DNA extraction only; seedlings of the
               same germplasm IDs (same families) are chosen in phase 2, with the
               second germination round; germination counts are kept for that

Output
  tables/genomics_pilot_D1_mothers.tsv  (germplasm IDs, deme, seeds, germination, racemes;
                                         no coordinates)
  raceme_read: countable = tips counted; mound = dense mound, tips a lower bound;
  not scored = not in the rollout (large plants, which are mounds in photos)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "Scripts"))
from step28_model_population_design import load_mothers  # noqa: E402
from srk_units import load_event_units  # noqa: E402

NEED = 50            # seeds per pool mother (2 x 25)
TAKEN = 25           # seeds already taken for D1 germination
SLOTS = (2, 1, 1)    # mothers in the 1st, 2nd and 3rd largest deme, per season
SEED = 2026

lab = pd.read_csv(ROOT / "tables/step30_D_model_design_lab_sheet.tsv", sep="\t")
germ = pd.read_csv(ROOT / "tables/Pilot Study - Sheet1.csv").dropna(subset=["germplasm"])
germ = germ.assign(germplasmID=germ.germplasm.astype(int))[
    ["germplasmID", "percival", "germinated_cohort_1"]]
m = load_mothers()
units = pd.concat([load_event_units(y)[["eventID", "populationID", "demeID", "deme_N_fertile"]]
                   .assign(year=y) for y in (2025, 2026)])
allm = m[m.cleaned == 1].merge(units, on="eventID")
db = allm[["occurrenceID", "seeds", "deme_N_fertile"]]

t = lab.merge(germ, on="germplasmID", how="left").merge(db, on="occurrenceID", how="left")
assert len(t) == 91 and t.germinated_cohort_1.notna().all() and t.seeds.notna().all()
t["seeds_left"] = (t.seeds - TAKEN).round().astype(int)
t["eligible"] = t.seeds_left >= NEED
rng = np.random.default_rng(SEED)
t["tiebreak"] = rng.random(len(t))
t["role_pilot"] = ""


def pick(g, n):
    """Most seedlings first, ties at random; returns (chosen, backups)."""
    g = g[g.eligible].sort_values(["germinated_cohort_1", "tiebreak"], ascending=False)
    return list(g.index[:n]), list(g.index[n:n + 2])


for pop, P in t.groupby("population"):
    small = P.groupby("year").size().max() <= 5
    for yr, S in P.groupby("year"):
        if small:
            t.loc[S.index[S.eligible], "role_pilot"] = "extract"
            continue
        demes = (S[S.eligible].groupby("demeID").deme_N_fertile.first()
                 .sort_values(ascending=False).index[:len(SLOTS)])
        for d, n in zip(demes, SLOTS):
            chosen, backup = pick(S[S.demeID == d], n)
            t.loc[chosen, "role_pilot"] = "extract"
            t.loc[backup, "role_pilot"] = "backup"

RACEMES = ROOT.parent / "LEPA_bet-hedging/Raceme_rollout/results/6_plants.csv"
if RACEMES.exists():
    r = pd.read_csv(RACEMES)[["occurrenceID", "tips", "mound"]]
    t = t.merge(r, on="occurrenceID", how="left")
    t["raceme_tips"] = t.tips.astype("Int64")
    t["raceme_read"] = np.select([t.tips.isna(), t.mound.fillna(False).astype(bool)],
                                 ["not scored", "mound"], "countable")
else:
    t["raceme_tips"], t["raceme_read"] = pd.NA, "not available"

t["envelope_after"] = np.where(t.role_pilot == "extract",
                               t.seeds_left - NEED, t.seeds_left)
out = (t[t.role_pilot != ""]
       .sort_values(["population", "year", "role_pilot", "deme_N_fertile", "germinated_cohort_1"],
                    ascending=[True, True, False, False, False])
       [["population", "year", "demeID", "deme_N_fertile", "germplasmID", "occurrenceID",
         "role_pilot", "germinated_cohort_1", "percival", "seeds_left", "envelope_after",
         "raceme_tips", "raceme_read"]])
out.to_csv(ROOT / "tables/genomics_pilot_D1_mothers.tsv", sep="\t", index=False)
print(out.to_string(index=False))
print("\nD1 mothers with >= %d seeds left: %d of %d" % (NEED, t.eligible.sum(), len(t)))
print(t.groupby(["population", "year"]).agg(mothers=("eligible", "size"),
      eligible=("eligible", "sum"), germ_mean=("germinated_cohort_1", "mean")).round(1).to_string())
