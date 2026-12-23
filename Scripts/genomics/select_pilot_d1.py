"""Select the D1 mothers (germplasm IDs) for seed-pool DNA extraction, stage 1 of the pilot.

Intact model (P34) and mate-limited model (P36), Status_genomics.md § 7.2.

Inputs
  tables/step30_D_model_design_lab_sheet.tsv   the 91 D1 mothers (frozen, read only)
  tables/Pilot Study - Sheet1.csv              germination, first cohort (of 25 seeds)
  tables/seed_fill_log.tsv                     seed fill seen per lot (Sven)
  LEPA DB (read only, via load_mothers)        current seed counts per lot
  LEPA DB vOccurrenceTraits (read only)        raceme tips per mother (first AI read of the
                                               photo scoring, protocols 1-2; small and
                                               medium plants; annotation only, not used
                                               to choose mothers)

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
  seed fill    tables/seed_fill_log.tsv (hand-entered observations): a lot with
               enough_filled = no (fewer than NEED filled seeds found) is excluded (an empty seed has no embryo,
               so a pool would carry only the mother's coat DNA); a lot with at least
               NEED filled seeds stays, and only filled seeds are pooled.
               An excluded D1 mother is replaced by a mother outside D1 of the
               same population and season with at least NEED + KEEP seeds (DB
               count), drawn at random (fixed seed): from the same deme if one is
               left, else from the season's other demes. The other candidates are
               backups. Lots the lab picked (pilot_choice = extract in the log;
               Peggy, 2026-12-23) come first as replacements, and any left over
               are added to their season. Replacements have no seedling family, and their seed fill
               must be checked before extraction (Sven, 2026-12-23)
  phase        this list is for seed-pool DNA extraction only; seedlings of the
               same germplasm IDs (same families) are chosen in phase 2, with the
               second germination round; germination counts are kept for that

Output
  tables/genomics_pilot_D1_mothers.tsv  (germplasm IDs, deme, seeds, germination, racemes;
                                         no coordinates)
  raceme_read: countable = tips counted; mound = branching class 3, tips a lower bound;
  not scored = not in the rollout (large plants, which are mounds in photos)
"""
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "Scripts"))
from project_paths import LEPA_DB  # noqa: E402
from step28_model_population_design import load_mothers  # noqa: E402
from srk_units import load_event_units  # noqa: E402

NEED = 50            # seeds per pool mother (2 x 25)
TAKEN = 25           # seeds already taken for D1 germination
SLOTS = (2, 1, 1)    # mothers in the 1st, 2nd and 3rd largest deme, per season
SEED = 2026
KEEP = 10            # seeds left in the envelope of a replacement mother
FILL = pd.read_csv(ROOT / "tables/seed_fill_log.tsv", sep="\t")
EXCLUDE = {int(r.germplasmID): f"seed fill: {r.observation} ({r.observed_by}, {r.logged_date})"
           for r in FILL[FILL.enough_filled == "no"].itertuples()}
LAB_PICK = set(FILL.loc[FILL.pilot_choice == "extract", "germplasmID"].astype(int))
FILLED = dict(zip(FILL.germplasmID, FILL.filled_found))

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
t["eligible"] = (t.seeds_left >= NEED) & ~t.germplasmID.isin(EXCLUDE)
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

# excluded mothers and their replacements (outside D1, same population and season)
t["in_D1"] = True
t["note"] = ""
used = set()
extra = []


def new_row(row, c, role, note):
    return dict(population=row.population, year=row.year, demeID=int(c.demeID),
                deme_N_fertile=c.deme_N_fertile, germplasmID=int(c.germplasmID),
                occurrenceID=int(c.occurrenceID), role_pilot=role, germinated_cohort_1=pd.NA,
                percival="", seeds_left=int(round(c.seeds)), in_D1=False, note=note)


for g, why in EXCLUDE.items():
    in_d1 = t.germplasmID == g
    if not in_d1.any():
        continue
    row = t[in_d1].iloc[0]
    t.loc[in_d1, ["role_pilot", "note"]] = ["excluded", why]
    pop = int(str(row.population).lstrip("P"))
    cand = allm[(allm.populationID == pop) & (allm.year == row.year)
                & ~allm.occurrenceID.isin(lab.occurrenceID) & ~allm.germplasmID.isin(EXCLUDE)
                & ~allm.germplasmID.isin(used) & (allm.seeds >= NEED + KEEP)]
    cand = cand.sample(frac=1, random_state=SEED)
    picked = cand[cand.germplasmID.isin(LAB_PICK)].sort_values("germplasmID")
    same = cand[cand.demeID == row.demeID]
    pool = picked if len(picked) else (same if len(same) else cand)
    if pool.empty:
        print(f"no replacement for {g}")
        continue
    c = pool.iloc[0]
    used.add(int(c.germplasmID))
    if len(picked):
        how = "picked by the lab, Peggy"
    else:
        how = "same deme" if len(same) else f"deme {int(row.demeID)} has no mother left"
    extra.append(new_row(row, c, "extract",
                         f"replaces {g}, {how}; not in D1, no seedling family"))

# lab picks not used as replacements join their season
for g in sorted(LAB_PICK - used - set(t.germplasmID)):
    c = allm[allm.germplasmID == g].iloc[0]
    row = t[(t.population == "P%d" % c.populationID) & (t.year == c.year)].iloc[0]
    used.add(g)
    extra.append(new_row(row, c, "extract", "added, picked by the lab (Peggy); not in D1, "
                                            "no seedling family"))

# excluded mothers from outside D1, and the remaining candidates as backups
for g, why in EXCLUDE.items():
    if g in set(t.germplasmID):
        continue
    c = allm[allm.germplasmID == g].iloc[0]
    row = t[(t.population == "P%d" % c.populationID) & (t.year == c.year)].iloc[0]
    extra.append(new_row(row, c, "excluded", why))
for (pop, yr) in {(int(str(r.population).lstrip("P")), r.year)
                  for _, r in t[t.role_pilot == "excluded"].iterrows()}:
    row = t[(t.population == "P%d" % pop) & (t.year == yr)].iloc[0]
    rest = allm[(allm.populationID == pop) & (allm.year == yr)
                & ~allm.occurrenceID.isin(lab.occurrenceID) & ~allm.germplasmID.isin(EXCLUDE)
                & ~allm.germplasmID.isin(used) & (allm.seeds >= NEED + KEEP)]
    for _, c in rest.sample(frac=1, random_state=SEED).iterrows():
        extra.append(new_row(row, c, "backup", "not in D1; check seed fill"))
t = pd.concat([t, pd.DataFrame(extra)], ignore_index=True)

con = sqlite3.connect(f"file:{LEPA_DB}?mode=ro", uri=True)
r = pd.read_sql("SELECT occurrenceID, nRacemeTips AS tips, branchingClass AS branching "
                "FROM vOccurrenceTraits", con)
con.close()
t = t.merge(r, on="occurrenceID", how="left")
t["raceme_tips"] = t.tips.astype("Int64")
t["raceme_read"] = np.select([t.tips.isna(), t.branching == 3], ["not scored", "mound"], "countable")

t["filled_found"] = t.germplasmID.map(FILLED).astype("Int64")
t["envelope_after"] = np.where(t.role_pilot == "extract",
                               t.seeds_left - NEED, t.seeds_left)
out = (t[t.role_pilot != ""]
       .sort_values(["population", "year", "role_pilot", "deme_N_fertile", "germinated_cohort_1"],
                    ascending=[True, True, False, False, False])
       [["population", "year", "demeID", "deme_N_fertile", "germplasmID", "occurrenceID",
         "role_pilot", "germinated_cohort_1", "percival", "seeds_left", "envelope_after",
         "raceme_tips", "raceme_read", "filled_found", "in_D1", "note"]])
out.to_csv(ROOT / "tables/genomics_pilot_D1_mothers.tsv", sep="\t", index=False)
print(out.to_string(index=False))
print("\nD1 mothers with >= %d seeds left: %d of %d" % (NEED, t.eligible.sum(), len(t)))
print(t.groupby(["population", "year"]).agg(mothers=("eligible", "size"),
      eligible=("eligible", "sum"), germ_mean=("germinated_cohort_1", "mean")).round(1).to_string())
