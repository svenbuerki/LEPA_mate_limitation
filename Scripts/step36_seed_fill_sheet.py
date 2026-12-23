"""Step 36 — lab sheet for counting filled and empty seeds in the D1 lots.

Every D1 lot (91 mothers of P34 and P36), plus the P36 lots outside D1 (the
pilot replacements and backups, and the other mothers of both seasons), so that
seed fill can be compared between the two populations, between seasons and
between slick spots (eventID) within a population.

Why: in the mate-limited P36 most seeds of several lots are empty (full seed
coat, no embryo; tables/seed_fill_log.tsv), so germination counts mix dormancy
with seed failure. The working hypothesis (Sven, 2026-12-23) is a local shift to
self-compatibility with selfed embryos aborting; drought or heat during seed fill
would instead touch P34 too and all slick spots alike.

Protocol (on the sheet)
  count      n_to_inspect seeds per lot (50, or all seeds left if fewer), drawn
             without looking, from the envelope
  method     non-destructive first (light table or X-ray: filled = opaque embryo),
             so counted seeds stay usable; cut-test 5 of the seeds called filled
             and 5 called empty in each of the first 10 lots to check the calls
  classes    filled / empty (full coat, no embryo) / damaged (hole, eaten, moldy)
  blind      the sheet carries no germination or status; counters should not
             look them up
  results    copied into tables/seed_fill_log.tsv (one row per lot)

Priority
  1  every P36 lot (D1 and not)
  2  P34 lots in the genomics pilot (extract or backup)
  3  the other P34 lots

Output
  tables/step36_seed_fill_lab_sheet.tsv  (IDs, deme, slick spot event; no coordinates)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "Scripts"))
from step28_model_population_design import load_mothers  # noqa: E402
from srk_units import load_event_units  # noqa: E402

N_COUNT = 50          # seeds inspected per lot
TAKEN = 25            # seeds already taken from D1 lots for germination

lab = pd.read_csv(ROOT / "tables/step30_D_model_design_lab_sheet.tsv", sep="\t")
pilot = pd.read_csv(ROOT / "tables/genomics_pilot_D1_mothers.tsv", sep="\t")
units = pd.concat([load_event_units(y)[["eventID", "populationID", "demeID"]].assign(year=y)
                   for y in (2025, 2026)])
m = load_mothers().merge(units, on="eventID")
m = m[(m.cleaned == 1) & m.germplasmID.notna()]

d1 = m[m.occurrenceID.isin(lab.occurrenceID)]
p36 = m[(m.populationID == 36) & ~m.occurrenceID.isin(lab.occurrenceID)]
t = pd.concat([d1.assign(in_D1="yes"), p36.assign(in_D1="no")], ignore_index=True)
assert (t.in_D1 == "yes").sum() == 91

t["germplasmID"] = t.germplasmID.astype(int)
t["population"] = "P" + t.populationID.astype(int).astype(str)
t["seeds_est"] = np.where(t.in_D1 == "yes", t.seeds - TAKEN, t.seeds).round().astype(int)
t["n_to_inspect"] = np.minimum(N_COUNT, t.seeds_est).clip(lower=0)
in_pilot = set(pilot.loc[pilot.role_pilot.isin(["extract", "backup"]), "germplasmID"])
t["priority"] = np.select([t.populationID == 36, t.germplasmID.isin(in_pilot)], [1, 2], 3)
for c in ["n_inspected", "n_filled", "n_empty", "n_damaged", "method", "date", "observer",
          "remarks"]:
    t[c] = ""

out = (t.sort_values(["priority", "population", "year", "demeID", "eventID", "germplasmID"])
       [["priority", "population", "year", "demeID", "eventID", "germplasmID", "occurrenceID",
         "in_D1", "seeds_est", "n_to_inspect", "n_inspected", "n_filled", "n_empty",
         "n_damaged", "method", "date", "observer", "remarks"]])
out.to_csv(ROOT / "tables/step36_seed_fill_lab_sheet.tsv", sep="\t", index=False)
print(out.groupby(["priority", "population", "year"]).agg(
    lots=("germplasmID", "size"), slick_spots=("eventID", "nunique"),
    seeds_to_inspect=("n_to_inspect", "sum")).to_string())
print("total lots", len(out), "seeds to inspect", out.n_to_inspect.sum())
