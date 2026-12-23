"""Step 34 — classify the 91 D1 mothers into low / medium / high raceme number.

Raceme tips per mother come from the photo scoring of the companion project
LEPA_bet-hedging, now in the LEPA database (InflorescencePhenotyping, first
AI read, via vOccurrenceTraits; read only). Protocols 1 (pilot v1.0) and
2 (rollout v1.1), PHENOTYPE_RACEME_PROTOCOL.md in SQL_DB/Multimedia_pipeline.

Rules
  reference    all scored mothers of the D1 pair (P34 + P36), one season at a
               time: 2026 counts run about 1.7x higher for size (scoring, not
               plants), so cut-offs are set within each season
  cut-offs     terciles of tip counts in that reference, rounded: low <= LOW,
               medium <= HIGH, high above
  countable    branching class 1-2: class from the count ("count")
  mound        branching class 3: the count is a lower bound, so a mound whose
               count is already high is high ("count"); otherwise it is at least
               the class of its count ("lower bound": medium-or-high, or
               low-or-more), resolved later by a human or field count
  capped       tipsCapped = 1 (more than 40 tips): high
  large        not scored (large plants were left out of the photo rollout):
               high "by size". Every scored plant with crown >= 20 cm is high
               in 2026 (median 40 tips) and in 2025 (27 - 40 tips); unscored
               D1 large plants have crowns of 19 - 50 cm. To confirm by a
               human or field count
  validation   AI reads, not yet validated against a human set: provisional

Output
  tables/step34_D1_raceme_classes.tsv  (germplasm and occurrence IDs, crown, tips,
                                        class, basis; no coordinates)
"""
import sqlite3
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "Scripts"))
from project_paths import LEPA_DB  # noqa: E402
from step28_model_population_design import load_mothers  # noqa: E402
from srk_units import load_event_units  # noqa: E402

CLASSES = ["low", "medium", "high"]

con = sqlite3.connect(f"file:{LEPA_DB}?mode=ro", uri=True)
tr = pd.read_sql("""SELECT occurrenceID, occurrenceSizeClass AS sizeClass,
                           occurrenceCrownSize AS crown_cm, nRacemeTips AS tips,
                           tipsCapped AS capped, branchingClass AS branching
                    FROM vOccurrenceTraits""", con)
con.close()

lab = pd.read_csv(ROOT / "tables/step30_D_model_design_lab_sheet.tsv", sep="\t")
units = pd.concat([load_event_units(y)[["eventID", "populationID", "demeID"]].assign(year=y)
                   for y in (2025, 2026)])
pair = (load_mothers().merge(units, on="eventID")
        .query("populationID in [34, 36]").merge(tr, on="occurrenceID", how="left"))

# season cut-offs from every scored mother of the pair
cuts = {}
for y, g in pair[pair.tips.notna()].groupby("year"):
    lo, hi = np.round(np.quantile(g.tips, [1 / 3, 2 / 3]))
    cuts[y] = (int(lo), int(hi), len(g))


def cls_of(tips, y):
    lo, hi, _ = cuts[y]
    return 0 if tips <= lo else (1 if tips <= hi else 2)


def classify(r):
    if pd.isna(r.tips):
        return "high", "by size (large, not scored)"
    k = cls_of(r.tips, r.year)
    if r.capped == 1:
        return "high", "count (> 40, capped)"
    if r.branching == 3 and k < 2:
        return CLASSES[k] + " or more", "lower bound (mound)"
    return CLASSES[k], "count" + (" (mound)" if r.branching == 3 else "")


d1 = lab[["germplasmID", "occurrenceID"]].merge(
    pair.drop(columns=["germplasmID"], errors="ignore"), on="occurrenceID", how="left")
assert len(d1) == 91 and d1.year.notna().all()
d1[["raceme_class", "basis"]] = d1.apply(lambda r: pd.Series(classify(r)), axis=1)
d1["population"] = "P" + d1.populationID.astype(int).astype(str)
d1["tips"] = d1.tips.astype("Int64")
d1["cutoffs"] = d1.year.map(lambda y: "low <= %d, medium <= %d, high > %d" % (cuts[y][0], cuts[y][1], cuts[y][1]))
out = (d1.sort_values(["population", "year", "germplasmID"])
       [["population", "year", "demeID", "germplasmID", "occurrenceID", "sizeClass", "crown_cm",
         "tips", "branching", "raceme_class", "basis", "cutoffs"]])
out.to_csv(ROOT / "tables/step34_D1_raceme_classes.tsv", sep="\t", index=False)

for y, (lo, hi, n) in cuts.items():
    print(f"{y}: cut-offs from {n} scored P34 + P36 mothers: low <= {lo}, medium <= {hi}, high > {hi}")
print(pd.crosstab([out.population, out.year], out.raceme_class, margins=True).to_string())
print(pd.crosstab(out.raceme_class, out.basis).to_string())
