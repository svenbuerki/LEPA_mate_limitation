# Sampling design — SRK diversity of the D1 model populations

**What this document is.** The agreed plan for measuring **SRK allele
diversity** in the two D1 model populations by genotyping seedlings and
their mothers: the goal (§ 1), how the populations were chosen (§ 2),
the sampling strategy at a glance (§ 3), the research behind the design
(§ 4), and the sampling itself — the D1 plan, deme maps and lab sheet
(§ 5). Sampling to measure pollen compatibility (mate limitation) is a
separate step, designed next (§ 6). **The first results of D1 —
germination of the 91 mothers, empty seeds in the mate-limited
population, and the hypotheses they update — are in § 7.** The wider project — populations, Bottleneck Lineages (BLs),
predictions and the seed-yield test — is described in
[`Project_outline.md`](Project_outline.md). An earlier, more detailed
version of this document is kept, no longer maintained, in
[`archive/Sampling_design_detailed.md`](archive/Sampling_design_detailed.md).

> **Key result (logged 2026-12-23).** In the D1 sampling of the
> small, mate-limited population P36, **all 3 mothers of 2026 and 1 of
> the 4 mothers of 2025 produced mostly unfilled seeds** (a seed coat
> without an embryo). Their low germination measured seed failure, not
> dormancy. This is the basis of the working hypothesis that **P36 has
> shifted toward self-compatibility in 2026 and is failing**: selfed
> embryos abort, a sign of inbreeding depression (§ 7.2 – 7.3).

**For the lab team:** the mothers to germinate are listed in
**[`tables/step30_D_model_design_lab_sheet.tsv`](tables/step30_D_model_design_lab_sheet.tsv)**
(§ 5.2).

---

## 1. Goal

**Estimate SRK allele diversity at population level, and test the
hypothesis that smaller populations hold less SRK diversity.**

LEPA is self-incompatible: a plant can only be fertilized by a mate
carrying different SRK alleles. The project follows one causal chain —
**fragmentation → genetic drift → mate limitation or SI escape**
([`Project_outline.md`](Project_outline.md)). Its second link is the
one tested here: genetic drift removes SRK alleles faster in small
populations, so **a small population should hold fewer SRK alleles
than a big one with the same history.**

**The units** ([schematic](#schematic-units)). A **population** groups
the slick spots of all seasons (so far 2025 and 2026) that lie within
500 m of each other.
Inside it, a **deme** groups the slick spots of one season that lie
within 50 m of each other — close enough to share pollinators — so it is
the unit within which plants mate and the unit we sample.

<a id="schematic-units"></a>
![How the units are built](figures/units_cartoon.png)

**Schematic.** Slick spot (event) → deme → population. **1 — Survey slick spots holding reproductive plants** (technique: field survey, two seasons): the same ground in 2025 (left) and 2026 (right); each slick spot surveyed in a season is an event, and its reproductive (flowering) plants are counted; some slick spots are not above ground in a season (dashed), others appear. **2 — Determine the mating pool (demes)** (technique: pollinator flight, < 50 m, each season): plants on slick spots less than 50 m apart can mate, so these slick spots form one deme; a slick spot on its own is a deme by itself. Demes are redrawn every season: here a new 2026 slick spot links two 2025 demes. **3 — Determine populations, the units to prioritize** (technique: maximum pollinator dispersal, < 500 m): slick spots of both seasons (open = 2025, filled = 2026) less than 500 m apart form one population — the unit for seed collection, restoration and prioritization; slick spots more than 500 m apart (red ✗) belong to different populations; the red box marks where the close-up of panels 1 – 2 lies. Positions are invented. Source: `Scripts/units_cartoon.py`.

**Why it needs testing.** The genotypes we already hold show far less
SRK diversity than the project's model expects: at five of the six
genotyped sites we find 5 – 9 alleles where the model, which treats each
population as a random sample of the species, predicts 22 – 29. Fitted to
those six sites, the model suggests that populations behave as if
descended from about a dozen founder plants *whatever their size today*
— which would mean current size predicts SRK diversity poorly. The six
sites differ in lineage and history, though, so they cannot separate
size from history. A small and a big population **of the same BL** can.

**What the test looks for.**
- **P36 (small) holds clearly fewer SRK alleles than P34 (big)** →
  supports the hypothesis: current population size limits SRK
  diversity.
- **P36 holds about as many as P34** → SRK diversity was set by past
  bottlenecks shared by the lineage, not by current size.

**What the sampling must deliver.** For each population and each season
(2025 and 2026 seed), seedlings that recover **90 % of the population's
SRK alleles**, so that a difference between P36 and P34 reflects the
populations, not unequal sampling effort — with as few mothers as
possible and spread across each population.

---

## 2. How the model populations were selected

**Approach — a small and a big population in the same BL.** A BL is a
group of populations with a shared fragmentation history. Comparing a
small and a big population within one BL holds that history constant,
so a difference in SRK diversity between them is a size effect, not a
difference in lineage.

**Criteria.** Both populations must:
1. belong to the same BL;
2. be present in both seasons (2025 and 2026), with at least 20 fertile
   plants over the two years;
3. be **stable** between seasons — the 95 % intervals of their
   predicted SRK diversity and of their predicted pollen compatibility
   overlap between 2025 and 2026 (a population that crashed or boomed
   between seasons would not);
4. contrast strongly in size;
5. hold enough collected mothers to sample every deme they need, in
   both seasons.

**Candidates.** Three BLs hold a qualifying pair; BL4 and BL5 do not.

| Pair | BL | Small population (fertile plants, 2025 + 2026; mothers collected) | Big population (same) | Size ratio | Status |
|---|:-:|---|---|:-:|---|
| **D1** | BL3 | **P36** (EO25-B) · 26 plants · 15 mothers | **P34** (EO18-7 + EO18-8) · 1 673 plants · 354 mothers | **64×** | **Both stable; largest mother pool** |
| D2 | BL2 | P21 (EO26-3 + EO26) · 191 plants · 70 mothers | P19 (EO8) · 876 plants · 215 mothers | 5× | Neither stable (P21 ambiguous, P19 growing); weakest contrast |
| D3 | BL1 | P6 (EO67) · 22 plants · 10 mothers | P16 (EO27-1 + EO27RT) · 1 991 plants · 306 mothers | 90× | Both stable; small side has 10 mothers |

**Why D1 is best for the goal.**
- **A sharp size contrast** (64×) within one BL.
- **Both populations are stable** across the two seasons.
- **The most material:** 369 mothers collected over the two seasons
  (D3: 316, D2: 285), including 15 on the small side. Every deme of both
  populations can be sampled to its target in both seasons.
- **A head start:** 32 plants of P34 are already genotyped (7 SRK
  alleles found), so the 2025 – 2026 seedlings extend an existing
  dataset.
- **D3 is a close second** and the natural follow-up: a slightly larger
  size contrast, both sides stable and both already partly genotyped
  (P6: 37 plants, P16: 15), but fewer mothers on the small side (10)
  for later work on compatibility. D2's contrast is weak and neither
  side is stable.

**Caveat.** P34's census is not constant (523 → 1 150 fertile plants,
16 → 21 demes) — no large population in the dataset is both constant
in census and stable in its predictions. Sampling both seasons
separately keeps that change visible.

---

## 3. The sampling strategy at a glance

**Key criteria**

| Criterion | Value |
|---|---|
| Unit of sampling | the **deme** — slick spots within 50 m of each other, sharing pollinators |
| Goal per population and season | recover **90 %** of the population's SRK alleles |
| Seeds per mother | **25** germinated → about **15 seedlings** genotyped; at least **10 seeds stay in every envelope** |
| Mothers per deme | scaled to deme size (1 for 2 – 5 plants, 2 for 10 – 20, 5 for 50, 9 for 100, 14 for 200, 23 for 400), **at least one per slick spot** |
| Demes left out | demes with a single fertile plant |
| Spacing between sampled demes | at least **100 m** |
| Choice of mothers in a deme | **at random** among cleaned seed lots of at least 50 seeds (25 to germinate, 25 kept); lots of 35 – 49 seeds as fallback |

**Steps**
1. **Size each deme's sample** — mothers needed to recover 90 % of the
   deme's SRK alleles (§ 4.1).
2. **Choose demes across the population** — demes at least 100 m apart,
   the most new alleles per mother first, until 90 % of the
   population's alleles are recovered; in small P36, all demes (§ 4.2).
3. **Draw the mothers at random** within each chosen deme (§ 4.3).
4. **Germinate 25 seeds per mother and genotype about 15 seedlings**,
   recording each seedling against its mother. No envelope is emptied:
   at least 10 seeds stay in every lot.

**The result:** **91 mothers, 2 275 seeds, about 1 365 seedlings**
over the two seasons, all from cleaned seed lots ready to germinate
(§ 5.1).
- Maps of the sampled demes: **[Figure 2](#fig-2)** (P36, small,
  [`figures/step30_D_model_design_demes_schematic_P36.png`](figures/step30_D_model_design_demes_schematic_P36.png))
  and **[Figure 3](#fig-3)** (P34, big,
  [`figures/step30_D_model_design_demes_schematic_P34.png`](figures/step30_D_model_design_demes_schematic_P34.png)).
- The list of mothers for the lab:
  **[`tables/step30_D_model_design_lab_sheet.tsv`](tables/step30_D_model_design_lab_sheet.tsv)**
  (§ 5.2).

---

## 4. The research behind the design

### 4.1 Mothers per deme

A seedling carries 2 SRK alleles from its mother and 2 from its father,
a plant of the mother's deme, so a mother's seedlings reveal her own
alleles and alleles of the plants around her. Seeds germinate at about
60 %, so 25 seeds give about 15 seedlings; beyond 15 seedlings a mother
adds little.

Large demes hold more alleles, including rare ones, and need more
mothers. The number is set by simulation. Each deme is simulated plant
by plant:
- tetraploid plants (4 SRK copies), most carrying a single allele in all
  four copies, as observed in LEPA;
- alleles drawn from the species-wide frequencies, so small demes lose
  rare alleles by chance;
- fathers that must be compatible with the mother under LEPA's
  self-incompatibility system.

The target is the smallest number of mothers whose seedlings recover,
on average, 90 % of the alleles the deme's plants carry:

| Fertile plants in the deme | 2 – 5 | 10 – 20 | 50 | 100 | 200 | 400 |
|---|:-:|:-:|:-:|:-:|:-:|:-:|
| Mothers needed | 1 | 2 | 5 | 9 | 14 | 23 |

Every slick spot of a sampled deme also gets at least one mother, since
an isolated slick spot may carry alleles found nowhere else. A deme with
a single fertile plant is left out: it has no mate in its deme.

### 4.2 Choosing demes across the population

Sampling every deme of P36 and P34 would take 158 mothers. Instead,
demes are added one at a time, the one adding the most new SRK alleles
per mother first, until the selected demes are expected to recover 90 %
of the whole population's alleles. Sampled demes must be **at least
100 m apart**, so each is a separate pollen pool and the sample spreads
across the population. Because adding the cheapest deme first can, through
the spacing rule, block a deme the population needs later, the search
is repeated from every possible starting deme and the plan with the
fewest mothers is kept. In small P36 both demes are taken.

### 4.3 Mothers chosen at random

Within a chosen deme, mothers are drawn at random among those whose
cleaned seed lot holds at least 50 seeds — one per slick spot first,
then the rest of the deme's number. Two rules set which lots can be
used, in this order: **every mother gets 25 seeds** (about 15
seedlings), and **no envelope is emptied**. A lot of 50 seeds gives the
25 and keeps 25; a lot of 35 – 49 seeds is used only when the slick spot
or deme has no larger one, and still keeps at least 10. A lot under 35
seeds cannot give 25 seeds and keep a reserve, so its place goes to
another mother of the same deme; such a lot would be used (half of it
germinated) only in a deme with no other mother. Mothers are deliberately **not**
chosen by how much seed they set: a mother sets much seed when she finds
many compatible mates, so choosing on seed would favor some allele
combinations and misrepresent the population's SRK diversity. The draw
is reproducible (a fixed random seed per population, season and deme).

### 4.4 One adjustment in 2025

P34's largest 2025 deme (deme 5, 158 plants, a third of the population
that season) holds 9 collected mothers where § 4.1 asks for 12. Leaving
it out would leave a third of the population unrepresented and the plan
short of 90 %, so it is sampled with all 9 of its mothers; its own allele
estimate is a little less precise than the other demes'. P34 was not
sampled less intensively overall (22 mothers collected per 100 plants in
2025, 21 in 2026); this one deme was. 2026 needs no adjustment.

### 4.5 Does the plan recover the SRK diversity? — simulations

The plan was tested on simulated populations built from the real deme
sizes of P36 and P34 ([Figure 1](#fig-1)):

- **Each sampled deme recovers most of its alleles** (Figure 1 B): the
  alleles its mothers' seedlings reveal (red) sit close to the alleles
  the deme holds (gray).
- **Each population reaches the 90 % goal** (Figure 1 C), judged on
  simulations not used to choose the demes: 98.5 % and 96.3 % for P36,
  90.5 % and 90.3 % for P34 (2025, 2026). Sampling every deme would
  reach 96 – 98 % at almost twice the cost.
- **The deme choice beats chance** (Figure 1 D): adding demes in random
  order until 90 % is reached takes a median of 42 mothers in P34 2025
  (the plan: 39) and 57 in P34 2026 (the plan: 45).
- **The choice is stable** (Figure 1 E): rerun on fresh simulations, most
  2025 demes are chosen every time; in 2026 a few near-equivalent plans
  exist, all reaching the goal, and the plan is fixed so the lab list
  does not change.

<a id="fig-1"></a>
![Figure 1](figures/step30_D_model_design_simulations.png)

**Figure 1.** Simulations behind the D1 plan. **A** — share of a deme's SRK alleles recovered against the number of mothers (15 seedlings each), one curve per deme size; dot = the number of mothers used; dotted line = 90 %. **B** — for each sampled deme, SRK alleles it holds (gray) and alleles its mothers' seedlings recover (red), mean and 95 % interval; labels give plants (pl.) and mothers (m.). **C** — share of the population's SRK alleles recovered by the plan (red) and by sampling every deme (blue), over independent simulations; bar = median. **D** — mothers needed to reach 90 % when demes are added in random order (gray) against the plan (red line). **E** — how often each deme is selected when the plan is rerun on 20 fresh simulations; red = in the plan.

---

## 5. Sampling

Running the design (§ 4) on the demes and mothers collected in 2025 and
2026 gives the plan below and the lab sheet that implements it.

### 5.1 The D1 plan

| Population | Season | Demes sampled (of usable) | Mothers | Seeds to germinate → seedlings | SRK alleles recovered (expected) |
|---|:-:|:-:|:-:|:-:|:-:|
| P36 (small) | 2025 | 2 of 2 | 4 | 100 → ~60 | 98.5 % |
| | 2026 | 2 of 2 | 3 | 75 → ~45 | 96.3 % |
| P34 (big) | 2025 | 9 of 14 | 39 | 975 → ~585 | 90.5 % |
| | 2026 | 4 of 20 | 45 | 1 125 → ~675 | 90.3 % |
| **Total** | | | **91** | **2 275 → ~1 365** | |

- **Sampled demes** (deme · mothers). P36: demes 1 and 2 in both
  seasons. P34 2025: 2 · 8, 3 · 6, 4 · 2, 5 · 9 (the adjusted deme,
  § 4.4), 8 · 2, 10 · 1, 12 · 4, 13 · 3, 14 · 4. P34 2026: 2 · 9, 3 · 5,
  9 · 17, 20 · 14.
- The sampled demes hold 76 % (2025) and 54 % (2026) of P34's fertile
  plants and span the population from north-west to south.
- **All 91 mothers have cleaned seed ready to germinate, 25 seeds
  each.** One lot holds fewer than 50 seeds: germplasm 305 (P34 2025, in
  the deme used with all the mothers it holds, § 4.4; 36 seeds, 11 kept).
  P34 2026 slick spot 297 is not sampled: its only plant holds about 10
  seeds, and its place in deme 2 goes to another mother.

<a id="fig-2"></a>
![Figure 2 — P36](figures/step30_D_model_design_demes_schematic_P36.png)

**Figure 2.** P36 (small) demes, 2025 (left) and 2026 (right). Colored = sampled (label: deme · mothers); gray = not sampled (label: deme); dashed = a single-plant deme, left out. Black dots = slick spots, sized by fertile plants. Positions are in meters from an arbitrary origin, north up; the map carries no geographic coordinates. Both demes are sampled in both seasons. File: [`figures/step30_D_model_design_demes_schematic_P36.png`](figures/step30_D_model_design_demes_schematic_P36.png) ([PDF](figures/step30_D_model_design_demes_schematic_P36.pdf)).

<a id="fig-3"></a>
![Figure 3 — P34](figures/step30_D_model_design_demes_schematic_P34.png)

**Figure 3.** P34 (big) demes, 2025 (left) and 2026 (right); same conventions as Figure 2; * = the 2025 deme sampled with fewer mothers than its target (§ 4.4). File: [`figures/step30_D_model_design_demes_schematic_P34.png`](figures/step30_D_model_design_demes_schematic_P34.png) ([PDF](figures/step30_D_model_design_demes_schematic_P34.pdf)).

### 5.2 The lab sheet

**[`tables/step30_D_model_design_lab_sheet.tsv`](tables/step30_D_model_design_lab_sheet.tsv)**
— one row per mother (91 rows), sorted by population (small P36 first, then big P34), season, deme
and slick spot. It is keyed on **occurrenceID** (the wild mother), so it
works even where a germplasmID is still missing.

| Column | Meaning |
|---|---|
| `occurrenceID` | The wild mother plant — the key for the lab |
| `germplasmID` | Her cleaned seed lot |
| `BL`, `population`, `EO`, `locationCode` | Where she grows |
| `year` | Season the seed was collected (2025 or 2026) |
| `demeID`, `eventID_slick_spot` | Her deme and slick spot (Figures 2 and 3) |
| `pair`, `role` | D1, small (P36) or big (P34) |
| `status` | `germinate` — the seed lot is ready |
| `seeds_available` | Seeds in the lot |
| `seeds_to_germinate` | 25 (at least 10 seeds stay in the envelope) |
| `seedlings_expected` | Seedlings to genotype (about 15) |
| `selected_because` | How she was drawn (one per slick spot, or among the deme's other mothers) |

**Per mother:** germinate `seeds_to_germinate` seeds, genotype the
seedlings (about 15), and record each seedling against the mother's
occurrenceID and germplasmID, so seedlings can be grouped by mother and
deme.

**Supporting files.**
- [`tables/step30_D_model_design_germplasm_by_deme.csv`](tables/step30_D_model_design_germplasm_by_deme.csv)
  — the same mothers listed by germplasmID, deme by deme (for pulling
  seed lots).
- [`tables/step30_D_model_design_demes.tsv`](tables/step30_D_model_design_demes.tsv)
  — every deme of P36 and P34: plants, mothers needed and held, whether
  sampled.
- [`tables/step30_D_model_design_summary.tsv`](tables/step30_D_model_design_summary.tsv)
  — the totals of § 5.1.

The plan is produced by `Scripts/step28_model_population_design.py`
(`./run_pipeline.sh design`). **The list of mothers is frozen** (29
October 2026, redrawn once before the lab started so that every mother
gets 25 seeds and every lot keeps a reserve):
[`tables/step30_D_model_design_pinned_mothers.tsv`](tables/step30_D_model_design_pinned_mothers.tsv)
holds the 91 mothers, and every rerun keeps them, so database updates do
not change the list; a new random draw is made only for a place a pinned
mother can no longer fill, and is marked as a replacement in
`selected_because`.

---

## 6. Beyond D1, and what comes next

**Other populations.** With the mothers already collected, 27 of 33
populations (2025) and 32 of 37 (2026) hold enough mothers in every deme
for their seedlings to recover 90 % of their SRK alleles
([Figure 4](#fig-4)); the others need more mothers before their SRK
diversity can be measured this way.

<a id="fig-4"></a>
![Figure 4](figures/step30_A_sampling_adequacy.png)

**Figure 4.** Can each population's SRK diversity be measured with the mothers already collected? One row per population, grouped by Bottleneck Lineage; open circle = 2025, filled = 2026; red = not yet. **A** — expected share of the population's SRK alleles its collected mothers' seedlings would recover (dotted line = 90 %). **B** — share of fertile plants in demes with no collected mother. **C** — mothers collected (circle), mothers needed (|) and mothers with cleaned seed so far (×). Data: [`step30_A_sampling_adequacy_2025.tsv`](tables/step30_A_sampling_adequacy_2025.tsv), [`_2026`](tables/step30_A_sampling_adequacy_2026.tsv).

**Next: sampling for pollen compatibility.** The D1 genotypes will also
let us check the project's predictions of pollen compatibility — how
many plants each plant can mate with — at P36 and P34. Testing whether
plants with fewer compatible mates set less seed (mate limitation) is a
different question with different needs: a first simulation suggests it
takes many more mothers than D1, drawn across populations
([`figures/step23_power.png`](figures/step23_power.png)). That sampling
will be designed as a separate step, building on the SRK diversity
measured here.

**Assumptions to keep in mind.** The simulations treat each deme as an
independent draw from the species-wide allele frequencies. Real demes
have drifted further and neighboring demes share alleles, so the real
populations probably hold fewer alleles than simulated — which makes the
90 % goal easier, not harder, to reach. Genotyped plants are treated as
independent; siblings of one mother are not yet corrected for.


---

## 7. First results: germination and seed fill (logged 2026-12-23)

**What D1 tests, and where each test lives.** D1 sets a small and a big
population of the same lineage (BL3) against each other to test
predictions that come from **demography** (population and deme size)
and **phenotyping** (seed set for plant size, raceme number, and now
germination and seed fill):

| Population | Demography | Phenotype (seed set for size, 2025 / 2026) | Predicted status |
|---|---|---|---|
| P34 (EO18) | 1 673 fertile plants, 16 – 21 demes | 1.18 / 1.10 times the expected seed | 🟢 intact |
| P36 (EO25-B) | 26 fertile plants, 2 demes | 0.72 / 0.59 times the expected seed | 🟠 mate-limited (candidate) |

This document holds the tests on **phenotypes and demography**: SRK
diversity from seedlings (§ 1), germination (§ 7.1), seed fill (§ 7.2)
and the hypotheses they update (§ 7.3 – 7.4). The **genomic** tests of
the same hypotheses — seed pools of the same mothers, giving
outcrossing and the number of fathers per mother — are in
[`Status_genomics.md`](Status_genomics.md) (§ 3 and § 7.2), which
points back here for the phenotypes.

### 7.1 Germination of the 91 mothers

Twenty-five seeds of each D1 mother were set to germinate. **The
results below are the percentage of seeds that germinated after the
first temperature ramp** (the first cohort;
[`tables/Pilot Study - Sheet1.csv`](tables/Pilot%20Study%20-%20Sheet1.csv)).
The seedlings were then moved to the greenhouse, and the seeds that had
not germinated were given a second cold stratification; that second
round is not counted yet, so a seed that has not germinated may still
do so (or be dormant, dead or empty, § 7.2).
Results per germplasm ID, with seed set for size, raceme class and
seed fill:
[`tables/step35_D1_germination_by_mother.tsv`](tables/step35_D1_germination_by_mother.tsv)
(`Scripts/step35_d1_germination.py`).

| Population, season | Mothers | Germinated of 25: mean (median; range) | Mothers far below their population's rate* |
|---|:-:|:-:|:-:|
| P34, 2025 | 39 | 9.4 (7; 1 – 23) | 10 |
| P34, 2026 | 45 | 10.0 (9; 0 – 23) | 11 |
| P36, 2025 | 4 | 13.2 (14; 8 – 17) | 0 |
| P36, 2026 | 3 | **2.0** (1; 0 – 5) | (all three low) |

\* Binomial probability < 0.01 at the mean rate of the mother's
population and season.

<a id="fig-5"></a>
![Figure 5](figures/step35_D1_germination.png)

**Figure 5.** Germination of each D1 mother, by population and season: one dot per germplasm ID: percentage of its 25 seeds germinated after the first temperature ramp (seedlings then moved to the greenhouse; the ungerminated seeds received a second cold stratification, not yet counted); bar = median. Green = intact model P34, orange = mate-limited model P36; open dots = lots whose seeds are mostly empty ([`tables/seed_fill_log.tsv`](tables/seed_fill_log.tsv)), where germination measured seed failure, not dormancy. Labeled: every P36 mother and the P34 mothers with at most 1 of 25 germinated. Medians: P34 28 % (2025) and 36 % (2026); P36 56 % (2025) and 4 % (2026). Data: [`tables/step35_D1_germination_by_mother.tsv`](tables/step35_D1_germination_by_mother.tsv); figure: `Scripts/step35_d1_germination.py` ([PDF](figures/step35_D1_germination.pdf)).

- **Mothers differ far more than chance** allows: 6 – 8 times the
  spread of a single shared rate in P34. Germination is a trait of the
  mother (or of her seed lot), not one rate per population.
- **P36 failed in 2026:** all three 2026 mothers germinated 5 of 25 or
  fewer, against 11 of 45 P34 mothers (p = 0.02); in 2025 P36
  germinated as well as P34.
- **In 2026, low germination goes with low seed set for size** in P34
  (Spearman ρ = +0.64, p < 0.001; in 2025 ρ = +0.13, p = 0.43). Seed
  numbers are estimated from lot weight (0.425 mg per seed), so empty
  seeds lower both: low germination there may be empty seed, not
  dormancy (§ 7.2).
- **Chamber:** no effect within P34 2026 (p = 0.66), but P36 ran mostly
  in "cold" and P34 in "p4"/"p5", so chamber and population are
  confounded between the two populations.
- **Data check:** the 11/30 count and the first-cohort count do not
  always rise (20 lots fell by 1 – 2 seedlings, 16 rose); to settle
  with the lab before the counts are read as cumulative germination.

### 7.2 Unfilled seeds in the mate-limited population

**Key result: in the D1 sampling, all 3 P36 mothers of 2026 and 1 of
its 4 mothers of 2025 produced mostly unfilled seeds** (a full seed
coat with no embryo; observations by Sven while seeds were counted out
for the genomics pilot, logged in
[`tables/seed_fill_log.tsv`](tables/seed_fill_log.tsv)). It is the
basis of the working hypothesis of § 7.3: P36 has shifted toward
self-compatibility, most strongly in 2026, and selfed embryos abort.

| Season | D1 mother (deme, slick spot) | Germinated after the first temperature ramp | Seed fill |
|---|---|:-:|---|
| 2026 | **1314** (deme 2, event 369) | 0 % | **all seeds empty** |
| 2026 | **1310** (deme 1, event 368) | 4 % | **99 % of the remaining seeds empty** (50 filled found) |
| 2026 | **1315** (deme 1, event 367) | 20 % | **most seeds empty** (50 filled found) |
| 2025 | **392** (deme 2, event 118) | 32 % | **most seeds empty** (50 filled found) |
| 2025 | 387 (deme 2, event 119) | 68 % | not checked; at least 17 of 25 filled |
| 2025 | 393 (deme 2, event 120) | 64 % | not checked; at least 16 of 25 filled |
| 2025 | 389 (deme 1, event 117) | 48 % | not checked; at least 12 of 25 filled |

**D1 count: 3 of 3 mothers in 2026, 1 of 4 in 2025** (4 of 7 overall).
None of the 84 D1 mothers of P34 has been checked yet; the full count
(§ 7.4) tells whether unfilled seed is particular to P36.

**Other P36 lots** (outside D1, checked for the genomics pilot): 1313
(2026, deme 2) all but 5 seeds empty; 1309 (2026, deme 1) 75 % empty;
1308 and 1311 (2026, deme 1) held enough filled seed for the pilot
(their share of empty seeds was not recorded).

- **Both seasons, at different rates:** every 2026 D1 mother but only
  one 2025 D1 mother (392) is affected; P36's 2025 mothers germinated
  32 – 68 %, its 2026 mothers 0 – 20 %.
- **Across the population, not one spot:** the empty lots come from
  four slick spots in both demes.
- **Not every lot:** two other 2026 lots of the 12-plant deme, 1308
  and 1311 (outside D1), held enough filled seeds for the genomics
  pilot (picked by Peggy), so seed fill varies between mothers of one
  deme and even of one slick spot (event 368 holds 1308, 1309, 1310 and
  1311). The full count (§ 7.4) measures how much.
- **Germination is not dormancy here:** an empty seed cannot germinate,
  so in these lots low germination measured seed failure. Germination
  counts are read only together with seed fill.
- **Empty seeds were fertilized:** in Brassicaceae a seed coat
  develops only after fertilization starts the endosperm (in
  *Arabidopsis*: Roszak & Köhler, 2011, *PNAS* 108: 20826 – 20831;
  Figueiredo et al., 2016, *eLife* 5: e20542). An unfertilized ovule
  stays small and shrivels. Full-size empty seeds therefore record
  embryos that started and died.

### 7.3 Updated hypotheses

**Before:** self-incompatibility in a fragmented population has three
outcomes, each with its own seed-set signature
([`Status_genomics.md`](Status_genomics.md) § 2.2):
- **intact:** many compatible mates; seed set as expected;
- **mate-limited:** few S-alleles left, much pollen rejected; seed set
  below expected;
- **over-producing (SI escape):** self-compatible plants fertilize
  themselves; seed set above expected.

**Now (working hypothesis, Sven), based on the D1 count of § 7.2 (all
three 2026 mothers and one of four 2025 mothers with mostly unfilled
seeds):** P36 is mate-limited **and** holds plants that have shifted to
self-compatibility, most strongly in 2026, as expected where
compatible mates are scarce. What was not predicted is the
consequence: **selfed embryos abort after fertilization**, which points
to inbreeding depression from deleterious alleles accumulated in a
small population. The few filled seeds would be the outcrossed ones,
sired by surrounding plants. This adds a **fourth outcome**:

| Outcome | Seed set for size (by weight) | Seed fill | Germination | Seen as |
|---|---|---|---|---|
| Intact | as expected | filled | varies with dormancy | intact |
| Mate-limited | below | filled | varies with dormancy | mate-limited |
| Over-producing (selfing, viable) | above | filled | varies with dormancy | over-producing |
| **Self-compatible with inbreeding depression** | below or as expected (empty seeds weigh) | **many empty** | **low** (empty seeds) | **mate-limited** — the selfing is missed |

So selfing does not rescue a mate-limited population's seed output when
its genetic load is high, and seed set alone cannot tell this outcome
from mate limitation. **Seed fill becomes a third phenotype** of the
status call, next to seed set for size and racemes for size.
[`Seed_bulking.md` § 7.4.3](Seed_bulking.md#743-a-check-from-the-seeds-themselves-filled-and-empty-seeds)
proposes a seed-fill count for every population's reproductive type;
D1 is the test of that approach.

**What it changes for D1:**
- **SRK diversity from seedlings** is measured on the survivors, which
  are mostly outcrossed: that is right for the alleles carried by
  pollen, but a self-compatible S-allele (or a loss-of-function
  allele) of the mother is worth looking for in her genotype.
- **Seed counts by weight overstate** the filled seed of P36 (and of any
  lot with empty seeds), so its seed-set shortfall in viable seed is
  larger than 0.59.
- **Dormancy** can be read from germination only in lots whose seeds
  are filled and alive.

**Alternatives to rule out:**
- **mating among relatives** with self-incompatibility intact: in a
  deme of 4 – 12 plants, relatives with different S-alleles can mate,
  and their embryos can abort for the same reason;
- **late-acting self-incompatibility:** self pollen tubes reach the
  ovules, which then fail (known in other families, rare in
  Brassicaceae);
- **drought or heat during seed fill, or seed predators:** these would
  touch P34 as well, collected in the same seasons, and all slick
  spots alike, so the P34 counts are the control.

### 7.4 Tests and next steps

1. **Seed fill in every lot** (in progress): 50 seeds per lot (or all,
   if fewer) classed filled, empty or damaged, on a light table or
   X-ray so the seeds stay usable, with a cut test on the first 10
   lots to check the calls; counters blind to germination and status.
   The sheet,
   [`tables/step36_seed_fill_lab_sheet.tsv`](tables/step36_seed_fill_lab_sheet.tsv)
   (`Scripts/step36_seed_fill_sheet.py`), holds 99 lots and about
   4 900 seeds: first the 15 P36 lots (both seasons, 7 slick spots),
   then 20 P34 lots, then the other 64. Results go to
   [`tables/seed_fill_log.tsv`](tables/seed_fill_log.tsv). The
   comparisons:
   - **P36 against P34, each season:** a breeding-system shift predicts
     empty seeds in P36 and few in P34; drought predicts both;
   - **2025 against 2026** in P36: the rate should rise as compatible
     mates become scarcer;
   - **slick spots within a deme** (five 2026 mothers share one spot):
     a microsite effect would make lots of one spot alike;
   - **P34 lots with very low germination** (e.g. 1698, 0 of 25): empty
     or dormant.
2. **Viability of non-germinated seeds** on the D1 plates (cut test or
   tetrazolium): dormant against dead or empty, mother by mother.
3. **Hand pollinations** on P36 and P34 plants (greenhouse): self, sib
   and outcross pollen; pollen tubes in the style (accepted self pollen
   = self-compatibility) and filled against empty seeds per fruit. This
   separates self-compatibility with inbreeding depression from
   mating among relatives and from late-acting self-incompatibility.
4. **Genomics** ([`Status_genomics.md`](Status_genomics.md) § 3,
   § 7.2): pools of filled seeds of the same mothers (392, 1315, 1310
   and others) should show outcrossing near 1 if selfed embryos abort;
   the **share of empty seeds per mother** then measures selfing, which
   the pools cannot see.
5. **Germination records**, so the D1 germinations can be read mother
   by mother: score germination at fixed intervals, not only the final
   count; record each plate in `GerminationPlates` / `Germinations` of
   the LEPA database; run P34 and P36 plates in the same chamber and
   runs; keep the seeds that do not germinate, test their viability,
   and genotype or GA-treat the viable ones. Comparing them with the
   seedlings tests whether germination is selective with respect to
   the father, which would bias SRK diversity and correlated paternity
   estimated from seedlings.
