# Confirming reproductive status with seed-pool genomics in slickspot peppergrass

**What this document is.** The design of the genomics project that
follows the phenotyping. The phenotyping predicted a **reproductive
status** for each population from seed set for plant size: intact,
mate-limited or over-producing. This project has two goals:
- **primary: confirm these predictions with genetics,** by measuring
  how each phenotyped mother mated, from her own seeds;
- **secondary: describe the populations' genomic diversity and
  connectivity,** with the same data, and relate them to population
  size and status.

The document covers:
- the goals, hypotheses and objectives (§ 1 – 2);
- what the phenotyping already tells us (§ 3);
- the sampling (§ 4);
- the sequencing and bioinformatics (§ 5 – 6);
- the pilot study and its budget (§ 7);
- what the pilot decides (§ 8).

Populations, demes, sizes and reproductive status come from
[`Seed_bulking.md`](Seed_bulking.md); the genomic features of the
species come from [Buerki et al. (2026)](#ref-buerki2026).

> **In short.** Seed set for plant size sorts populations into three
> statuses, and each status predicts a different way of mating:
> - **intact:** plants outcross with many mates;
> - **mate-limited:** plants still outcross (they are
>   self-incompatible), but with few mates;
> - **over-producing:** plants self (they have escaped
>   self-incompatibility).
>
> A mother's seeds carry her and the pollen of her mates. We pool seeds
> from each phenotyped mother and skim them at low depth (about 4× per
> pool), with no reference genome and no mother tissue. The data give
> her **outcrossing** (how many seeds have a father other than herself)
> and her **correlated paternity** (how few fathers she had). Together
> they call each population's status from genetics, to set against the
> phenotyping. The same data also give each population's diversity,
> inbreeding, connectivity and Ne. The first step is a pilot of about
> $20k on the 14 populations whose status is known.

*Status:* draft for discussion, 2026-12-01.

**Contents.** [1. Goals](#1-goals) ·
[2. Hypotheses and objectives](#2-hypotheses-and-objectives) ·
[3. Starting point: populations, sizes and reproductive status](#3-starting-point-populations-sizes-and-reproductive-status) ·
[4. Sampling](#4-sampling) ·
[5. Sequencing](#5-sequencing) ·
[6. Bioinformatics and analyses](#6-bioinformatics-and-analyses) ·
[7. Pilot study](#7-pilot-study) ·
[8. What the pilot decides](#8-what-the-pilot-decides) ·
[References](#references)

---

## 1. Goals

**Primary goal: to confirm, with genetics, the reproductive status
predicted by the phenotyping for each population (intact, mate-limited
or over-producing).**

The phenotyping has given every typed population a **size** (fertile
plants counted in 2025 and 2026) and a **predicted reproductive
status** from seed set for plant size
([`Seed_bulking.md`](Seed_bulking.md)). The status rests on seed counts
alone: a population that sets too few seeds for its plants' size is
predicted mate-limited, and one that sets too many is predicted to
self. These are predictions about **how plants mate**, and seeds record
how they mated. This project reads that record and asks whether it
agrees.

The status matters for management: it decides which populations can
serve as seed sources and which need help
([`Seed_bulking.md` § 8](Seed_bulking.md)). A genetic confirmation
makes those decisions safer. It also answers Recovery Action 7 of the
species recovery plan, which asks for genomics "to inform and
prioritize slickspot peppergrass EOs" ([USFWS, 2026](#ref-usfws2026)).

**Secondary goal: to estimate the genomic diversity and connectivity of
the populations, and to relate them to population size and status.**

The species' range is split into isolated fragments, the Bottleneck
Lineages ([Buerki et al., 2026](#ref-buerki2026)), and its populations
are declining. Small, isolated populations lose diversity by genetic
drift. In a self-incompatible species, that loss has a direct cost:
plants run out of compatible mates
([`Seed_bulking.md` § 2](Seed_bulking.md#2-what-we-know-so-far)). The
seed pools sequenced for the primary goal hold every population's
mothers and a sample of its pollen, so they also measure diversity,
inbreeding, connectivity and Ne at no extra sampling cost.

**Why seeds and genome skims.** Every phenotyped mother already has a
seed lot in the LEPA database, with a known population and deme. Seeds
carry the mother and her mates, so one material gives the mother's
genotype and her pollen pool, with no return to the field. Genome
skims analyzed with k-mers need no reference genome
([Buerki et al., 2026](#ref-buerki2026)), which keeps costs low enough
to sample many populations and mothers. The fathers are read from
biallelic k-mer markers: at sites where the mother is homozygous, any
copy of the other allele in her seeds came from pollen (§ 2.2).

---

## 2. Hypotheses and objectives

### 2.1 Premise: fragmentation, drift and reproduction

Fragmentation leaves populations small and isolated. In small,
isolated populations, **drift** erodes genetic diversity. In a
self-incompatible species, that loss has a direct cost when it reaches
the **S-alleles**: a plant can only be fertilized by pollen carrying an
S-allele different from its own, so fewer S-alleles means **fewer
compatible mates**
([`Seed_bulking.md` § 2](Seed_bulking.md#2-what-we-know-so-far)).
Reproduction then goes one of three ways, which are the three statuses
the phenotyping predicts from seed set for plant size. Each status is a
hypothesis about how fragmentation and drift have shaped reproduction
in that population, and each predicts a **genomic pattern** in the
seeds.

### 2.2 Hypotheses and the genomic patterns they predict (primary goal)

**How a mother's seeds are read: two sub-pools.** Each phenotyped
mother gives 50 seeds, split **at random** into two sub-pools of 25,
**A** and **B**. Each sub-pool is extracted as whole seeds (seed coats
kept, § 4.1) and sequenced as one library:

```
 mother's seed lot
        │  50 seeds, split at random
   ┌────┴────┐
 sub-pool A  sub-pool B
 25 seeds    25 seeds
   │            │
 1 library    1 library
```

Every embryo is half mother, half father, and the seed coat around it
is the mother's own tissue (about a third of the seed's DNA, measured;
§ 4.1). In each sub-pool:
- the **mother's alleles** are in every seed, so they are always
  present, in both A and B;
- **foreign alleles**, alleles the mother does not carry, can only come
  from fathers. Each outcrossed seed adds one copy from its father,
  about 1.3 % of the sub-pool's DNA (2 % if the seed coats were
  removed).

**Which k-mers are read.** The pools are read at **biallelic
markers:** pairs of 21-base k-mers identical except at their central
base, the two alleles (X and Y) of one SNP within a subgenome. Only
sites that vary in the population enter the catalog
([§ 6.2](#62-reference-free-markers-the-k-mer-catalog)). Two different
frequencies then tell the fathers' alleles apart from the mother's:
- **the allele's share of the pool: low for fathers.** The mother's
  alleles are in every seed: an allele she carries is at least 25 % of
  the pool (heterozygous mother: 25 – 75 %; homozygous: 50 – 100 %).
  A father's allele adds only 2 % for each seed that carries it, in
  steps of 2, 4, 6 % … The fathers are therefore read at the markers
  where the **mother is homozygous**, from the allele she lacks.
  Markers where she is heterozygous give her genotype, not her
  fathers: her own copy of each allele is already in every seed;
- **the allele's frequency in the population (*q*): all are used, the
  rare ones count fathers.** For **outcrossing**, every foreign
  allele counts, common or rare: the model expects common ones more
  often (share *t* × *q* / 2), so keeping only rare alleles would
  discard most of the signal. For **correlated paternity**, rare
  foreign alleles (*q* below 5 %) are the clearest: each is almost
  always carried by a single father, so finding the same one in both
  sub-pools means that father sired seeds in both.

Markers are not picked one by one from their counts: at skim depth
(about 2.4 reads per marker) no single marker shows its share. The
model reads both frequencies summed over hundreds of thousands of
markers ([§ 6.3](#63-mother-fathers-breeding-system-and-status-primary-objective)).
A misread base also looks like a foreign allele, but at about 0.05 %
of reads, forty times below one seed's 2 %. The model includes it,
and a rare allele enters the catalog only if it is seen in the pools of
at least two mothers.

The two estimates that test the hypotheses come from these pools:
- **outcrossing:** the share of seeds with a father other than the
  mother, read from **how many foreign alleles** the pools hold. A
  selfed seed carries only the mother's alleles;
- **correlated paternity:** the chance that two seeds share a father,
  read from **whether A and B hold the same foreign alleles**. Because
  the seeds were split at random, a mother with few fathers has the
  same fathers in both sub-pools, and so the same foreign alleles; a
  mother with many fathers has mostly different ones. Its inverse is
  her effective number of fathers.

A single pool would show that fathers exist, but not how many; the
split is what counts them. Details are in § 4.1.

**H1: Reproductively intact populations still have enough compatible
mates.**
- *Phenotyping:* seed set as expected for plant size.
- *Mechanism:* enough plants and S-alleles, or enough pollen flow, so
  self-incompatibility costs little seed.
- *Genomic pattern:*
  - **seeds:** almost all outcrossed (outcrossing about 1), each mother
    with **many fathers** (low correlated paternity);
  - **mothers:** outbred (low inbreeding);
  - **population:** many plants contribute pollen (high breeding Ne
    for its size).
- **Prediction:** mean outcrossing above the outcrossing threshold and
  correlated paternity below its threshold; in each mother's pools,
  foreign alleles mostly at one seed's share, unrelated between
  sub-pools A and B.

**H2: Mate-limited populations have lost compatible mates to drift, but
remain self-incompatible.**
- *Phenotyping:* seed set below expectation for plant size.
- *Mechanism:* too few S-alleles or too few plants within pollinator
  range, so many pollinations are rejected; plants still cannot self.
- *Genomic pattern:*
  - **seeds:** still outcrossed (outcrossing about 1), but each mother
    with **few fathers** (high correlated paternity), the same fathers
    appearing in both her sub-pools;
  - **mothers:** inbreeding low from selfing, but it can rise through
    **mating among relatives** in small demes (related fathers, θ,
    § 6.3);
  - **population:** few plants contribute pollen (low breeding Ne for
    its size).
- **Prediction:** mean outcrossing above the outcrossing threshold and
  correlated paternity **above** its threshold; in each mother's pools,
  foreign alleles at several seeds' share, the same ones in A and B.

**H3: Over-producing populations have escaped self-incompatibility.**
- *Phenotyping:* seed set above expectation for plant size.
- *Mechanism:* faced with mate limitation, plants that can self set
  seed without compatible mates: escape from self-incompatibility
  (self-compatibility).
- *Genomic pattern:*
  - **seeds:** many selfed (**outcrossing well below 1**): most seeds
    carry only the mother's alleles;
  - **mothers:** **inbred**, with inbreeding close to what their
    selfing predicts (F = s / (2 − s), s = selfing rate);
  - **population:** reduced breeding Ne, whatever its size.
- **Prediction:** mean outcrossing **below** the outcrossing threshold;
  in each mother's pools, few foreign alleles.

| Hypothesis (status from phenotyping) | Outcrossing (share of seeds with a father other than the mother: 1 = all outcrossed, 0 = all selfed) | Correlated paternity (chance two seeds share a father: near 0 = many fathers, 1 = a single father) | Mothers' inbreeding | Breeding Ne for size |
|---|---|---|---|---|
| 🟢 **H1: intact** | about 1: all seeds outcrossed | low: many fathers | low | high |
| 🟠 **H2: mate-limited** | about 1: all seeds outcrossed | **high: few fathers** | low, or raised by mating among relatives | low |
| 🔴 **H3: escape from self-incompatibility** | **well below 1:** many seeds selfed | (few seeds outcrossed) | **high, as selfing predicts** | low |

Two estimates carry the test: **outcrossing** separates H3 from H1 and
H2, and **correlated paternity** separates H2 from H1. Inbreeding and
breeding Ne add the mothers' history and the population's view.

**What counts as confirmation.** Each population gets a status called
from genetics alone (§ 6.3), without its predicted status. The
hypothesis is **supported** when the two agree. Disagreements are as
informative:
- a predicted mate-limited population with many fathers points to
  other causes of low seed set (resources, pollinators), not to mate
  limitation;
- a predicted intact population with low outcrossing points to
  selfing that seed counts did not reveal;
- P19, whose prediction switches between seasons (§ 3), gets a status
  from genetics.

Within populations, the same data test the hypotheses **plant by
plant**: mothers with low seed set for their size should have fewer
fathers (H2), and mothers with high seed set should have selfed more
(H3).

**How the predictions show up in the data.** Two simulations show the
predictions before any data are collected: one family per hypothesis
(Figure G1), and whole simulated populations (Figure G2, simulations
described in § 7.1).

**Inside one mother's pools** ([Figure G1](#fig-g1)). The pools do not
show who the fathers are. They show two things, and each separates one
hypothesis from the others:
- **how much foreign DNA they hold** (alleles the mother does not
  carry) gives **outcrossing**. It is about 1 in H1 and H2, where every
  seed has a father other than the mother, and low in **H3**, where
  selfed seeds carry only the mother's alleles;
- **whether sub-pools A and B share their foreign alleles** gives
  **correlated paternity**. Rare foreign alleles, carried by a single
  father, are the clearest tags: they turn up in both A and B in **H2**,
  where the same few fathers sired seeds in both, but rarely in H1 or
  H3, where each outcrossed seed has its own father.

Neither measure alone separates all three: sharing cannot tell H1 from
H3, and the amount of foreign DNA cannot tell H1 from H2. Together they
do.

<a id="fig-g1"></a>
![Figure G1](figures_genomics/pool_spectrum.png)

**Figure G1.** The hypotheses inside one mother's pools: one simulated
family per hypothesis, 50 seeds split at random into sub-pools A and B
(25 embryos each, seed coats removed, no read sampling). **Top:** who
fathered each seed (numbers = fathers; "self" = selfed seed); this is
the truth, not seen in the data. **Bottom left:** outcrossing read from
the amount of foreign alleles in the two sub-pools (2 × mean share of
the foreign allele / its population frequency, at markers where the
mother is homozygous; § 6.3); dotted lines = the share of seeds
actually outcrossed. **Bottom right:** rare foreign alleles found in
both A and B, as % of those found. **Rare foreign alleles** are alleles
the mother does not carry, so they can only come from a father, and
that are rare in the population (below 5 %), so each is almost always
carried by a single father. Drawn with embryos only (mother 50 % of
the pool) for clarity; with whole seeds, the coats add more of the
mother and each father's copy drops from 2 % to about 1.3 % of a
sub-pool, but the patterns are the same. Script:
[`pool_spectrum.py`](Scripts/genomics/pool_spectrum.py).

**Across populations** ([Figure G2](#fig-g2)): each population is a
point, its mothers' mean correlated paternity against their mean
outcrossing. The three hypotheses fall in three regions, and the
thresholds between the regions call each population's status from
genetics (§ 6.3).

<a id="fig-g2"></a>
![Figure G2](figures_genomics/status_space.png)

**Figure G2.** The hypotheses across populations: 288 simulated
populations (six real deme structures, § 7.1), each estimated from 8
mothers (2 × 25 whole seeds; seed coat 33 % of the DNA on average,
varying among mothers, so the mother is about 67 % of the pool; about
2.4 reads per marker; θ fixed at the deme differentiation). Small
symbols = estimates; large open symbols = true mean values; dashed
lines = status thresholds set by simulation (calibrated outcrossing
0.74, correlated paternity 0.31); shading = the status each region is
called. Every population is scored with a calibration and thresholds
fitted on the other replicates only. Status is called correctly in
99 % of populations (99.7 % with weak and 97.7 % with strong deme
differentiation); the few errors are mostly mate-limited populations
called intact. Raw outcrossing reads 0.08 – 0.15 too low; calibrated
with correlated paternity (§ 6.3), it sits within 0.02 of the truth.
Correlated paternity in intact populations still reads about 0.08 too
high, which is why status is called from thresholds and not from raw
values. Peeled embryos (mother at 50 %) give the same picture (98 %
correct, § 7.1). Script: [`status_space.py`](Scripts/genomics/status_space.py).

**From predictions to design.** Reading these patterns needs: each
mother's seeds split into two sub-pools (to see shared fathers), the
mother's share of the pool DNA known (measured, § 4.1), enough mothers per
population to place it in Figure G2 (8), and a marker catalog shared by
all pools. The rest of the document is that design: sampling (§ 4),
sequencing (§ 5), analyses (§ 6) and the pilot (§ 7).

### 2.3 What the hypotheses predict for diversity and connectivity (secondary goal)

The same premise sets a **drift baseline**: diversity should rise with
population size and connectivity, and differentiation and inbreeding
should be highest in small, isolated populations. Intact populations
(H1) should follow this baseline. The other two statuses depart from it
in opposite directions:
- **H2, mate-limited: on or above the baseline.** Self-incompatibility
  forces outcrossing and favors rare S-alleles, because pollen carrying
  them is accepted by most plants. A small, mate-limited population
  sets little seed but keeps **as much or more diversity than its size
  predicts**.
- **H3, escape from self-incompatibility: below the baseline.** Selfing
  plants lose diversity through inbreeding, **whatever their size**. A
  large, over-producing population holds less diversity than expected:
  size no longer protects it.

**Connectivity** reads the premise directly: populations that are
genetically isolated today (no immigrant pollen) but were connected in
the past (low historical differentiation) have been cut off recently,
by fragmentation (§ 6.5).

The confirmed statuses of the primary goal are what make these tests
causal: they show *why* a population sits off the baseline (selfing or
few fathers), not only that it does.

### 2.4 Objectives

**Primary**
1. **Breeding system and status:** outcrossing and correlated
   paternity (effective number of fathers) of each mother and
   population; a status called from genetics for each population, set
   against the phenotyping (H1 – H3); and the plant-by-plant link
   between seed set and mating (§ 6.3).

**Secondary**

2. **Genomic diversity** of each population and deme: heterozygosity,
   nucleotide diversity and its frequency spectrum, polymorphic markers,
   and inbreeding of the mothers, split into selfing and mating among
   relatives (§ 6.4).
3. **Connectivity** between demes, populations, EOs and Bottleneck
   Lineages, at two time scales: historical differentiation, and current
   pollen immigration; gene flow by pollen (nuclear markers) and by seed
   (maternal plastome) (§ 6.5).
4. **Effective population size (Ne)** at three time scales (long-term,
   recent, this season's breeding Ne) and its ratio to census size
   (§ 6.6).
5. **Diversity against size and status:** relate diversity,
   inbreeding, connectivity and Ne to population size, isolation and
   confirmed reproductive status: the drift baseline and the departures
   predicted by H2 and H3 (§ 6.7).

---

## 3. Starting point: populations, sizes and reproductive status

Summary of [`Seed_bulking.md`](Seed_bulking.md) (§ 6 – 7):

- **Units.** Slick spots less than 50 m apart form a **deme** (the
  plants that mate together), redrawn each season. Slick spots less than
  500 m apart over all seasons form a **population**. The 2025 and 2026
  surveys give **44 populations** in 21 EOs and five BLs. No population
  crosses an EO boundary, and 13 EOs hold exactly one population.
- **Typed populations.** **17 populations** (in 12 EOs) have two seasons
  of seed set for plant size and a predicted reproductive status
  ([Figure 12](Seed_bulking.md#fig-12)). They are the frame of this
  project. Their sizes span two orders of magnitude, and **status is not
  tied to size**, so the two can be separated:

| Population (EO, BL) | Fertile plants, 2025 / 2026 | Predicted status |
|---|:-:|---|
| P6 (EO67, BL1) | 10 / 12 | 🟠 mate-limited (candidate) |
| P36 (EO25-B, BL3) | 10 / 16 | 🟠 mate-limited (candidate) |
| P43 (EO68-3, BL5) | 48 / 23 | 🟢 intact |
| P39 (EO118, BL4) | 29 / 94 | 🟢 intact |
| P10 (EO27-3, BL1) | 216 / 44 | 🟠 mate-limited |
| P37 (EO38, BL4) | 67 / 254 | 🔴 over-producing |
| P42 (EO70, BL5) | 161 / 334 | 🟠 mate-limited |
| P8 (EO27, BL1) | 305 / 198 | 🟠 mate-limited |
| P26 (EO29, BL2) | 417 / 167 | 🟠 mate-limited |
| P13 (EO27-1, BL1) | 395 / 191 | 🟢 intact |
| P2 (EO30-1, BL1) | 487 / 154 | 🔴 over-producing |
| P29 (EO32, BL3) | 324 / 425 | 🟢 intact |
| P19 (EO8, BL2) | 156 / 720 | not yet clear (switches between seasons) |
| P28 (EO32, BL3) | 97 / 861 | 🟠 mate-limited |
| P35 (EO25-A, BL3) | 113 / 887 | 🟢 intact |
| P34 (EO18-7 + EO18-8, BL3) | 523 / 1 150 | 🟢 intact |
| P16 (EO27-1 + EO27RT, BL1) | 549 / 1 442 | not yet clear (switches between seasons) |

  The table is sorted by mean size. **Every status is represented
  several times** (6 intact, 7 mate-limited including two candidates,
  2 over-producing, 2 not yet clear), which is what the confirmation
  needs. It also holds small intact populations (P43, P39), large
  mate-limited ones (P28, P8, P42) and a large over-producing one (P2),
  the contrasts H1 – H3 need.
  Sizes vary between seasons (P35: 113 against 887), so size is taken
  as the two-season mean, and its variation is tested as well.
- **Mothers and demes.** These 17 populations hold **1 480 mothers
  measured for size and seed yield** (458 in 2025, 1 022 in 2026), in 66
  demes in 2025 and 135 in 2026. Each mother is one occurrence with a
  germplasmID, a deme and a seed set for her size.
- **SRK genotypes.** P34 (32 plants), P42 (74) and P13 (12) already
  have SRK genotypes, so their S-allele diversity can be compared with
  genome-wide diversity (§ 6.4).
- **Isolation.** Distances from each population to its nearest
  neighbors, and the number of populations within pollinator and seed
  dispersal range, are computed from the LEPA database. Only distances
  are reported, never coordinates.
- **Added on 2026-12-01.** P26 (EO29, BL2), P28 and P29 (EO32, BL3)
  gained their second season when their 2026 seed was cleaned: P26 and
  P28, the former candidate sources, are mate-limited, P29 is intact.
  The pilot below was sized on the 14 populations typed before then
  ([`Seed_bulking.md` § 7.3.1](Seed_bulking.md#731-reproductive-type-of-every-population)).


### Preliminary observation: empty seeds in the mate-limited model (logged 2026-12-23)

The phenotypic results of D1 are reported in
[`Sampling_design.md` § 7](Sampling_design.md#7-first-results-germination-and-seed-fill-logged-2026-12-23):
germination of the 91 mothers (§ 7.1), the empty seeds of the
mate-limited model, P36 (§ 7.2), and the updated hypotheses (§ 7.3).
In short, **in the D1 sampling, all 3 mothers of P36 in 2026 and 1 of
its 4 mothers in 2025 produced mostly unfilled seeds** (4 of 7), from
four slick spots in both demes; P36 lots outside D1 show the same
([`tables/seed_fill_log.tsv`](tables/seed_fill_log.tsv)). The working
hypothesis (Sven): plants of P36 have shifted to self-compatibility,
and **selfed embryos abort** (inbreeding depression), so the few filled
seeds are outcrossed. This adds a fourth outcome to the three of
§ 2.2: **self-compatible with inbreeding depression**, which seed set
by weight reads as mate-limited.

**What it means for the genomics:**
- **Pools of filled seeds see only the survivors.** If selfed embryos
  abort, the filled seeds are mostly outcrossed, and the pools will
  show outcrossing near 1 even where most ovules were selfed. Selfing
  is then measured by the **share of empty seeds per mother** (counted
  for every D1 lot, `Sampling_design.md` § 7.4), not by the pools; the
  pools test the other half of the hypothesis: the filled seeds are
  outcrossed, sired by plants of the surrounding demes.
- **Empty seeds carry only the mother's coat DNA,** so only filled
  seeds are pooled, and a mother stays in the pilot only if at least
  50 filled seeds are found (§ 7.2).
- **Over-producing populations (P2, P37):** if their selfed seeds are
  filled, the pools see the selfing; a seed-fill count there tells the
  two kinds of self-compatibility apart.
- **Mating among relatives** (self-incompatibility intact) would also
  abort embryos; the pools separate it from selfing through the
  relatedness of the fathers to the mother.

---

## 4. Sampling

### 4.1 Unit: seeds of one phenotyped mother

The sampling unit is the **mother**: one occurrence measured for size
and seed yield, with a germplasmID and a known deme. **No mother tissue
is used.** Her genotype is recovered from her seeds, because every seed
carries one of her two copies of each gene, and the seed coat is her
own tissue.

**Design A: 50 seeds per mother, split into two sub-pools.** Each
mother's 50 seeds are split at random into two sub-pools of 25 seeds, A
and B. Each sub-pool is ground, extracted and sequenced as one library
(about 4×, § 5.3), so each mother costs two libraries.

**Why 25 seeds per sub-pool.** The extraction kit needs **10 – 40 mg
of tissue**. A cleaned seed weighs about 0.43 mg (the LEPA DB's
seed-count model), so 25 seeds hold about 11 mg: the smallest pool
inside the kit's range (10 seeds, about 4 mg, are below it). With the
lab's robot, 25 whole seeds gave **500 – 670 ng** of DNA (seed-coat
test, § 5.3), well above the 100 ng at which Illumina DNA Prep
normalizes library yield. The kit's input range is the lab limit that
sets the sub-pool size.

```
 Mother's seed lot (germplasmID; known deme and seed set for size)
                     │
          take 50 seeds at random
          ┌──────────┴──────────┐
     sub-pool A            sub-pool B
      25 seeds              25 seeds
          │                     │
   one DNA extraction    one DNA extraction
   one library, ~4×      one library, ~4×
```

This split is the only "subsampling" done in the lab. Elsewhere in this
document, subsampling means drawing fewer *mothers* by computer to find
how many are needed (§ 4.2, § 7.1).

**What is inside one seed.** The species is an allotetraploid with two
subgenomes. We assume each subgenome is inherited like a diploid
(§ 5.2), so everything below applies **per subgenome**, where every plant
has 2 copies of each gene.

```
        seed coat  ── mother's own tissue: her 2 copies of every gene
   ┌───────────────┐
   │   ┌───────┐   │
   │   │embryo │   │ ── the offspring: 1 copy from mum (egg) + 1 copy from dad (pollen)
   │   └───────┘   │
   └───────────────┘   (Brassicaceae seeds keep very little endosperm; it is ignored)
```

| Part of the seed | Copies of a gene | From |
|---|:-:|---|
| Embryo | 1 | **mum**: one of her 2 copies, chosen at random (Mendel) |
| Embryo | 1 | **dad**: one of his 2 copies, or mum again if the seed is selfed |
| Seed coat | 2 | **mum**: her full genotype (about a third of the seed's DNA, measured below; kept in the first pilot) |

**What one sub-pool of 25 seeds holds.**

| | Mum | Dads |
|---|---|---|
| Gene copies in 25 embryos | 25, all drawn from her 2 | 25, drawn from 1 to 25 fathers |
| Plus seed coats (whole seeds) | her genotype again | — |
| **Share of the DNA** | **about 67 %** | **about 33 %** |

- **Mum is sampled over and over.** 25 draws from her 2 copies in each
  sub-pool (50 over both), plus the seed coats, show her full genotype.
  This is why **no mother tissue is needed**.
- **Dads are sampled thinly.** Each seed adds a single copy from its
  father, and there are 1 to 25 fathers per sub-pool (up to 50 over
  both).
- **The shares do not depend on the number of seeds.** With more seeds,
  each father's copy is a thinner slice of the paternal 33 %: about
  1.3 % of the pool per seed with 25 whole seeds (2 % with embryos
  alone). These use the measured seed-coat share (a third of the DNA,
  below) and assume equal DNA per seed.

**Why the mother's share of the pool DNA matters.** When 25 seeds are
ground together, the DNA in the tube is a mix of embryo DNA (half
mother, half father) and seed-coat DNA (all mother). How much of the
pool is mother and how much is father therefore depends on how much
DNA the seed coat holds:

| Seed coat's share of the DNA | Mother's share | Fathers' share |
|:-:|:-:|:-:|
| 0 % (embryos only) | 50 % | 50 % |
| 10 % (the earlier assumption) | 55 % | 45 % |
| **about 33 % (measured, whole seeds)** | **about 67 %** | **about 33 %** |
| 40 % | 70 % | 30 % |

**The seed coat holds about a third of the DNA (measured).** Peggy
extracted, with the lab's robot, whole seeds and the seed coats peeled
from the same number of seeds (25, 35 and 45) of two P19 mothers
(§ 5.3). The coats gave 32 % of the whole seeds' DNA over all six
pairs, and 31 – 37 % at 25 seeds, the cleanest comparison (35 and 45
whole seeds saturate the kit). So in a whole-seed pool, the mother is
about **33 % + 67 % / 2 ≈ 67 %** of the DNA. The six pairs range from
11 % to 52 %; how much of that spread is real variation between
mothers, and how much is extraction noise, is not yet known.

The family model (§ 6.3) decides how outcrossed a mother is by counting
the **fathers' alleles** (alleles she does not carry) in her pools,
against what it expects. Take a marker where the mother is XX and all
25 seeds are outcrossed to fathers carrying Y:
- if the seed coat holds **10 %** of the DNA, Y makes up about **45 %**
  of the pool, as the model expects: fully outcrossed;
- if it really holds **40 %**, Y makes up only about **30 %**. A model
  that assumes 10 % sees a third fewer father alleles than expected,
  and its only explanation is that some seeds were **selfed**, since a
  selfed seed also carries only the mother's alleles.

**Extra seed coat and selfing look identical in the data:** both add
the mother's alleles and dilute the fathers'. With the wrong share,
outcrossing comes out about 0.3 too low, enough to make intact
populations look self-compatible (over-producing), which is exactly the
call the project needs to confirm. The pools cannot tell the two apart
either: the model cannot recover the true share from the sequence data
(§ 7.1).

Given the right share, the model works equally well with the mother at
55 % or at 70 % of the pool (§ 7.1). The share does not need to be
small, only known, and **stable enough between mothers**: a mother
whose coats hold 40 % instead of 33 % sits at 70 % instead of 67 %,
and her outcrossing reads about 0.06 too low (scaled from the 0.3 of a
15-point error, § 7.1). Averaged over 8 mothers, random differences of
this size mostly cancel; a consistent difference between populations
would not.

**First pilot: whole seeds, with the measured share given to the
model.** Peeling the seed coats off proved slow and to need skill, too
much for about 50 seeds per mother over hundreds of mothers. The first
pilot therefore extracts **whole seeds** (§ 7.2):
- **The share is known from the seed-coat test:** about 33 % coat, so
  the mother at about 67 %. The family model is told this share and the
  status thresholds are set by simulation at it (§ 7.1). Stage 1 can
  repeat the test on more mothers to see how much the share varies.
- **Each father's signal is thinner:** 1.3 % of the pool per seed
  instead of 2 %, a third less paternal DNA at the same depth. In
  simulations of 2 × 25 whole seeds, with the coat's share varying
  among mothers, status was called as well as with embryos (99 %
  against 98 % of populations at 8 mothers, § 7.1).
- **Empty or aborted seeds look like selfed seeds.** A seed with no
  embryo still adds its coat, pure mother DNA, exactly the signal of a
  selfed seed. Sub-pools are built from plump, cleaned seeds only.
- **DNA is plentiful:** 25 whole seeds gave 500 – 670 ng.

**Embryos without seed coats remain the cleaner option** if whole seeds
fail the pilot (§ 8):
- **the mother is exactly 50 % of every pool, by design,** so no
  lab-measured share is needed and status thresholds are set once;
- **empty seeds are seen at the bench** and replaced;
- **DNA is still sufficient:** by difference, 25 embryos hold about
  300 – 460 ng (whole seeds minus coats);
- **the cost is bench time and skill:** peeling needs the seed to take
  up water (a short, cool soak), not to germinate, so dormancy does not
  matter, but each seed takes time.

**The coats are a free sample of the mother.** Pooled per mother, the
peeled coats of the seed-coat test can be sequenced to check the
mother's genotype inferred from her seed pools (§ 7.2).

**Mum against dad at one gene.** Take a gene with two alleles, X and Y,
read as a pair of k-mers (§ 6.2):

- **If mum is XY**, both X and Y are common in every pool, whatever her
  mates carry. The dads' copies only tilt the pool slightly toward X or
  Y.
- **If mum is XX**, any **Y in the pools must come from a dad**: a
  *foreign allele*. Markers where mum is homozygous are where the dads
  show up, and across hundreds of thousands of markers there are plenty
  of them.

So mum is the alleles present at high frequency **in both pools**, and
the dads are the alleles **mum does not carry**, at low frequency. With
embryos only, the levels are (with whole seeds, the coat adds a third
more of the mother, so the dads' column shrinks from 0 – 50 % to
0 – 33 %):

| Mum | Y from mum | Y from the dads | Y in the pool |
|---|:-:|:-:|:-:|
| XX | 0 | 0 – 50 % | 0 – 50 % |
| XY | 25 % | 0 – 50 % | 25 – 75 % |
| YY | 50 % | 0 – 50 % | 50 – 100 % |

**Mum is a backbone, the dads sit on top.** Because it is always the
same mother, her k-mers get depth from **every seed**, at every marker,
in both sub-pools: a stable, predictable level (with whole seeds, about
67 % of the reads where she is homozygous, 33 % per allele where she is
heterozygous; 50 % and 25 % with embryos only). The dads' share is
spread among different fathers. A dad's k-mers get depth only from the
seeds he sired, about 1.3 % per seed (2 % with embryos only), so with
many dads no
single dad builds up, and they turn up in A or B more or less at
random. Two limits:
- **one or two dads can build up too.** A dad who sired most seeds
  reaches up to 33 % (50 % with embryos only), close to the mother. Mother and dads are therefore
  fitted together (§ 6.3), and the two sub-pools tell them apart: the
  same dad's k-mers appear in both A and B;
- **the backbone shows over many markers, not at one.** At about 2.4
  reads per marker, even the mother's alleles are read about once each.
  Her genotype emerges from hundreds of thousands of markers combined.

These levels, mother's backbone plus the dads' foreign alleles, are
what the family model reads (§ 6.3); [Figure G1](#fig-g1) (§ 2.2) shows
how the dads' alleles differ between the three hypotheses.

**Why two pools: counting the dads.** A foreign allele proves that a
dad exists. It does not say **how many dads** there were. The split
does, because the seeds go to A and B at random:

| Mating | Foreign alleles in A | Foreign alleles in B | Reading |
|---|---|---|---|
| 🔴 **Selfing** (over-producing) | none | none | the "dad" copy is mum's own: outcrossing about 0 |
| 🟠 **One or few dads** (mate-limited) | his or their alleles | **the same** alleles | A and B share fathers: high correlated paternity |
| 🟢 **Many dads** (intact) | some alleles | **mostly different** alleles | A and B rarely share a father: low correlated paternity |

```
 selfing                one or few dads           many dads
 marker: 1 2 3 4 5 6    marker: 1 2 3 4 5 6       marker: 1 2 3 4 5 6
 A:      · · · · · ·    A:      Y · Y · · Y       A:      Y · · Y · ·
 B:      · · · · · ·    B:      Y · Y · · Y       B:      · Y · · · Y
 (Y = foreign allele at a marker where mum is XX; · = mum's allele only)
```

- **Outcrossing rate:** how many foreign alleles there are, against
  what the population's allele frequencies predict.
- **Correlated paternity:** the chance that a seed in A and a seed in B
  have the same father. Its inverse is the mother's **effective number
  of fathers**. A and B are two independent samples of the same family,
  and how much their *paternal* parts agree measures how concentrated
  her pollen pool is.

Mum and dads are estimated together, not one after the other: calling
mum first lets a single dad's alleles pass as hers. The joint model is
described in § 6.3.

**Why 2 × 25 seeds and not another split.**

| Option | Libraries per mother | What it gives | What it loses |
|---|:-:|---|---|
| 1 pool of 50 seeds | 1 | mum's genotype; foreign alleles (outcrossing) | cannot tell one dad from many at 4× |
| **2 pools of 25 seeds (design A)** | **2** | mum's genotype, outcrossing, **number of dads**, up to about 50 dads per mother; about 11 mg and 500 ng per pool, inside the kit's range | 60 seeds per mother with the 10 kept; each seed is a thinner slice of the DNA |
| Single seeds | 1 per seed | each seed's dad: full paternity | many times the cost: a fraction of the mothers |

**More seeds, thinner slices.** In a sub-pool of 25 whole seeds, each
dad's copy is about 1.3 % of the DNA (2 % with embryos only). At about
2.4 reads per marker (§ 7.3), a given seed's paternal copy is read
about once in thirty markers.
The signal never comes from a single read: it comes from combining
hundreds of thousands of markers in the model. In exchange, 2 × 25
seeds give:
- **50 paternal gametes per mother,** for the pollen pool, the
  population's allele frequencies (§ 6.4) and the effective number of
  pollen donors (§ 6.6);
- **625 seed pairs between A and B,** from which correlated paternity
  is estimated.

Simulations of whole populations with this design and the measured
depth show that it calls reproductive status reliably (§ 7.1).

**What the pools tell us about the population.** The two halves of
every pool sample different parts of the population:

- **mum's copies** sample the plants that set seed, the **mothers**;
- **dads' copies** sample the plants whose pollen arrived, the
  **pollen pool**, including pollen from other demes.

One mother's two libraries therefore give her genotype, how she mated,
and a sample of her population's pollen. Across mothers, these build:
- the population's diversity (mothers and fathers together);
- inbreeding (mothers' genotypes);
- the effective number of fathers;
- pollen connectivity between demes: whose dads turn up where
  (§ 6.3 – 6.5).

**Seed available.** Seeds are taken only from cleaned lots, keeping
**at least 10 seeds in every envelope**, so a mother qualifies with 60
seeds or more (50 used, 10 kept). Mothers whose seed is already
reserved for SRK genotyping are not used, so this project draws on no
other project's seed. In the 17 typed populations (LEPA DB of 2026-12-01),
**1 251 of the 1 415 mothers with cleaned seed qualify** (1 355 would
at 30 seeds). **P10 is the only population short of seed:** 6 of its 22
mothers qualify, none in 2026; there, the 10 seeds kept can be reduced
or the sub-pools made smaller, with the fit told the number of seeds. The pilot needs only 4 mothers per population and season
(§ 7.2).

### 4.2 Mothers across demes and populations

Within each population and season:

- mothers are spread across demes in proportion to the deme's fertile
  plants, with **at least one mother per deme** holding two or more
  fertile plants;
- within a deme, mothers are drawn **at random** among qualifying lots;
- **both seasons are sampled** (2025 and 2026 cohorts), so each
  population gives a temporal comparison (Ne, § 6.6) and a check that
  the breeding system is stable across seasons.

**How many populations and mothers.** The confirmation is made
population by population, so every typed population is sampled with
enough mothers to call its status (8, below). H1 – H3 are tested
*across* populations, so for them the number of populations matters
most: sampling every typed population also lets size and status vary
independently (§ 3).

**Within a population, the number of mothers is set by the demes, not
by population size.** The simulations of § 7.1 sampled 4 to 20 mothers
from populations built on six real deme structures, from 12 plants in
one deme (P6) to 1 442 plants in 29 demes (P16). They show:

| Estimate | Mothers needed | Depends on population size? |
|---|---|---|
| Diversity (He, within ± 5 %) | **4** | no |
| Reproductive status (intact, mate-limited, over-producing), 97 – 99.7 % correct | **8** | no |
| Outcrossing and correlated paternity (within ± 0.10, once their bias is calibrated) | **4 – 8** in intact populations; **8 – 20** in mate-limited and over-producing ones, where the number of fathers and selfing vary among mothers | partly: some large populations with many demes need more than 20 |
| Breeding Ne, pollen movement between demes | about 12 per season | through the number of demes |

**Rule, per population and season:**
1. **at least 8 mothers**, and about **12 per season** in the full study;
2. in small populations (P6, P36), **all mothers** with enough seed;
3. in large populations, mothers **spread across demes** in proportion
   to their fertile plants, at least one per deme of 20 or more plants,
   and **2 – 3 mothers in the largest demes**. These separate
   differences within and between demes, and inform the relatedness
   between mothers and their mates that the family model uses
   (θ, set from the differentiation between demes, § 6.3).

The pilot takes 8 mothers per population, 4 per season (§ 7.2). It
also measures the two unknowns that set the final numbers: how
differentiated the demes are, and how much mothers differ in
outcrossing and number of fathers.

---

## 5. Sequencing

### 5.1 Genomic features of the species

Slickspot peppergrass has no reference genome. The genomic features
needed to design the sequencing come from the genome skims of
[Buerki et al. (2026)](#ref-buerki2026): 44 *L. papilliferum* individuals
(seedlings grown from the seed of field mothers, one or two per EO, from different mothers), sequenced with
Illumina 2 × 150 bp reads on a HiSeq X or NextSeq 1000, and analyzed
with k-mers (k = 21, Jellyfish and GenomeScope 2).

| Feature | Value | Use in this project |
|---|---|---|
| Ploidy | allotetraploid (two subgenomes) | analyses treat each subgenome as diploid (§ 5.2) |
| Haploid genome size (1C) | **596 Mbp** on average (534 – 623 Mbp) | converts depth to sequencing effort |
| AABB k-mer genotypes (fixed differences between the two subgenomes) | **9.3 %** | excluded from mating analyses; used to test disomy |
| AAAB genotypes (exchanges between subgenomes) | **0.36 %** on average (up to 3.75 %) | segmental allopolyploidy; excluded |
| ABCD genotypes | 1.26 % | — |
| Plastome | 153 919 bp (Bea, EO27) | maternal marker for seed-mediated connectivity |
| k-mer coverage needed for genome size | ≥ 15 (kcov) | the reference panel meets this; the seed pools do not need to |
| Raw data | **NCBI BioProject PRJNA1305001**, 44 runs, 20 – 75 Gbp each | reference panel of k-mers (§ 6.2) and depth calibration (§ 7.3) |

**What the published data add.** These 44 deep skims (k-mer coverage
about 15 – 50) are the genomic data the seed pools lack. They give the
catalog of variable k-mers and their classes (§ 6.2), the error profile
of k-mers at low depth, and a baseline of individual genotypes in the
same EOs. The project therefore needs no deep sequencing of its own.

**Data on hand.** The full analysis of the article is archived on the
lab's Slickspot_WGS drive:
- Trimmomatic-trimmed reads of every sample;
- full-depth Jellyfish tables (k = 21, canonical) and their histograms;
- GenomeScope 2 fits (p = 4);
- Smudgeplot k-mer pairs (KMC, `smudge_pairs`) for samples 34 (EO70),
  35_S2 (EO76) and 77_S4;
- plastomes assembled with GetOrganelle for 62 samples.

The calibration of § 7.3 starts from these files.

### 5.2 Inheritance

The species is an allotetraploid. We **assume disomic inheritance**: the
two subgenomes pair separately at meiosis, so each one behaves as a
diploid. A preliminary Smudgeplot gives AB pairs at 0.47 and AABB at
0.32, consistent with two subgenomes, each with diploid heterozygosity.
Under this assumption, the mating analyses use only **AB-class k-mer
pairs**: two k-mers that differ by one base and whose coverage says they
are alleles of one subgenome, not homeologs. AABB pairs (fixed
differences between subgenomes) carry no mating signal, and AAAB pairs
(exchanges between subgenomes, segmental allopolyploidy) break the
diploid model. Both are excluded. A separate dataset will test disomy;
under tetrasomic inheritance, AABB k-mers would be missing from about
one in six gametes.

### 5.3 Depth and libraries

**Low depth, many mothers.** Each sub-pool is sequenced to **about 4×
nuclear coverage**: about 2.5 Gbp of raw reads (2 × 150 bp) per library,
at a genome of 596 Mbp. "4×" counts reads against one 596 Mbp genome
copy. Reads spread over the four copies of the tetraploid, so the
calibration measures **about 2.3 reads per marker**, about one per gene
copy (§ 6.2, § 7.3). A library at 30× would cost about eight times as
much in sequencing and buy no precision (§ 7.1). At 4×, **library
preparation, not sequencing, is most of the cost** (§ 7.4), so the
choice of library protocol matters most.

- **DNA extraction from whole seeds** with the lab's robot (data
  below; method in § 4.1). The 25 seeds of a sub-pool are ground
  **together**, so every seed is represented. Embryos without their
  seed coats remain the alternative (§ 4.1).
- **Libraries.** Illumina DNA Prep (bead-linked Tn5). At **≥ 100 ng of
  input**, the beads normalize library yield, so about 300 libraries
  come out at similar concentrations without quantifying each one.
  Below 100 ng the kit still works (down to about 1 ng), with more PCR
  cycles. A homemade Tn5 prep (1 – 10 ng) is the low-cost alternative.
  Dual unique indexes, so hundreds of libraries can share one run.
- **Sequencing.** **Illumina**, paired-end 2 × 150 bp on a high-output
  instrument, with libraries pooled to about 2.5 Gbp each. Depth is
  checked after a first shallow run and topped up where needed.

**Why Illumina, not the lab's MinION.** A MinION flow cell can carry 96
barcoded samples, but it gives about 10 – 30 Gbp, while 96 libraries at
4× need about 240 Gbp: each library would get only 0.2 – 0.5×, too
little to see the fathers. Reaching 4× would take 20 – 50 flow cells,
more than Illumina sequencing (about $12 per library). Nanopore reads
also carry about 1 % errors per base, so about one 21-mer in five is
wrong (about one in fifty with Illumina), and its barcoding kits need
more input DNA. Illumina reads also match the article's skims, from
which the marker catalog is built (§ 6.2). The MinION remains useful for
quick checks and for the **mother's plastome** from each seed pool:
plastid DNA has so many copies that even 0.2× nuclear depth covers the
plastome deeply.

**Preliminary data: DNA yield from seeds.** Pools of 20, 50 and 100
seeds were extracted with the lab's spin-column kit, eluted in 100 µL
and measured by Qubit (double-stranded DNA only):

| Seeds extracted | Concentration (ng/µL) | Total DNA (ng, 100 µL) | DNA per seed (ng) |
|:-:|:-:|:-:|:-:|
| 20 | 3.95 | 395 | about 20 |
| 50 | 18.2 | 1 820 | about 36 |
| 100 | 13.5 | 1 350 | about 14 |

- **Seeds yield about 20 – 36 ng of DNA each.** One seed holds about
  0.4 mg of tissue, and each cell of this allotetraploid about 2.4 pg of
  DNA.
- **100 seeds saturate the kit:** yield per seed drops by more than
  half (too much tissue for the lysis buffer or column). About 50 seeds
  is close to the kit's best.
- **20 seeds yield less per seed than 50.** Small pools may grind or
  lyse less efficiently, so small pools are tested directly rather than
  extrapolated.

**Seed-coat test (robot extractions, December 2026).** Peggy
extracted, from each of two P19 mothers (2025 seed lots of about 1 900
and 1 200 seeds), whole seeds and the seed coats peeled from the same
number of seeds, at 25, 35 and 45 seeds. Eluted in 100 µL, measured in
ng/µL (the sheet's column reads µg/µL). Data:
[`tables/Seed coat_DNA quantity experiment - Sheet1.csv`](tables/Seed%20coat_DNA%20quantity%20experiment%20-%20Sheet1.csv).

| Seeds | Whole seeds (ng/µL), mother 1 / 2 | Seed coats (ng/µL), mother 1 / 2 | Coats as % of whole seeds |
|:-:|:-:|:-:|:-:|
| 25 (about 10 mg) | 5.0 / 6.7 | 1.9 / 2.1 | 37 % / 31 % |
| 35 (about 14 mg) | 13.7 / 10.7 | 3.7 / 1.2 | 27 % / 11 % |
| 45 (about 18 mg) | 13.8 / 10.7 | 7.2 / 3.3 | 52 % / 31 % |

- **The seed coat holds about a third of the DNA:** 32 % over all six
  pairs, 31 – 37 % at 25 seeds. In a whole-seed pool the mother is
  therefore about 67 % of the DNA (§ 4.1).
- **25 whole seeds give 500 – 670 ng** (20 – 27 ng per seed), in line
  with the spin-column data above.
- **35 and 45 whole seeds give the same yield** (1.07 – 1.38 µg): above
  about 14 mg the robot's extraction saturates. This is also why the
  coat share at 35 and 45 seeds is less reliable than at 25.
- **Seeds weighed 0.36 – 0.42 mg each,** close to the DB's 0.43 mg.

**What this means for the sub-pools.** The kit is specified for 10 –
40 mg of tissue, and the preliminary pools agree with it: 100 seeds
(about 43 mg) saturated the column, 50 seeds (about 21 mg) gave the
best yield per seed, and 20 seeds (about 8.5 mg, below the range) gave
less per seed. A sub-pool of 25 seeds (about 11 mg) is the smallest
inside the range; with the robot it gave **500 – 670 ng** (seed-coat
test), five times the 100 ng at which DNA Prep normalizes library yield,
leaving margin for losses, a cleanup to improve purity, or a repeat.

**Design: 2 × 25 seeds per mother** (50 seeds, 60 with the 10 kept in
the envelope). The sub-pool size is set by the kit's input range, a lab
limit: below it, yield per seed drops and libraries below 100 ng would
need their own quantification and more PCR cycles, which brings more
duplicates and uneven yields across about 300 libraries. The design
fits 1 251 of the 1 415 mothers of the 17 typed populations; P10 is
short of seed (§ 4.1). Sequencing cost is one library per sub-pool,
whatever the number of seeds in it.

**One nanogram is enough to represent the 25 seeds:** it holds about
400 genome copies, about 16 per seed, while 4× reads only a few copies
at any site. Representation depends on grinding the seeds evenly, not on
the amount of DNA. One seed is likewise enough for a library, so the
single seeds could be sequenced directly if ever needed.

---

## 6. Bioinformatics and analyses

**From reads to objectives.** One pipeline feeds the primary objective
and the four secondary ones:

| Objective | Unit | Data from the pools | Approach | Main outputs |
|---|---|---|---|---|
| **1. Breeding system and status (§ 6.3), primary** | mother, population | sub-pools A and B | joint family model; status from thresholds set by simulation | outcrossing, correlated paternity, fathers; status from genetics vs phenotyping |
| 2. Diversity (§ 6.4) | population, deme, mother | allele counts on the shared catalog | allele frequencies and frequency spectrum from counts | He, nucleotide diversity, polymorphic markers, mothers' F |
| 3. Connectivity (§ 6.5) | pairs of demes, populations, EOs, BLs | population allele frequencies; fathers' foreign alleles; plastid reads | differentiation for pools; assignment of fathers; plastome haplotypes | FST, isolation by distance, pollen immigration, pollen vs seed flow |
| 4. Ne (§ 6.6) | population | 1 – 3 plus seed output from the phenotyping | three time scales | long-term Ne, breeding Ne (Nb), Nb / N |
| 5. Diversity against size and status (§ 6.7) | population | all of the above | regressions on size, isolation, status | tests of H1 – H3 |

**Counts, not genotype calls.** At about 2 reads per marker per
sub-pool, no single marker can be genotyped. Every estimate is computed
from allele counts with their sampling noise (genotype likelihoods),
summed over hundreds of thousands of markers. The calibration shows this
works: a plant's genotype fractions estimated at 4× are within 0.02 of
those at 10× (§ 7.3).

### 6.1 Reads

1. **Cleaning:** Trimmomatic, as in
   [Buerki et al. (2026)](#ref-buerki2026) (adapters, quality).
2. **Contamination:** Kraken2 against bacteria, fungi and human, since
   seed coats carry microbes.
3. **Organelle k-mers:** all 21-mers of the plastomes (62 assembled
   with GetOrganelle in [Buerki et al., 2026](#ref-buerki2026), both
   strands) and, ideally, of the mitochondrial genome are removed from
   the marker catalog (§ 6.2).
   - In leaves, plastid DNA has hundreds of copies per cell, so its
     k-mers sit far above nuclear coverage and Smudgeplot's upper cutoff
     already drops them: only 12 of 1.66 million candidate markers of
     sample 34 were plastid.
   - **In seeds, embryos carry far fewer plastids.** Plastid k-mers can
     then fall *inside* the nuclear coverage range and pass as markers,
     or as foreign alleles. They must be removed by sequence, not only by
     coverage. The plastid share of seed DNA is measured from the pilot
     pools (§ 7.2).
   - The plastid reads themselves give the **mother's plastome
     haplotype**, since all her seeds carry it (§ 6.5).

### 6.2 Reference-free markers: the k-mer catalog

**From k-mers to alleles.** The article's distances use a
presence/absence matrix of k-mers (kmtricks). Alleles and paternity need
two more things: **counts**, and knowing **which k-mers are two alleles
of the same site**. A SNP changes every 21-mer that overlaps it, so its
two alleles appear as **two k-mers identical except at one base**:

```
allele X:  ...ACGTTGCAAGT C TGGACATTGCA...   →  k-mer  GCAAGTCTGGACATTGCAAGT
allele Y:  ...ACGTTGCAAGT T TGGACATTGCA...   →  k-mer  GCAAGTTTGGACATTGCAAGT
                         ↑ SNP
```

In any library, the count of k-mer X is the number of reads carrying
X, and likewise for Y. **One pair is one biallelic marker with allele
counts**, the input of the family model (§ 6.3). Canonical counting
(`jellyfish count -C`) merges the two DNA strands.

**Building the catalog (once, from the deep skims).**
1. **Find pairs:** Smudgeplot's `smudge_pairs` on the full-depth k-mer
   counts, as already run in [Buerki et al. (2026)](#ref-buerki2026).
2. **One pair per SNP:** a SNP produces up to 21 overlapping pairs, one
   per position in the k-mer. Only pairs differing at the **central
   base** (position 11) are kept; otherwise one SNP counts 21 times.
3. **Classify by coverage,** with kcov the coverage of one gene copy:

| Pair type | Coverage of each k-mer | Sum | Use |
|---|---|---|---|
| **AB**: two alleles within one subgenome | 1 × kcov each | about 2 × kcov | **kept: mating marker** |
| AABB: difference between subgenomes | 2 × kcov each | about 4 × kcov | dropped; disomy test only |
| AAAB: exchange between subgenomes | 3 × and 1 × kcov | about 4 × kcov | dropped |
| Repeats, organelles | far higher | — | dropped |

4. **Remove organelle k-mers** (§ 6.1).
5. **Pool across plants and populations** (below).

**First catalog (sample 34, EO70, P42):**

| Step | Pairs |
|---|--:|
| All Smudgeplot pairs | 33 923 524 |
| One per SNP (central base) | 1 664 863 |
| Plastid | 12 |
| **AB: mating markers** | **773 489** |
| AABB / AAAB | 704 967 |
| Unclassified (repeats, errors) | 186 395 |

The coverage sums form two clean peaks, at about 2 × and 4 × kcov. AB
pairs have a median allele balance of 0.47, as expected for two
alleles. **One plant alone gives about 770 000 markers**, 26 times the
30 000 assumed in the simulations. Script:
[`Scripts/genomics/build_catalog.py`](Scripts/genomics/build_catalog.py).

**A shared catalog, not one plant's.** A catalog from one plant holds
only the sites where *that plant* is heterozygous. It is a ruler
centered on its EO:
- variation absent from that plant is never measured, even if common
  elsewhere;
- plants and populations close to it score more diverse, purely because
  of the ruler. Bea (EO27RT) is heterozygous at only 21 % of the sites
  where plant 34 (EO70) is (§ 7.3). That figure measures Bea against
  EO70, not Bea's own diversity.

Comparing diversity between populations (H1 – H3) therefore needs a
**union catalog**, where a site enters if it is AB in any source:
1. **Deep skims of the article:** 44 seedlings from 30 EOs, each grown
   from the seed of a different field mother; 14 EOs have two seedlings,
   from mothers chosen as far apart as possible within the EO. Smudgeplot on each full-depth run needs about 128 GB of
   memory (Borah).
2. **A catalog per population, from all its pools combined** (below).

**Check:** diversity comparisons are repeated with a catalog that
leaves out each population's own discoveries, so no population is
measured on a ruler built from itself.

**One catalog for every pool, not one per pool.** The mother's
zygosity, which the count of fathers depends on, is not read from a
catalog of her own. It is estimated **per pool, at the catalog's
markers**, by the family model (§ 6.3). A catalog per pool would not
work:
- **a pool is too shallow to build one.** Finding k-mer pairs and
  telling alleles from errors and repeats by their depth needs deep
  coverage (k-mer coverage 15 – 50 in the article's skims), not about
  2.4 reads per marker;
- **a pool mixes the mother and her mates,** so pairs found in it would
  not describe the mother anyway;
- **every pool needs the same markers:** the fathers' expected alleles
  come from the other mothers' pools of the population (§ 6.3), and
  diversity and FST compare populations on one ruler.

**A catalog per population, from all its pools combined.** One pool is
shallow, but a population's 16 libraries together (8 mothers × 2
sub-pools × 2.5 Gbp, about 40 Gbp) give about **38 reads per marker**,
over about 100 genomes (mothers and fathers). That is deep enough to
find the population's own variants, including those absent from the
seedlings of the union catalog, with no extra sequencing:
1. **Combine** the k-mer counts of all the population's libraries.
2. **Find pairs** differing at the central base (step 2 above).
3. **Classify by coverage** as above. The two alleles of one subgenome
   still sum to about 2 × kcov (two gene copies per genome), whatever
   their frequency. Only the allele-balance rule changes: in a
   population, an allele can be rare, so balance is not required. A
   rare allele must instead be seen in the pools of at least two
   mothers, which separates it from a read error (0.05 % per base).
4. **Add** the new markers to the union catalog, so every population is
   counted on the same, larger set. Populations with their own markers
   are checked with the leave-one-out comparison above.

This matters most for the primary goal: the more markers where a
mother is homozygous, the more places her fathers' alleles can show.

**Marker quality filters** (measured in the calibration, § 7.3). Each
marker is looked up as **four k-mers**: allele X, allele Y and the two
other bases at the SNP. A plant has four gene copies, and other copies
can match the flanks:

| Filter | Signal | Share of markers (other EOs, 10×) | Why it matters |
|---|---|---|---|
| Repeats and paralogs | any of the four k-mers far above the expected depth (> 5 ×) | 1.2 % | false foreign alleles at high counts |
| **Third k-mer** | one of the two other bases has real counts, rising with depth (homeolog with identical flanks, third allele, paralog) | about 1 % | in a seed pool, a third copy carried by the mother looks like a foreign allele in **both** sub-pools, as if one father sired many seeds: it inflates correlated paternity. At 2 reads per marker, one library catches only half of them, so the filter uses all libraries of a population together |
| Flank mismatch | marker absent (another SNP or an indel within 10 bases) | 9 – 11 % of plant-34 markers absent in plants of other EOs | fewer markers per plant; handled by the union catalog |

**Counting the catalog in every library.** Each seed-pool library is
counted with `jellyfish count -C -m 21`, and the catalog k-mers are
looked up (`jellyfish query`). This gives a table of marker × library ×
(X count, Y count). Alternatively, kmtricks in count mode, restricted to
the catalog, gives the article's distance matrix and the allele counts
in one run.

**Caveats specific to k-mers:**
- a second SNP within 21 bp changes the k-mer, so that allele is not
  counted (allele dropout); allele balance in heterozygous mothers flags
  it;
- read errors at the SNP base create false foreign alleles. Measured
  in sample 34 at its own markers, the error is about **0.05 % per wrong
  base per read** (about 0.15 % over the three wrong bases). In other
  plants, raw other-base counts are ten times higher (0.45 % of reads):
  mostly real third copies, removed by the filter above;
- **reads per marker:** a 2.5 Gbp sub-pool gives about **2.3 reads per
  marker** (both alleles together), about one per gene copy. Reads
  spread over the four copies of the tetraploid, and a k-mer counts only
  when all 21 bases fall in one read.

### 6.3 Mother, fathers, breeding system and status (primary objective)

**The model.** For one marker with alleles X and Y, the share of Y in a
sub-pool of *n* = 25 seeds (embryos only) is

> share of Y = (1 / 2*n*) × Σ over the *n* seeds of (Y copies in the egg + Y copies in the pollen)

- **the egg** is one of the mother's two copies, drawn at random: the
  mother is in every seed;
- **the pollen** is the mother's own copy again if the seed is selfed
  (selfing rate *s* = 1 − outcrossing), or else one copy from the
  seed's father;
- **the fathers** are drawn from the population's pollen at its allele
  frequency (corrected for relatedness to the mother, θ, below). Two
  seeds share a father with probability *r*p, the **correlated
  paternity**; its inverse is the effective number of fathers;
- with seed coats kept, the coat adds the mother's two copies with
  share *c*: share of Y = *c* × (mother's Y copies / 2) + (1 − *c*) ×
  the embryo share. Measured: *c* ≈ 0.33 with whole seeds (§ 4.1, § 5.3);
  with embryos only, *c* = 0;
- **reads** sample this share: the Y reads at a marker follow a
  binomial draw from its reads, with a small k-mer error.

The three statuses leave different patterns of foreign alleles in the
pools ([Figure G1](#fig-g1), § 2.2):
- **intact:** many foreign alleles, each from one seed (about 1.3 % of
  a whole-seed sub-pool, 2 % with embryos only), in A or in B
  independently;
- **mate-limited:** foreign alleles from several seeds per father (in
  steps of one seed's share), and the **same** ones in A and B;
- **over-producing:** few foreign alleles: most markers show only the
  mother.

At skim depth (about 2.4 reads per marker), no single marker shows its
level. The model reads these patterns from read counts summed over all
markers.

**How outcrossing is inferred.** Outcrossing is read from the
**foreign alleles** in a mother's pools, alleles she does not carry,
against what full outcrossing would put there.

Two quantities, both between 0 and 1:
- ***t*, the outcrossing rate** (what is estimated): the share of her
  seeds with a father other than herself. *t* = 1: every seed
  outcrossed; *t* = 0: every seed selfed;
- ***q*, the population allele frequency** (known): at a marker with
  alleles X and Y, the share of the population's gene copies that carry
  Y, and so the chance that a pollen grain carries Y. It is measured
  separately at every marker, from the pools of the **other** mothers of
  her population, so her own seeds do not inflate it.

**Expectation.** At a marker where the mother is **XX**, a Y can only
come from a father. A seed is half mother, half father; only outcrossed
seeds have a father other than her; and a father brings Y with
probability *q*. With embryos only, the expected share of Y in her pool
is

> E[share of Y | mother XX] = *t* × *q* / 2

For *q* = 0.10: 5 % of the pool if *t* = 1, 1.25 % if *t* = 0.25.
Selfing does not change allele frequencies, only genotype frequencies,
so this signal exists only where the mother lacks the allele: at her
heterozygous markers, selfed and outcrossed seeds give the same allele
shares.

**Estimator.** Over the markers *i* where she is XX, with *n*ᵢ reads
(sub-pools A and B together), *y*ᵢ of them Y, and *e* the k-mer error
rate (about 0.05 %, § 6.2):

> E[*y*ᵢ] = *n*ᵢ × (*t* × *q*ᵢ / 2 + *e*)
>
> *t̂* = 2 × Σ *w*ᵢ (*y*ᵢ − *e* *n*ᵢ) / Σ *w*ᵢ *n*ᵢ *q*ᵢ

where *w*ᵢ is the probability that the mother is XX at marker *i*. Her
genotype is not known marker by marker at skim depth, so *w*ᵢ comes
from her reads in both sub-pools (her own alleles appear at 25 – 50 % of
the reads in both) and from *q*ᵢ (she carries a rare Y only about
2 *q*ᵢ of the time). Where her genotype is known independently, *w*ᵢ is
0 or 1: in the pilot mothers whose **seed coats** are sequenced
(§ 7.2), or with deeper sequencing.

**Worked example** (round numbers):

| | |
|---|---|
| Markers where she is XX | 100 000, mean *q* = 0.10 |
| Reads at those markers (A + B) | 480 000 |
| Y reads expected if *t* = 1 | 480 000 × 0.10 / 2 = **24 000** |
| Y reads expected if *t* = 0.25 | **6 000** |
| Y reads from errors (0.05 %) | about 240 |
| **Y reads observed** | **18 000** |
| *t̂* | (18 000 − 240) / 24 000 ≈ **0.74** |

No single marker carries the signal, since each has a Y read only now
and then. The estimate comes from tens of thousands of foreign-allele
reads summed over hundreds of thousands of markers, which is why it
works at skim depth. On simulated families with the mother's genotype
known, *t̂* matches the share of seeds actually outcrossed (40 families
per status: 1.00, 1.00 and 0.31 for a true 1.00, 1.00 and 0.31; one
family per status is drawn in Figure G1).

**From mothers to status.** The population's outcrossing is the mean
*t̂* of its 8 mothers, compared with the outcrossing threshold set by
simulation (§ 7.1).

**What *t̂* depends on:**
- **the mother's share of the pool DNA:** with seed coats kept, the
  expectation becomes (1 − *c*) × *t* × *q* / 2, so *c* must be known
  (measured at about 0.33 for whole seeds); with embryos only, *c* = 0
  (§ 4.1);
- **related mates:** a father related to the mother carries her alleles
  more often than *q* implies, so fewer foreign alleles appear and *t̂*
  comes out too low. *q* is then taken from her deme, or corrected by θ
  (below);
- **a reliable *q*:** from the other mothers' pools of her population;
- **the error rate *e*:** small, but subtracted.

**In the family model.** The model below estimates *t* in the same way,
but jointly: it weighs the mother's three possible genotypes at every
marker instead of weighting markers by *w*ᵢ, and fits *t* together with
the number of fathers and their sharing between A and B (correlated
paternity). The simple estimator *t̂* is kept as a **cross-check**: it
uses no family configuration, so a disagreement between the two points
to the model rather than to the data.

A **joint family model** is fitted to the two sub-pools of each mother:

- **Inputs:** allele counts per marker in pools A and B, and population
  allele frequencies from the other mothers of the same population.
- **Model:** for each marker, the mother's genotype (0, 1 or 2 copies)
  and the alleles of the seeds' fathers are summed over, with the
  mother's share of the pool (embryo + seed coat) and k-mer errors
  included. The family configuration that fits best gives the number of
  **selfed seeds** and the number of **fathers** and how they are shared
  between A and B.
- **Outputs per mother:** her genotype at every marker (with a
  posterior probability), her **outcrossing rate**, her **correlated
  paternity** and **effective number of fathers**, and her inbreeding
  (from her genotypes).
- **Per population:** the means and their spread across mothers,
  carried into the status call (below) and the tests of H1 – H3
  (§ 6.7).
- **Pollen pools (TwoGener):** differentiation of the fathers' allele
  frequencies among mothers within a population gives a second estimate
  of the effective number of fathers per population and of how far
  pollen travels between demes.

- **Mating among relatives.** The model assumes a mother's mates are
  random members of the population. In small, drifted demes, she mates
  with relatives, who share her alleles. Fewer foreign alleles then
  appear, and she looks partly selfed and mated to fewer fathers. The
  simulations show this bias (§ 7.1): it does not shrink with more
  mothers. The model therefore lets the fathers be related to the
  mother: their allele frequencies are drawn closer to hers by a
  relatedness coefficient θ (the Balding–Nichols correction; θ is
  the deme differentiation). **θ is set from FST between demes, not
  estimated in the family fit.** FST comes from allele frequencies
  alone (§ 6.5), so it does not depend on the breeding system. θ
  estimated in the fit, by choosing the value with the highest total
  likelihood, is confounded with selfing: selfed seeds also carry
  more of the mother's alleles, so in self-compatible populations the
  fitted θ climbs to its upper limit (0.20) and its bias changes
  direction with selfing. With θ fixed, the bias of outcrossing is
  the same in every population, low by 0.1 – 0.3, and is removed by
  the calibration below (§ 7.1). Fitting the mother's own inbreeding
  instead is confounded in the same way and is not used.
- **The mother's share of the pool DNA must be known** (why: § 4.1). The fit needs
  the share of pool DNA that comes from the mother (embryo half plus
  seed coat). Told the right share, it gives the same results at 55 %
  and 70 %. Told the wrong share, outcrossing drops by about 0.3
  (§ 7.1). **It cannot be estimated from the pools:** extra seed-coat
  DNA and selfed seeds both add maternal alleles, so allele counts
  measure only their product (the outcrossed paternal share). The
  likelihood picks a share near 0 whether the truth is 10 % or 40 %
  (§ 7.1). The share is therefore **measured in the lab**: seed coats
  hold about a third of the DNA, so the first pilot, on whole seeds,
  gives the model a mother at about 67 % (§ 4.1, § 5.3). Extracting
  embryos without their seed coats would fix the share at 50 % by
  design, at the cost of peeling every seed.
- **Paternity assignment.** Sampled mothers are also candidate fathers,
  since their genotypes are known from their own pools. Where most
  plants of a population are sampled (P6, P36: 12 – 16 fertile plants),
  the fathers of each pool can be **identified**, not only counted: at
  markers where mother *i* is XX and plant *j* carries Y, a likelihood
  tests whether *j* explains *i*'s foreign alleles. Shared foreign
  alleles between the pools of different mothers also show pollen-pool
  overlap between demes.

The simulations behind this model are in § 7.1.

**Confirming the predicted status.** This is the primary analysis of
the project:
1. **Status from genetics, blind to the prediction.** Each population
   is called from its mothers' mean outcrossing and correlated
   paternity:
   - **over-producing** if outcrossing is below its threshold;
   - otherwise **mate-limited** if correlated paternity is above its
     threshold;
   - otherwise **intact**.

   Both estimates carry a consistent bias at skim depth, so the
   raw values are not compared with fixed thresholds. Two steps are
   learned from populations simulated with the measured inputs
   (depth, error, mother's share of the pool DNA, θ from FST):
   - **outcrossing is calibrated with correlated paternity.** The raw
     estimate reads lower when a mother has few fathers (0.78 with
     one father, 0.87 with 19, for a true 1.0, whole seeds), so the two estimates
     are combined:
     *t*<sub>cal</sub> = *a* + *b t̂* + *c r̂*<sub>p</sub> + *d t̂ r̂*<sub>p</sub>,
     with *a* – *d* fitted by least squares against the simulated
     truth;
   - **the thresholds** on calibrated outcrossing and correlated
     paternity are chosen to call the most simulated populations
     correctly.

   Both are checked on other simulated populations, never the ones
   they were fitted on (§ 7.1, [Figure G4](#fig-g4)). Resampling the
   mothers of each population gives the confidence of its call.
   Populations whose calibrated outcrossing falls near the threshold
   are reported as borderline (§ 7.1).
2. **Agreement with the phenotyping.** The genetic status is set
   against the predicted status, population by population (14 in the
   pilot), and season by season where both seasons are sampled. The
   result is a table of agreements and disagreements, each
   disagreement read as in § 2.1.
3. **Plant by plant.** Mixed models with mothers nested in demes and
   season as a factor test whether a mother's seed set for her size
   tracks her outcrossing and number of fathers: low seed set with few
   fathers (mate limitation), high seed set with selfing (escape from
   self-incompatibility). This links the genetics to the phenotype
   plant by plant.

### 6.4 Genomic diversity (objective 2)

**Two samples of each population in the same pools.** A mother's pools
carry her own genotype and the pollen gametes of her fathers. Per
population in the pilot:
- **mothers:** 8 genotypes, well measured because each mother is in
  every seed of her pools (§ 6.3);
- **the paternal gamete pool:** about 400 pollen gametes (8 mothers ×
  50 seeds), from more plants than the mothers themselves. The fathers'
  allele counts are what remains after the mother's share is removed.
  They are discounted for correlated paternity, since seeds sharing a
  father are not independent.

Population and deme **allele frequencies** combine the two, each
weighted by the number of independent genomes it represents. All
estimates below use the shared catalog (§ 6.2).

| Estimate | How | Reads on |
|---|---|---|
| **Expected heterozygosity (He)** | from allele frequencies, with an estimator that uses only pairs of reads from different libraries, so low depth does not inflate it (as in the simulations, § 7.1); rarefied to the same number of mothers | how much diversity a population holds (drift baseline) |
| **Allele frequency spectrum (SFS), nucleotide diversity** | the spectrum estimated jointly from allele counts across markers (the genotype-likelihood approach of ANGSD, [Korneliussen et al., 2014](#ref-korneliussen2014), applied to k-mer counts); nucleotide diversity and Watterson's θ from it | rare alleles are lost first after a bottleneck: **Tajima's D > 0** flags a recent decline (§ 2.1) |
| **Polymorphic markers** | share of catalog markers with both alleles in the population, rarefied to the same number of genomes | allelic richness at k-mer markers |
| **Mothers' inbreeding (F)** | each mother's heterozygosity (from her genotype posteriors) against the expected heterozygosity of her population without her | the signature of selfing (H3) |
| **S-allele vs genome-wide diversity** | SRK S-allele counts ([`Seed_bulking.md` § 7.4](Seed_bulking.md#74-validation-with-genetics)) against He in P34, P42 and P13 | whether S-alleles hold diversity longer than the genome (H2) |

**Selfing or mating among relatives?** Two estimates separate the two
routes to inbreeding:
- the **selfing rate** of this season's seeds, s = 1 − outcrossing
  (§ 6.3);
- the **mothers' F**, which records past generations. Under selfing alone,
  F settles at s / (2 − s).

F well above that value means **mating among relatives**. This is
expected in small, mate-limited populations, which outcross (s ≈ 0)
with related neighbors. F close to s / (2 − s) with s high is the
selfing route of over-producing populations. The contrast tests H2
against H3 directly.

**Absolute and relative diversity.** The catalog holds variable sites
only, so the pools give diversity **relative** between populations, on a
shared ruler. Absolute diversity per base pair, needed for long-term Ne
(§ 6.6), comes from the GenomeScope heterozygosity of the deep seedling
skims ([Buerki et al., 2026](#ref-buerki2026)). That estimate is
reference-free and exists for 30 EOs. The pools' relative values are
scaled to it.

### 6.5 Connectivity (objective 3)

Connectivity is measured at **two time scales**. Their contrast is the
test of fragmentation (§ 2.1).

**Historical: differentiation over many generations.**
- **FST** between demes, populations, EOs and Bottleneck Lineages, from
  the allele frequencies of § 6.4. Estimators for pooled data correct
  for read sampling and pool size ([Hivert et al., 2018](#ref-hivert2018)).
  Here the pool size is replaced by the effective number of genomes of
  mothers and fathers, since pools are not equal mixtures.
- **Hierarchy:** variance partitioned among demes within populations,
  populations within EOs, EOs within BLs. This shows at which level
  drift acts.
- **Isolation by distance:** FST / (1 − FST) against log distance,
  within and between BLs. Distances come from the LEPA database, as in
  § 3; only distances are reported, never coordinates.
- **Structure:** a PCA on allele frequencies, and whether the BL
  fragments of [Buerki et al. (2026)](#ref-buerki2026) hold at the
  population level. Genomic distances between mothers (kmtricks, as in
  the article) give a reference-free check.

**Current: pollen flow this season.**
- **Pollen immigration.** For each mother, the fathers' foreign alleles
  are tested against the allele frequencies of her own population and of
  every other population. The share of paternal gametes better explained
  by another population is the **immigrant pollen rate**. Power depends
  on how different the populations are. It is measured with in-silico
  pools whose "fathers" are seedling skims from other EOs (§ 7.3).
- **Pollen movement between demes:** the fathers' allele frequencies
  differ less between mothers whose demes exchange pollen
  (TwoGener, [Smouse et al., 2001](#ref-smouse2001);
  [Austerlitz & Smouse, 2001](#ref-austerlitz2001)). Where most plants
  are sampled (P6, P36), paternity assignment identifies the fathers and
  measures pollination distances (§ 6.3).

**Pollen against seed.** The plastome is inherited from the mother and
is identical in all her seeds, so it moves by seed only. Nuclear markers
move by pollen and seed. The mother's plastome haplotype is read from
the plastid reads of her pools (§ 6.1). Comparing plastome and nuclear
FST gives the ratio of pollen to seed migration
([Ennos, 1994](#ref-ennos1994)).

**Reading the two scales together:**

| Historical FST | Current pollen immigration | Interpretation |
|---|---|---|
| low | present | connected population |
| low | absent | **recently isolated**: fragmentation has cut a once-connected population (§ 2.1) |
| high | absent | long isolated |
| high | present | gene flow restarting, or pollen from a different lineage |

### 6.6 Effective population size (objective 4)

Ne is estimated at **three time scales**, each by a different route:

| Ne | Time scale | Route | Feasible? |
|---|---|---|---|
| **Long-term Ne** | thousands of generations | θ = 4 Ne μ, from absolute diversity per base pair (§ 6.4) and a Brassicaceae mutation rate (about 7 × 10⁻⁹ per base per generation in *Arabidopsis*) | **yes;** absolute values approximate, ranks between populations robust |
| **Recent Ne** | a few generations | change in allele frequencies between the 2025 and 2026 cohorts ([Jónás et al., 2016](#ref-jonas2016)) | **weak:** at most one generation apart, and the seed bank mixes cohorts; an index only. Linkage-disequilibrium Ne is not possible: pools lose phase and there is no genome map |
| **Breeding Ne (Nb)** | this season | number and evenness of the plants that contribute to the seeds | **yes:** the design measures both sexual functions |

**Breeding Ne, built from both sexual functions:**
- **Through pollen:** the effective number of pollen donors in the
  population, from the differentiation of pollen pools among mothers
  (Nep = 1 / 2ΦFT; [Austerlitz & Smouse, 2001](#ref-austerlitz2001)),
  and from correlated paternity (§ 6.3).
- **Through seed:** the effective number of seed parents, from how
  unevenly fertile plants contribute seeds. The phenotyping already
  measures seed output per plant (seed counts from the weight model,
  [`Seed_bulking.md`](Seed_bulking.md)). The effective number is the
  squared sum of seed outputs over the sum of their squares, taken over
  all fertile plants.
- **Selfing** further reduces Ne, by a factor of about 1 + F (F of
  § 6.4). A fully selfing population has about half the Ne of an
  outcrossing one of the same size.

These combine into one Nb per population and season.

**What the ratios show:**
- **Nb / N**, with N the fertile plants counted: how many plants
  actually breed. Expected high in intact populations, low in
  mate-limited ones (few fathers, uneven seed set) and lowest in
  over-producing ones (selfing).
- **Long-term Ne against Nb:** a long-term Ne far above Nb means the
  population was once much larger, genetically. That is the signature of
  recent decline through fragmentation (§ 2.1).

**Limits.** Ne is precise only when it is small. In large populations
(P16, about 1 000 fertile plants), Nb will come out as "large", with an
open upper bound. The hypotheses turn on the small populations, where
the estimates are precise. Nb depends on correlated paternity, so the
mating-among-relatives correction of § 6.3 is needed here too.

### 6.7 Diversity against size and reproductive status (objective 5)

One row per population (14 in the pilot) gives:
- **response variables:** diversity (He, nucleotide diversity, Tajima's
  D), inbreeding (F, and its selfing and relatives components), Nb / N,
  and differentiation from the rest of its lineage;
- **predictors:**
  - **size:** fertile plants, two-season mean, log scale;
  - **isolation:** geographic (distance to the nearest populations,
    populations within dispersal range, § 3) and genetic (historical FST
    and current pollen immigration, § 6.5);
  - **reproductive status:** intact, mate-limited or over-producing,
    as confirmed (or revised) by the primary analysis (§ 6.3);
  - **lineage (BL):** a grouping factor.

1. **The drift baseline:** diversity against log size and isolation,
   fitted on the intact populations (or on all populations with status
   as a covariate). The expected trend is a positive slope with size and
   a negative one with isolation. Nb / N and the long-term Ne vs Nb
   contrast (§ 6.6) show whether drift is recent.
2. **H2 and H3, departures from the baseline:** each population's residual
   from the drift baseline, compared by status. Mate-limited populations
   should have zero or positive residuals; over-producing populations
   negative residuals with high F and low outcrossing.
3. **Mechanism:** within each status, outcrossing and correlated
   paternity (§ 6.3) and the two components of F (§ 6.4) explain the
   residuals:
   - a low residual should come with selfing;
   - a high residual with outcrossing, few fathers and, in small
     populations, mating among relatives.

For the diversity predictions, with 14 populations, the pilot
estimates effect sizes and directions more than it gives formal tests. Power grows as the one-season
populations gain their second season (§ 8).

---

## 7. Pilot study

### 7.1 What the simulations show

**Simulated populations.** Whole populations were simulated on **six
real deme structures**: the deme sizes of P6 2026, P43 2025, P13 2026,
P42 2026, P34 2026 and P16 2026, from 12 plants in one deme to 1 442
plants in 29 demes. Each structure was run:
- for each status: intact, mate-limited or over-producing, with selfing
  and the number of fathers varying among mothers;
- with deme differentiation of 0.02 or 0.10, and 10 % of fathers from
  other demes;
- 8 times, for 288 populations in all.

In each population, 20 mothers (or all plants, if fewer) were
"sequenced" with design A as specified in § 4.1 and § 5.3:
- two sub-pools of 25 whole seeds per mother;
- 2.5 Gbp per sub-pool, about 2.4 reads per marker;
- the inputs measured in § 7.3: k-mer error of 0.05 %, uneven coverage
  across markers and the measured allele imbalance;
- the seed coat at 33 % of the pool DNA on average (seed-coat test,
  § 5.3), drawn for each mother from a normal distribution with
  standard deviation 0.08 (most mothers between 20 % and 46 %), so the
  mother is about 67 % of the pool. The model is always told 33 %.

Each mother was fitted with the family model of § 6.3, with θ fixed at
the population's deme differentiation (in practice, FST among demes;
§ 6.5). The mothers were then subsampled by computer to 4 – 20
per population. The pilot runs the same analysis on real data.

The same populations were also run with **peeled embryos** (2 × 25,
mother at exactly 50 %), the fallback if whole seeds fail stage 1
(§ 7.2); their results are given alongside.

**Calling status.** A population is called over-producing if its mean
outcrossing is below a threshold, otherwise mate-limited if its mean
correlated paternity is above a threshold, otherwise intact.
Outcrossing is first calibrated with correlated paternity (§ 6.3). The
calibration and the thresholds were set on all replicate populations
but one, and scored on the one left out, in turn; the thresholds sit
midway between the median estimates (8 mothers) of the two statuses
each separates: **calibrated outcrossing 0.74 and correlated paternity
0.31**, the same in every replicate. With embryos: 0.73 and 0.30.

| At 8 mothers (90 % range) | Outcrossing | Correlated paternity |
|---|---|---|
| Intact: truth | 0.98 | 0.07 – 0.10 |
| Intact: estimate, raw / calibrated | 0.82 – 0.98 / 0.90 – 1.03 | 0.10 – 0.21 |
| Mate-limited: truth | 0.98 | 0.38 – 0.51 |
| Mate-limited: estimate, raw / calibrated | 0.79 – 0.97 / 0.91 – 1.05 | 0.32 – 0.62 |
| Over-producing: truth | 0.44 – 0.53 | 0.16 – 0.19 |
| Over-producing: estimate, raw / calibrated | 0.21 – 0.49 / 0.40 – 0.64 | 0.02 – 0.18 |

| Mothers | Status called correctly, whole seeds (deme differentiation 0.02 / 0.10) | Embryos (0.02 / 0.10) |
|:-:|:-:|:-:|
| 4 | 98 % / 96 % | 98 % / 95 % |
| **8** | **99.7 % / 97 %** | 99.7 % / 97 % |
| 12 | 100 % / 99 % | 99.9 % / 99 % |
| 20 | 100 % / 100 % | 100 % / 100 % |

<a id="fig-g3"></a>
![Figure G3](figures_genomics/sim_mothers_2x25.png)

**Figure G3.** Error of the population estimate against the number of
mothers sampled, for six real deme structures (columns, from 12 plants
in one deme to 1 442 plants in 29 demes; deme differentiation 0.10).
Design A: 2 × 25 whole seeds, 2.5 Gbp per sub-pool, mother about 67 %
of the pool DNA (varying among mothers), θ fixed at the deme
differentiation. Lines and bands = 90 % range over
replicate populations and subsamples; green circles = intact, orange
squares = mate-limited, red triangles = over-producing; gray zone =
target precision. **Top:** diversity (He), % of the true value.
**Middle:** outcrossing, after removing the mean bias (estimated at 20
mothers). **Bottom:** correlated paternity (bias not removed: intact
populations sit about 0.1 above zero). The P6-like structure stops at 12
mothers (all its plants).

**What they show:**
- **Status is called correctly in 97 – 99.7 % of populations with 8
  mothers,** whatever the population size. The few errors (3 % of
  mate-limited populations) are mostly mate-limited populations called
  intact, with strong deme differentiation.
- **Whole seeds do as well as peeled embryos:** 98.7 % against 98.1 %
  correct at 8 mothers, although each father's copy is a third smaller
  (1.3 % of the pool per seed against 2 %) and the coat's share varies
  among mothers while the model is told a single value. The thinner
  signal is made up by combining hundreds of thousands of markers.
- **Diversity (He)** is within ± 5 % with 4 mothers in every structure,
  with a bias of about 1 % (up to 5 – 6 % in the smallest, P6-like
  population when it is over-producing).
- **Raw outcrossing is biased, consistently, and the calibration
  removes it:** raw outcrossing reads 0.08 (intact), 0.10
  (mate-limited) and 0.15 (over-producing) too low; calibrated with
  correlated paternity, the bias is under 0.02 for all three.
  Correlated paternity in intact populations reads about 0.08 too high
  (0.1 – 0.15 in multi-deme structures). The bias is the same across
  population sizes, so status calls hold; on real data, the calibration
  is checked with in-silico pools of known parents (§ 7.3).
- **Over-producing outcrossing is the least precise:** about ± 0.15 –
  0.2 at 4 – 8 mothers, narrowing to about ± 0.05 – 0.1 at 20 mothers
  (Figure G3). Intact and mate-limited outcrossing stay within ± 0.1
  from 4 mothers. The statuses stay apart because the gap between them
  (about 0.5 against 0.98) is wide.
- **θ fixed at the deme differentiation:** an earlier version of the
  fit estimated θ from the pools; across the whole range of selfing it
  was confounded with selfing (next section), so θ is now set from FST
  (§ 6.3, § 6.5).
- **More sequencing does not help:** on the grid below (with
  embryos), 6.0 reads per marker (2.5 times the design) call status no
  better than 2.4 reads (94 % against 96 % of 144 populations, within
  replicate noise).
  Precision is limited by seeds and mothers, not reads.
- **Allele imbalance** has no visible effect on the estimates.

**Sensitivity: the mother's share of the pool DNA (earlier whole-seed
runs).** With whole seeds, the share depends on how much DNA the seed
coat holds, now measured at about a third (mother at about 67 %, § 4.1;
with embryos only, it is 50 % by design). These runs were made with the
earlier design (2 × 10 whole seeds, θ estimated from the pools,
uncalibrated thresholds), with the mother at 55 % or 70 % of the pool
DNA. They are kept because the first pilot uses whole seeds; the
conclusion does not depend on seed number:

| At 8 mothers | Intact: outcrossing / corr. paternity | Mate-limited | Over-producing | Status correct |
|---|---|---|---|:-:|
| Mother 55 %, fit told 55 % (design) | 0.68 – 0.97 / 0.11 – 0.27 | 0.64 – 0.96 / 0.36 – 0.67 | 0.21 – 0.56 / 0.02 – 0.24 | 98 – 99 % |
| Mother 70 %, fit told 70 % | 0.69 – 0.97 / 0.11 – 0.28 | 0.66 – 0.98 / 0.37 – 0.69 | 0.19 – 0.56 / 0.00 – 0.21 | 99 % |
| Mother 70 %, fit assumes 55 % | 0.47 – 0.88 / 0.13 – 0.29 | 0.46 – 0.88 / 0.33 – 0.69 | 0.14 – 0.40 / 0.01 – 0.26 | 98 – 99.7 %, with thresholds re-set |

- **Told the right share, the fit works equally well at 55 % and
  70 %.** Told the wrong share, outcrossing drops by about 0.3, and the
  outcrossing threshold moves from 0.60 to 0.42. With a fixed threshold
  of 0.5, only 79 % of populations with strong deme structure would be
  called correctly.
- **The pools cannot supply the share.** A likelihood profile over the
  share (0 – 60 %), on 12 populations, picked 0 for a true 10 % and
  0 – 20 % for a true 40 %. Seed coat and selfing both add maternal
  alleles, so allele counts measure only their product. **This is why
  the share is measured in the lab** (seed-coat test, § 5.3) and given
  to the model; with embryos only, it is 50 % by design (§ 4.1).

**Across the whole range from intact to self-compatible.** The three
statuses above are three points. Real populations can sit anywhere
between them, so a second set of populations covers the whole range
on a grid:
- **mean selfing** of 0, 10, 20, 30, 40, 50, 70 and 90 % of seeds;
- **fathers per mother** from 1 to about 20 (1 + a Poisson number
  with mean 0, 1, 2, 4, 9 or 19);
- each plant draws its own selfing rate and number of fathers around
  these means; deme structure of P42 2026 (334 plants, 3 demes), deme
  differentiation 0.02;
- 8 mothers per population, 2 × 25 **whole seeds** (seed coat 33 % on
  average, varying among mothers as above; mother about 67 %), the
  measured inputs of § 7.3;
- 3 replicate populations per cell, 144 populations in all.

The true status of each population is read from its simulated truth:
**self-compatible (H3)** if at least 25 % of seeds are selfed (true
outcrossing below 0.75); otherwise **mate-limited (H2)** if correlated
paternity is above 0.30 (about 3 or fewer effective fathers);
otherwise **intact (H1)**. Calibration and thresholds (§ 6.3) were
learned on two replicates and scored on the third, in turn.

| Fit (θ fixed from deme differentiation, 0.02) | Status called correctly, whole seeds (144 populations) | Embryos |
|---|:-:|:-:|
| Raw outcrossing | 92 % | 93 % |
| **Outcrossing calibrated with correlated paternity** | **96 %** | 96 % |

With θ estimated in the fit instead, accuracy was lower (88 % in the
earlier 2 × 10 runs, against 90 % with θ fixed), because the fitted θ
is confounded with selfing; it is therefore fixed from FST (§ 6.3).

<a id="fig-g4"></a>
![Figure G4](figures_genomics/grid_calls.png)

**Figure G4.** Status calls across the whole range from intact to
self-compatible: 144 simulated populations, 8 mothers each, 2 × 25
whole seeds (mother about 67 % of the pool), θ fixed at the deme
differentiation. Rows = mean share of
seeds selfed; columns = effective fathers per mother (1 / true
correlated paternity). Each cell is the mean of 3 replicate
populations. **Left:** calibrated outcrossing, estimate (truth in
brackets). **Middle:** correlated paternity, estimate (truth). At high
selfing few seeds are outcrossed, so correlated paternity is noisy
there; it is not used for those populations, which are called
self-compatible from outcrossing alone. **Right:** true status (I =
intact, ML = mate-limited, SC = self-compatible) and the share of
replicate populations called correctly (darker = more correct).

**What the grid shows:**
- **Calibrated outcrossing tracks the truth** across the range (left
  panel), within about 0.05 – 0.10. Before calibration it read 0.78
  with one father and 0.87 with 19 for a true 1.0, which can make
  mate-limited populations look self-compatible.
- **Mate-limited and intact populations are told apart** where
  selfing is clearly low: every population with 0 or 10 % selfing was
  called correctly.
- **Errors sit at the boundary.** Populations with 20 or 30 % selfing
  straddle the 25 % line; at 20 % selfing, 72 % are called correctly,
  the others called self-compatible. Away from the 20 – 30 % band,
  **100 %** are called correctly (98 % with embryos).

| Seeds selfed | 0 % | 10 % | 20 % | 30 % | 40 – 90 % |
|---|:-:|:-:|:-:|:-:|:-:|
| Called correctly, whole seeds | 100 % | 100 % | 72 % | 94 % | 100 % |
| Called correctly, embryos | 94 % | 94 % | 83 % | 94 % | 100 % |

- **25 seeds per sub-pool call status at least as well as 10.** The
  same grid with 2 × 10 embryos gave 90 % raw and 94 % calibrated; with
  2 × 25, 93 % and 96 %, at the same sequencing depth (2.5 Gbp per
  sub-pool). Each seed is a thinner slice of the pool (2 % instead of
  5 %), but there are more seeds and more seed pairs between A and B.

- **The cut-off between H1/H2 and H3 is a biological choice,** not a
  property of the method. 25 % selfing is used here; the report states
  the cut-off and flags populations whose calibrated outcrossing lies
  within about 0.1 of it as borderline.

Scripts in [`Scripts/genomics/`](Scripts/genomics/):
[`pool_sim.py`](Scripts/genomics/pool_sim.py) (reads from a pool),
[`sim_mothers.py`](Scripts/genomics/sim_mothers.py) (populations and
pools), [`pool_fit.py`](Scripts/genomics/pool_fit.py) (family model),
[`refit.py`](Scripts/genomics/refit.py) (fits with θ estimated or fixed;
it builds the model's prior tables once per design and shares them
across workers),
[`sim_grid.py`](Scripts/genomics/sim_grid.py) and
[`grid_calls.py`](Scripts/genomics/grid_calls.py) (the grid, Figure G4),
[`status_calls.py`](Scripts/genomics/status_calls.py) (thresholds and
status calls),
[`sim_mothers_summary.py`](Scripts/genomics/sim_mothers_summary.py)
(Figure G3) and
[`maternal_share_profile.py`](Scripts/genomics/maternal_share_profile.py)
(the maternal-share test).

### 7.2 Design

The pilot runs in two stages: a small whole-seed pilot on one model
population for each outcome of the breeding system, built up step by
step and starting with DNA yield, then all 14 typed populations.

**Stage 1: one model population per outcome of the breeding system.**
Self-incompatibility has three possible outcomes in a fragmented
population (§ 2.2). Each leaves its own mark on seed set, measured
already, and on the seed pools, which stage 1 tests:

| Outcome | What happens at pollination | Seed set for plant size | What the seed pools should show | Model population |
|---|---|---|---|---|
| 🟢 **Intact** | self-incompatibility works and compatible mates abound: each mother is sired by many fathers | as expected | outcrossing near 1, **low** correlated paternity (A and B rarely share a father) | **intact model: P34** (BL3; 523 / 1 150 fertile plants in 2025 / 2026): 1.18 / 1.10 times the expected seed, significantly within half – twice in both seasons |
| 🟠 **Mate-limited** | self-incompatibility works but few S-types are left: much pollen is rejected, and the few compatible fathers sire most seeds | below expected | outcrossing near 1, **high** correlated paternity (A and B share fathers) | **mate-limited model: P36** (BL3; 10 / 16 fertile plants): 0.72 / 0.59 times the expected seed, below in both seasons but not significantly (a candidate) |
| 🔴 **Over-producing** | self-incompatibility has broken down: plants fertilize themselves | above expected | outcrossing **well below 1** (few foreign alleles in A or B) | **over-producing model: P37** (BL4; 67 / 254 fertile plants): 1.09 / 2.64 times the expected seed, significantly above in 2026 |

The intact and mate-limited models are the **D1 model populations** of
the SRK diversity study ([`Sampling_design.md`](Sampling_design.md)):
25 seeds from each of their 91 mothers were set to germinate (counted
after the first temperature ramp; the seedlings went to the
greenhouse, and the ungerminated seeds were given a second cold
stratification), and about 15 seedlings per mother are
genotyped for SRK (the D1 seedlings). The seed pools come from the
**same seed lots**, so for these mothers the seedlings are a sample of
the very families the pools measure.

Stage 1 runs in four steps, each started only once the one before has
worked:

| Step | What | Mothers | Extractions / libraries | Answers |
|---|---|:-:|:-:|---|
| **1. DNA yield (now)** | each lot first checked for empty seeds; 2 × 25 filled whole seeds from each of 16 mothers (14 D1 + 2 outside D1), extracted separately (sub-pools A and B); each sub-pool weighed; yield, purity and fragment size measured on each | 16 | 32 extractions | does 25 whole seeds give enough clean DNA, every time? |
| 2. Seed-pool libraries | the 32 extracts of step 1, sequenced | 16 | 32 libraries | intact against mate-limited, from the pools alone |
| 3. Seedlings | single seedlings of the same families (same germplasm IDs), after the second germination round | 4 (2 per model) | up to 48 libraries | the pools checked against known offspring |
| 4. Over-producing model | P37: 8 mothers, 2 × 25 whole seeds, plus seedlings of 2 (new germination) | 8 | 40 libraries | the selfing call tested |

**Step 1: the 16 mothers for DNA extraction**
(list: [`tables/genomics_pilot_D1_mothers.tsv`](tables/genomics_pilot_D1_mothers.tsv),
with backups; script: `Scripts/genomics/select_pilot_d1.py`, fixed
random seed):

| Model | Season | Deme (fertile plants) | Germplasm IDs (seedlings, of 25) | Raceme tips (photos) |
|---|---|---|---|---|
| Intact (P34) | 2025 | largest (158) | **300** (22), **298** (19) | ≥ 4, 3 |
| | | 2nd (81) | **367** (23) | large |
| | | 3rd (42) | **280** (18) | ≥ 25 |
| | 2026 | largest (270) | **1706** (23), **1681** (21) | ≥ 40, 14 |
| | | 2nd (188) | **1576** (16) | ≥ 25 |
| | | 3rd (114) | **1496** (23) | ≥ 40 |
| Mate-limited (P36) | 2025 | 2 demes (6, 4) | **387** (17), **393** (16), **392** (8), **389** (12) | large, 6, large, 10 |
| | 2026 | 1 deme (12) | **1315** (5), **1310** (1), **1308**, **1311** (not in D1; picked by Peggy) | large, ≥ 20, ≥ 35, 24 |

Raceme tips come from the photo scoring of the companion inflorescence
project, now in the LEPA database (§ 7.5); "≥" marks a dense mound, where the count is a lower
bound, and "large" a large plant, which was not scored. They play no
part in the choice of mothers.

How they were picked:
- **Only D1 mothers:** every mother has a seedling family from the
  same seed lot, for step 3, and the D1 lab sheet is not changed: the
  pilot only takes further seeds from its lots.
- **Enough seed:** at least 50 seeds left (2 × 25) after the 25
  germinated for D1, from the DB seed counts; 86 of the 91 D1 mothers
  qualify.
- **Spread over the population, 4 mothers per season** in the intact
  model: 2 from the season's largest deme and 1 from each of the next
  two. The pair within one deme against mothers of other demes
  separates differences within and between demes (θ, § 6.3). Each
  season is drawn on its own, since demes are redrawn every season.
- **Every mother of the small population, 4 per season:** the
  mate-limited model has 7 D1 mothers (4 in 2025, 3 in 2026). Most
  seeds of several of its lots are empty (§ 3, seed fill;
  [`tables/seed_fill_log.tsv`](tables/seed_fill_log.tsv)). A mother
  stays if **at least 50 filled seeds** were found, and only filled
  seeds are pooled: 392, 1315 and 1310 each gave 50. **1314** (no
  filled seed) is out, and so are the other lots tried in 2026: 1313
  (the only other mother of 1314's 4-plant deme; 5 filled seeds) and
  1309 (75 % empty; 50 filled seeds could not be found). Deme 2 has no
  mother left. **Peggy picked 1308 and 1311** (12-plant deme, outside
  D1, enough filled seeds), so 2026 has 4 mothers like 2025, and the
  model has 8 in all; 1312 is a backup. 1308 and 1311 are not D1
  mothers, so they have no seedling family. The D1 lab sheet is
  unchanged.
- **Poorly germinating families kept, once 50 filled seeds are found:**
  392 (8 of 25 germinated), 1315 (5) and 1310 (1). They stay in, because the
  seed pools need no germination: their seeds are read whole, where
  seedlings would show only the few that germinated. This is one of the
  advantages of the approach that the pilot should show. But low
  germination can be dormancy or dead seed, and in the mate-limited
  model it is mostly empty seed (§ 3); the two are told apart before
  extraction (next point).
- **Empty and dead seeds checked before extraction** (all 15 lots):
  an empty seed has no embryo, so it adds only the mother's coat DNA
  to a pool. It raises the mother's share, dilutes the fathers, and
  could pass for selfing or few fathers. So, for each lot:
  - **seed fill:** a cut test on about 10 seeds (or an X-ray of the
    lot, which spares the seeds) gives the share of filled seeds;
  - **only filled seeds are pooled:** empty or shriveled seeds are
    sorted out by eye and weight before the 2 × 25 are counted;
  - **the share of empty seeds is recorded per mother:** it is itself
    a result (seed abortion, a sign of inbreeding depression, expected
    where few compatible mates are left).
- **To count by hand before extracting:** lot 393 (about 53 seeds left,
  so about 3 would stay in the envelope; if short, it gives one
  sub-pool) and lot 300 (about 102). DB seed counts are estimated from
  seed weight ([`Seed_bulking.md`](Seed_bulking.md)).

Step 1 also gives, at no extra cost:
- **repeatability:** A and B are two separate extractions of the same
  mother, so the 16 pairs show how much a 25-seed extraction varies;
- **yield against seed mass:** each sub-pool is weighed, so the kit's
  10 mg lower limit is tested on whatever seed weights the lots have;
- **differences between mothers, seasons and models**, in yield and
  purity;
- **seed fill per mother** (share of empty seeds), against the
  outcome of the breeding system.

Optionally, 25 peeled seed coats from 1 mother per model (2 extractions)
repeat the seed-coat test (§ 5.3) on other mothers, to see how much the
coat's share of the DNA varies.

- **Why the D1 pair as the intact and mate-limited models:** D1 was
  chosen as a small and a big population of the **same BL** (BL3), so
  that a difference between them reflects size, not lineage history
  ([`Sampling_design.md`](Sampling_design.md) § 2):
  - **a sharp size contrast:** 26 fertile plants over 2025 + 2026
    against 1 673, 64 times;
  - **both stable** between the two seasons, so each season's seed
    reflects the same population;
  - **the most material:** 369 mothers collected over the two seasons,
    every deme of both populations sampled in both seasons;
  - **a head start:** 32 plants of the big population are already
    genotyped for SRK.

  For this pilot, the pair also holds the two outcomes the pools must
  tell apart by correlated paternity, intact against mate-limited, at
  both ends of population size. The intact model has a deep skim
  (sample 119, § 7.3); the mate-limited model is small enough that most
  of its fertile plants are sampled mothers, so paternity can be
  assigned (§ 6.3).
- **Why seedlings (step 3):** they turn stage 1 from a test of
  consistency into a test against known offspring, which no simulation
  or in-silico pool can give:
  - **outcrossing** (over-producing against the other two): a selfed
    seedling carries no allele its mother lacks, so the share of
    seedlings that are outcrossed is each mother's outcrossing, read
    seedling by seedling;
  - **correlated paternity** (mate-limited against intact): seedlings
    that share a father are full sibs, the others half sibs; across
    hundreds of thousands of markers the two are told apart even at
    skim depth. The share of full-sib pairs (66 pairs among 12
    seedlings) is the mother's correlated paternity;
  - **the mother's genotype:** each seedling carries one of her two
    copies, so 12 seedlings rebuild her genotype, to check the one
    inferred from her seed pools;
  - **an independent check from SRK:** the seedlings' paternal
    S-alleles (from the D1 genotyping) give a third count of fathers
    per mother.

  Seedling mothers are chosen after the second germination round, **one
  per season in each model, including a poorly germinating 2026 family
  of the mate-limited model**: up to 12 seedlings each (all, if fewer).
  The pools pass if their outcrossing and correlated paternity fall
  within the sampling range of the seedlings' values (12 seedlings give
  each mother's values to about ± 0.1 – 0.15). Seedlings are the seeds
  that germinated: if selfed or inbred seeds germinate less, seedlings
  look more outcrossed than the pools, and the difference is itself a
  result. Non-germinated seeds are of two kinds, dormant and dead or
  empty, and only the first says anything about dormancy: a viability
  test (cut test or tetrazolium) on the non-germinated seeds of each
  family separates them, so that seed failure (e.g. inbreeding
  depression, as in lot 1314) is not read as dormancy. The same
  comparison tests whether germination is selective
  with respect to the father: if the seedlings' fathers differ from
  the pools' fathers, the embryo's own genotype affects germination,
  which would bias SRK diversity and correlated paternity estimated
  from seedlings; the result also bears on the companion bet-hedging
  project ([`../LEPA_bet-hedging/Rationale.md`](../LEPA_bet-hedging/Rationale.md),
  § 5). So the non-germinated seeds of these families should be
  kept. Seedling DNA comes from the D1 SRK extractions where enough
  is left, otherwise from a new leaf extraction, so **the seedlings of
  the 14 D1 step-1 mothers should be kept (or a leaf sampled)** until
  step 3.
- **Why an over-producing model (step 4):** D1 holds no over-producing
  population, so without one stage 1 would not test the third outcome,
  the one that excludes a population from the breeding program. Two
  populations are predicted over-producing (P2, P37); P37 is the model
  because:
  - its signal is the stronger one: 2.6 times the expected seed in 2026
    (q < 10⁻⁶) against 1.8 for P2; neither differs from expectation in
    2025, so the call rests on one season and is worth testing early;
  - it has a deep skim (sample 109, § 7.3), as the intact model does;
  - every measured mother has 60 seeds or more but one, in 3 demes in
    2025 and 8 in 2026, so the mothers can be spread over demes; P2 has
    1 – 2 demes per season and smaller 2025 lots.

  Its mothers follow the same deme rule, at random within a deme (it
  has no germination data); 2 of them also give 25 seeds to germinate
  for seedlings.
- **Cost:** step 1 about $260 (32 extractions); steps 2 – 4 about
  $7.2k with commercial library prep, about $4.2k in-house (§ 7.4).
- **Go from step 1 to step 2 if:** every 25-seed extraction (filled
  seeds only) gives
  ≥ 100 ng of clean DNA (A260/230 ≥ 1.8, high-molecular-weight
  fragments), and A and B of one mother are within about ± 30 % of each
  other. If only light sub-pools (below about 10 mg) fall short, they
  take a few more seeds and the model is run at that seed number. If
  most fail, the pilot extracts embryos without seed coats (§ 4.1, § 8).
- **Go to stage 2 with whole seeds if,** in addition, A and B recover
  the same mother, matching the one rebuilt from her seedlings; the
  pools' outcrossing and correlated paternity agree with the
  seedlings'; and each model population is called by its outcome
  (intact, mate-limited, over-producing).

**How the 4 mothers of a season are chosen in stage 2** (and step 4):
the same deme rule as step 1 (2 in the largest deme, 1 in each of the
next two), **at random within a deme** among the mothers with at least
60 seeds (50 for the sub-pools, 10 kept in the envelope), with a fixed
random seed and 2 backups per deme. Where a deme gives 2 mothers, one
is drawn from the smaller and one from the larger half of its crown
widths, so that the mothers span plant size (and so raceme number) for
the racemes → fathers test (§ 7.5); plant size itself is not the
status phenotype (seed set for size is), so this does not bias the
status call; small populations (P6) take every
mother with enough seed. The over-producing model's demes:

| Population, season | Mothers per deme (fertile plants in the deme) |
|---|---|
| Over-producing model (P37), 2025 (3 demes) | 3 (55), 1 (11): one deme of 20 or more plants |
| Over-producing model (P37), 2026 (8 demes) | 2 (107), 1 (60), 1 (59) |

**Is 8 enough?** For the status call, yes: 8 mothers call it correctly
in 97 – 99.7 % of simulated populations whatever their size, and 12 add
little (99 – 100 %; § 7.1). For outcrossing and correlated paternity it
is enough in intact populations (± 0.10) but not quite in mate-limited
and over-producing ones, where mothers differ more (about ± 0.15 at 8);
there the seedlings of step 3 measure how much mothers differ, which
sets the number of the full study (about 12 per season, § 7.1).

**Stage 2: all 14 typed populations, 8 mothers each (4 per season):**
**112 mothers and 224 seed-pool libraries** in all, the three model
populations of stage 1 included (the mate-limited model with its 8
mothers, 6 of them D1). The two P19 mothers
of the seed-coat test already have a whole-seed extract and a coat
extract each, and count toward P19's 8.
- **Why all 14:** every population with a predicted status gets a
  status from genetics, so each prediction is confirmed or not. The 14
  hold every status several times (5 intact, 6 mate-limited, 2
  over-producing, 1 not yet clear; § 3). Sampling every population,
  rather than a few in depth, is also what lets diversity be related to
  size, isolation and status (secondary goal). The 14 span 11 to about
  1 000 fertile plants and all five lineages.
- **Why 8 mothers:** 8 mothers call status correctly in 97 – 99.7 % of
  simulated populations, whatever their size (§ 7.1); 4 mothers give
  95 – 98 %.
- **Small populations:** P6 (4 mothers measured in 2025) and P36 take
  what they have. P10's tight seed lots still give 4 mothers per
  season.
- **Predictions with most at stake:**
  - the two candidate mate-limited populations (P6, P36), predicted
    from few plants;
  - P19, whose prediction switches between seasons;
  - the two over-producing populations (P2, P37), the only predicted
    escapes from self-incompatibility.
- **Contrasts for the secondary goal:**
  - small intact (P43, P39) vs small mate-limited (P6, P36): H2 at small
    size;
  - large intact (P34, P35) vs large over-producing (P2) and large
    mate-limited (P16, P8, P42): H3 and H2 at large size;
  - within EO27, the intact P13 next to the mate-limited P8, P10 and P16;
  - P34, P42 and P13 have SRK genotypes, for S-allele vs genome-wide
    diversity.

**Checks built into the pilot:**
- **DNA:** yield (Qubit), purity (A260/230 ≥ 1.8, since Qubit does not
  see seed-coat polysaccharides or phenolics) and fragment size are
  measured on every extraction; each 25-seed sub-pool should give
  ≥ 100 ng (§ 5.3).
- **Mother recovery:** each mother's genotype is called from sub-pool A
  alone and from B alone; the two calls must agree.
- **The plastid share of pool DNA** is estimated from the pools
  (plastid read share).
- **Biases of the family model** (outcrossing, correlated paternity):
  calibrated with in-silico pools of known parents built from the deep
  skims (§ 7.3).
- **k = 21 against k = 31,** on the same libraries.

### 7.3 Calibration with existing data (no cost)

Deep skims of the article are subsampled to **2, 4, 6 and 10×**, and
counted with the article's tools (Jellyfish 2.3.0, k = 21, canonical;
GenomeScope 2, p = 4). The marker catalog (§ 6.2) is then looked up in
every subset. This measures:
- the number of AB markers seen at each depth;
- the k-mer error rate;
- how well allele counts at skim depth match the full-depth genotypes.

These values replace the assumptions of the simulations (§ 7.1). The
subsets are also mixed in silico to build artificial pools with known
parents.

**Samples: from EOs of the pilot populations, one per status:**

| Sample | EO | Population | Status | Instrument |
|---|---|---|---|---|
| Bea | EO27RT | P16 | mate-limited (EO27 hotspot) | HiSeq X |
| 34 | EO70 | P42 | mate-limited; full-depth Smudgeplot pairs (catalog) | NextSeq 1000 |
| 119 | EO18 | P34 | intact | HiSeq X |
| 109 | EO38 | P37 | over-producing | HiSeq X |

**Results: four plants against the sample-34 catalog** (773 489
markers; repeats and third-k-mer markers removed). Sample 34 is the
plant the catalog comes from, so it is heterozygous (AB) at every
marker: the true answer is known.

| Plant (EO) | Depth | Reads per marker | Markers seen | Both alleles seen, markers with ≥ 4 reads | AA / AB / BB |
|---|---|---|---|---|---|
| **34 (EO70)**, truth AB = 1 | 2× | 1.2 | 68 % | 83 % | 0.01 / 0.90 / 0.09 |
| | **4×** | **2.4** | **89 %** | **87 %** | **0.00 / 0.94 / 0.06** |
| | 10× | 6.1 | 99.6 % | 95 % | 0.00 / 0.99 / 0.01 |
| Bea (EO27RT) | **4×** | 2.3 | 79 % | 24 % | 0.37 / 0.22 / 0.40 |
| | 10× | 5.7 | 89 % | 22 % | 0.38 / 0.21 / 0.41 |
| 119 (EO18) | **4×** | 2.5 | 82 % | 29 % | 0.35 / 0.28 / 0.38 |
| | 10× | 6.2 | 91 % | 28 % | 0.35 / 0.27 / 0.38 |
| 109 (EO38) | **4×** | 2.5 | 81 % | 23 % | 0.38 / 0.21 / 0.41 |
| | 10× | 6.4 | 89 % | 21 % | 0.39 / 0.20 / 0.42 |

- **Reads per marker** are about 0.6 × the depth label: about 2.4 at
  2.5 Gbp. The simulations of § 7.1 use this value.
- **Sample 34 recovers its own genotype:** at 4×, 94 % of its markers
  are estimated AB (truth 100 %), and 87 % of markers with 4 reads or
  more show both alleles, as expected from chance alone (1 − 2 × 0.5⁴
  = 0.875). The missing 6 % have two sources:
  - **allele imbalance:** the two alleles rarely give equal counts
    (median minor share 0.47; 6 % of markers below 0.35), and the
    imbalance of each marker repeats from the catalog to the 10× subset.
    Unbalanced markers look homozygous more often at low depth;
  - **about 2 % of markers show one allele only, even with 6 – 20
    reads,** far more than chance. These are probably false AB pairs,
    such as two paralogous copies rather than two alleles.

  The simulations of § 7.1 include this imbalance, and it has no
  visible effect on the estimates. Markers that fail in the catalog
  plant's own skims are dropped.
- **Marker carry-over:** sample 34 sees 99.6 % of its markers at 10×;
  the plants from other EOs see 89 – 91 %. The 9 – 11 % missing are real
  differences in the flanks, not lack of depth.
- **Genotype fractions at 4× match those at 10×** within 0.02 in every
  plant, although no single marker can be called at 4×.
  Population-level estimates do not need genotype calls.
- **Error:** about 0.05 % per wrong base per read, measured in sample 34
  at its own markers, where it carries no third copy. That is about
  0.15 % over the three wrong bases, as in the article's GenomeScope
  fits. In the other plants, raw other-base counts are ten times higher:
  real third copies, at about 1 % of markers, which are filtered
  (§ 6.2).
- AA and BB are relative to sample 34's two alleles. AB is each plant's
  heterozygosity at sites where sample 34 is heterozygous: 0.27 in 119,
  0.21 in Bea, 0.20 in 109. It is a ruler centered on EO70, not each
  plant's own diversity (§ 6.2).

**Status (2026-11-20):** catalog built; calibration of the four plants
done. Script:
[`marker_lookup.py`](Scripts/genomics/marker_lookup.py) (lookup
summary and AA / AB / BB fractions).

**Next, with the existing seedling skims:**
1. **True genotypes of the 44 plants** at every marker, from their
   full-depth Jellyfish tables. This gives marker carry-over by EO and a
   within-EO baseline: the 14 EOs with two plants, such as Bea vs Betty
   in EO27RT.
2. **Union catalog** from the deep Smudgeplot runs (§ 6.2).
3. **In-silico pools:** reads of a "mother" plant (55 – 70 % of the
   pool) mixed with "fathers": the other plant of her EO, or plants from
   other EOs. The mix is thinned to 2.3 reads per marker and split into
   sub-pools A and B. The family model must recover the known mother,
   number of fathers and outcrossing.

   These pools test real errors, third k-mers and flank mismatches. They
   do not test gamete sampling (a sequenced plant gives both its
   alleles) or relatedness within demes, which stay with the
   simulations. The two seedlings of an EO come from different mothers
   chosen far apart, so they are an easy case of unrelated fathers.

Scripts: [`skim_sample_only.sh`](Scripts/genomics/skim_sample_only.sh)
(subsets from the drive),
[`skim_count.sh`](Scripts/genomics/skim_count.sh) (nested subsets,
Jellyfish, GenomeScope); conda environment `lepa_kmers`.

### 7.4 Budget (planning prices, to confirm with the sequencing core)

Cost per library = extraction (about $8) + library preparation + reads
(about 2.5 Gbp at about $5 per Gbp ≈ $12).

| Item | Libraries | Commercial library prep (~$40) | In-house Tn5 prep (~$15) |
|---|:-:|:-:|:-:|
| Stage 1, steps 1 – 2: D1 seed pools (16 mothers × 2; extracted in step 1) | 32 | ~$1.9k | ~$1.1k |
| Stage 1, step 3: D1 seedlings (4 mothers, up to 12 each) | ≤ 48 | ~$2.9k | ~$1.7k |
| Stage 1, step 4: over-producing model (8 mothers × 2, + 2 × 12 seedlings) | 40 | ~$2.4k | ~$1.4k |
| Stage 2: the other 11 populations (88 mothers × 2) | 176 | ~$10.6k | ~$6.2k |
| Reruns and top-ups (~10 %) | — | ~$1.8k | ~$1.0k |
| **Total** | **~296** | **~$19.5k** | **~$11.4k** |

Seedling libraries are priced like seed pools; where the D1 SRK
extractions leave enough DNA, their extraction cost is saved.

The rest of the $20k buys more mothers:
- **commercial prep:** about $0.5k, or about 3 more mothers: the
  budget is nearly spent. Dropping the over-producing model's seedlings
  (keeping its pools) frees $1.4k;
- **in-house prep:** about $8.6k, or about 123 more mothers (about 9
  per population). That brings each population to about 17 mothers,
  enough per season for breeding Ne and for differences within and
  between demes.

---

### 7.5 Link to the inflorescence and bet-hedging projects: racemes and fathers

The companion project
[LEPA_inflorescence_theory](../LEPA_inflorescence_theory/Theory_inflorescence_bet-hedging.md)
(§ 4.1 of its theory notes; split from LEPA_bet-hedging on 2026-12-22)
proposes that each raceme is a unit of
pollen receipt, so that a plant with more racemes is sired by more
fathers. LEPA racemes are initiated together and flower at the same
time, each opening its flowers from base to tip (field and greenhouse
observations, theory notes § 1.1); so more racemes do not lengthen the
mating period but put more flowers on display at once, drawing more
visits and more pollen loads. The chain: plant size → number of racemes
→ flowers on display and pollen loads → fathers per mother. It has
measured the first link: raceme tips scored
from the mother-plant photos of about 1 950 small and medium mothers
([`Raceme_rollout/REPORT_rollout.md`](../LEPA_inflorescence_theory/Raceme_rollout/REPORT_rollout.md)).
The last link needs a count of fathers for each mother, which is what
the seed pools give. What is shared, who maintains it and the rules
for using it are in its
[`SHARED_RESOURCES.md`](../LEPA_bet-hedging/SHARED_RESOURCES.md).

**1. The seed pools give the response: fathers per mother.**
Correlated paternity, the chance that two of a mother's seeds share a
father (§ 6.3), is estimated for every pool mother; its inverse is her
effective number of fathers. In the simulations, intact mothers come
out at 0.10 – 0.21 (about 5 – 10 effective fathers) and mate-limited
mothers at 0.32 – 0.62 (about 2 – 3; § 7.1). Each sub-pool is 25 seeds
drawn from the whole seed lot, so it mixes all racemes: the pools give
fathers per mother over the season, which is exactly the quantity of
the last link. The test is effective fathers against raceme number, in
interaction with the outcome of the breeding system (or deme size).
The prediction: extra racemes add fathers in intact
populations, but mostly the same fathers in mate-limited ones, where
few compatible mates are left. The inflorescence project has a first,
indirect test with seed instead of fathers: across 1 058 countable
mothers, the seed gained per extra raceme rises with the number of
fertile plants in the mother's deme (log–log slope 0.65 in demes of
1 – 44 plants, 0.87 in demes of 132 – 822; raceme × deme size
p = 0.008). That fits racemes as mating units filled only where
compatible donors abound (through display and pollen loads, not a
longer flowering period), but it cannot tell more fathers from more
pollen; the pools can.

**2. Raceme number helps read the status calls.** The photo scores
show that raceme number predicts seed yield beyond crown width, and the
status calls (§ 3) rest on seed set for crown size. A mother can set
little seed for her size for two reasons, which the pools tell apart:
- **few racemes for her size** (an architectural shortfall):
  correlated paternity as in intact populations;
- **few compatible mates** (mate limitation): high correlated paternity.

Raceme number is therefore a covariate when a mother's genetic and
seed-yield calls disagree, and the inflorescence project's alternative (fewer
mating units per mother) becomes a hypothesis the pools can test
alongside S-allele limitation. Its test case is EO70 (normal to many
racemes but little seed), our mate-limited P42 in stage 2.

**3. Seeds against seedlings.** Step 3 (seedlings of the same
families) asks whether germination is selective with respect to the
father, a result that also bears on the bet-hedging project
([`Rationale.md`](../LEPA_bet-hedging/Rationale.md) § 5); the D1 data
themselves stay in this project. The non-germinated seeds of these
families are kept and tested for viability (§ 7.2). The
pools' outcrossing also gives the selfing rate directly, which the
inflorescence theory notes ask to reconcile with the 12 – 18 % in the Species
Status Assessment.

**4. A later experiment: pools per raceme portion.** If seed is
harvested by raceme portion (inflorescence project, experiment 2, from 2027),
sub-pools A and B can replace two random halves of a mother's lot:
- **base against tip of one raceme:** flowers open from base to tip,
  so this is the time contrast, a test of donor turnover during
  flowering;
- **the same position on two racemes:** racemes flower together, so
  this tests whether parallel racemes draw on different pollen loads.

The same model gives correlated paternity for each pair. A portion
needs about 25 seeds (about 12 two-seeded fruits) for the kit's 10 mg,
so a raceme split in two needs about 25 fruits; smaller racemes need a
low-input extraction.

**Data now, for the 16 step-1 mothers** (§ 7.2 table, and the
`raceme_tips` and `raceme_read` columns of
[`tables/genomics_pilot_D1_mothers.tsv`](tables/genomics_pilot_D1_mothers.tsv),
read from the database, never used to choose mothers):
- 5 counted (298, 1681, 393, 389, 1311: 3 – 24 tips);
- 7 dense mounds, where the count is a lower bound (300, 280, 1706,
  1576, 1496, 1310, 1308);
- 4 large plants, not scored (367, 387, 392, 1315), since large plants
  are dense mounds in photos. Crown width stands in for them; the raceme
  counts in the field from 2027 (planned on the event form) remove the
  gap for new mothers.

**Caveats.**
- **16 mothers test feasibility, not the relationship.** The slope of
  fathers on racemes needs stage 2 (112 mothers in 14 populations, each
  mother's correlated paternity to about ± 0.15) and the size spread of
  its mothers within demes (§ 7.2).
- **Two seeds per fruit.** Seeds of one fruit tend to share a father
  ([Sampson, 1998](#ref-sampson1998)). In a small lot, such as 300 (about
  100 seeds), two of 25 seeds can come from one fruit, which slightly
  raises correlated paternity; the family model can allow for it.
- **Raceme counts are lower bounds** in mounds and come from one photo
  date.

**Database.** The raceme scores are in the LEPA database
(`InflorescencePhenotyping`, read through `vOccurrenceTraits`; protocols
1 and 2), so the scripts here read them with the other mother data,
read only: `Scripts/genomics/select_pilot_d1.py` for the pilot list and
`Scripts/step34_d1_raceme_classes.py`, which classes the 91 D1 mothers
into low, medium and high raceme number.

## 8. What the pilot decides

| Question | Decided by | If yes | If no |
|---|---|---|---|
| **Does genetics confirm the predicted statuses?** (primary goal) | status from genetics vs phenotyping, population by population (§ 6.3) | statuses used with confidence for seed sources and EO ranks ([`Seed_bulking.md`](Seed_bulking.md)) | each disagreement examined: other causes of low seed set (resources, pollinators), or selfing missed by seed counts; status revised |
| Do the 25-seed sub-pools give ≥ 100 ng of clean DNA every time? | stage 1, step 1: 32 extractions from 16 mothers, 14 of them D1 (§ 7.2); the kit needs 10 – 40 mg, about 25 seeds; 25 whole seeds gave 500 – 670 ng in the seed-coat test (§ 5.3) | 2 × 25 seeds per mother (fits 1 251 of 1 415 mothers; P10 is short) | smaller elution volume, more seeds where lots allow, or a low-input library protocol |
| Do seed pools recover the mother? | agreement of sub-pools A and B; allele balance (§ 7.2) | seeds only, no mother tissue | more seeds per sub-pool |
| Is 4× enough? | calibration (§ 7.3); duplicate rates | 4× in the full study | 6×, fewer mothers |
| Do whole seeds work? (seed coat about a third of the DNA) | stage 1 (§ 7.2): pools against the seedlings of the same mothers (outcrossing, correlated paternity, the mother's genotype), the coat's share across mothers, and each model population called by its outcome | whole seeds in stage 2, the mother at about 67 % given to the model | embryos without seed coats (mother at 50 % by design), at the cost of peeling every seed |
| Does diversity follow size and isolation (drift baseline)? | the 14 populations (§ 6.7) | baseline for the departures | other drivers (history, lineage) examined |
| Do mate-limited populations sit on or above the baseline, and over-producing ones below (H2, H3)? | residuals, outcrossing, inbreeding (§ 6.7) | the breeding system shapes diversity as predicted | other drivers of diversity examined |
| Is the mate-limited model self-compatible, with selfed embryos aborting? (§ 3, seed fill) | share of empty seeds per mother; outcrossing of the filled-seed pools; hand self-, sib- and outcross-pollinations | seed fill added to the status call as a fourth outcome (self-compatible with inbreeding depression) | mating among relatives or stress examined as the cause of empty seeds |
| Is inheritance disomic? | a separate dataset | diploid model per subgenome | tetrasomic model (extension of § 6.3) |

**Full study.** If the pilot answers yes to the lab and sequencing
questions, the design keeps all 14 typed populations with 12 mothers
per season, then adds P26 and P28 and the one-season populations as
they gain a second season. Each new population gets its status
confirmed by genetics; together, they give the across-population tests
of H1 – H3 their power. The confirmed statuses feed the traffic light
of [`Seed_bulking.md`](Seed_bulking.md) and the EO ranks it recommends
amending with genetics (§ 8 of that document).

---

## References

<a id="ref-austerlitz2001"></a>
- **Austerlitz, F. & Smouse, P. E. (2001).** Two-generation analysis of pollen flow across a landscape. II. Relation between ΦFT, pollen dispersal and interfemale distance. *Genetics* 157(2), 851–857. [doi:10.1093/genetics/157.2.851](https://doi.org/10.1093/genetics/157.2.851).

<a id="ref-buerki2026"></a>
- **Buerki, S., Geisler, M., Martinez, P., Beck, J. & Robertson, I. (2026).** Genomics and phylogenetics inform a species recovery plan for a threatened allopolyploid plant. *Botanical Journal of the Linnean Society* 212(3), 275–291. [doi:10.1093/botlinnean/boaf116](https://doi.org/10.1093/botlinnean/boaf116). Data: NCBI BioProject [PRJNA1305001](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1305001).

<a id="ref-ennos1994"></a>
- **Ennos, R. A. (1994).** Estimating the relative rates of pollen and seed migration among plant populations. *Heredity* 72(3), 250–259. [doi:10.1038/hdy.1994.35](https://doi.org/10.1038/hdy.1994.35).

<a id="ref-figueiredo2016"></a>
- **Figueiredo, D. D., Batista, R. A., Roszak, P. J., Hennig, L. & Köhler, C. (2016).** Auxin production in the endosperm drives seed coat development in *Arabidopsis*. *eLife* 5, e20542. [doi:10.7554/eLife.20542](https://doi.org/10.7554/eLife.20542).

<a id="ref-hivert2018"></a>
- **Hivert, V., Leblois, R., Petit, E. J., Gautier, M. & Vitalis, R. (2018).** Measuring genetic differentiation from Pool-seq data. *Genetics* 210(1), 315–330. [doi:10.1534/genetics.118.300900](https://doi.org/10.1534/genetics.118.300900).

<a id="ref-jonas2016"></a>
- **Jónás, Á., Taus, T., Kosiol, C., Schlötterer, C. & Futschik, A. (2016).** Estimating the effective population size from temporal allele frequency changes in experimental evolution. *Genetics* 204(2), 723–735. [doi:10.1534/genetics.116.191197](https://doi.org/10.1534/genetics.116.191197).

<a id="ref-korneliussen2014"></a>
- **Korneliussen, T. S., Albrechtsen, A. & Nielsen, R. (2014).** ANGSD: Analysis of Next Generation Sequencing Data. *BMC Bioinformatics* 15, 356. [doi:10.1186/s12859-014-0356-4](https://doi.org/10.1186/s12859-014-0356-4).

<a id="ref-roszak2011"></a>
- **Roszak, P. & Köhler, C. (2011).** Polycomb group proteins are required to couple seed coat initiation to fertilization. *PNAS* 108(51), 20826–20831. [doi:10.1073/pnas.1117111108](https://doi.org/10.1073/pnas.1117111108).

<a id="ref-sampson1998"></a>
- **Sampson, J. F. (1998).** Multiple paternity in *Eucalyptus rameliana* (Myrtaceae). *Heredity* 81, 349–355. [doi:10.1046/j.1365-2540.1998.00404.x](https://doi.org/10.1046/j.1365-2540.1998.00404.x).

<a id="ref-smouse2001"></a>
- **Smouse, P. E., Dyer, R. J., Westfall, R. D. & Sork, V. L. (2001).** Two-generation analysis of pollen flow across a landscape. I. Male gamete heterogeneity among females. *Evolution* 55(2), 260–271. [doi:10.1554/0014-3820(2001)055\[0260:TGAOPF\]2.0.CO;2](https://doi.org/10.1554/0014-3820%282001%29055%5B0260:TGAOPF%5D2.0.CO;2).

<a id="ref-usfws2026"></a>
- **U.S. Fish and Wildlife Service (2026).** Recovery plan for slickspot peppergrass (*Lepidium papilliferum*). U.S. Fish and Wildlife Service, Region 1, Portland, Oregon, USA. iii + 32 pages. [ecos.fws.gov/ecp/species/4027](https://ecos.fws.gov/ecp/species/4027)
