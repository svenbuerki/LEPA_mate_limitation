# Population genomics of slickspot peppergrass from seed pools

**What this document is.** The design of the genomics project that
follows the phenotyping: estimating the **genomic diversity and
connectivity** of *Lepidium papilliferum* populations and relating them
to **population size** and to the **reproductive status** predicted from
seed set for plant size (intact, mate-limited, over-producing). The
document covers:
- the goal, hypotheses and objectives (§ 1 – 2);
- what the phenotyping already tells us (§ 3);
- the sampling (§ 4);
- the sequencing and bioinformatics (§ 5 – 6);
- the pilot study and its budget (§ 7);
- what the pilot decides (§ 8).

Populations, demes, sizes and reproductive status come from
[`Seed_bulking.md`](Seed_bulking.md); the genomic features of the
species come from [Buerki et al. (2026)](#ref-buerki2026).

> **In short.** Fragmentation should make genetic drift strongest in
> small, isolated populations. The breeding system can bend that rule
> in two directions:
> - self-incompatibility forces small, mate-limited populations to
>   outcross, so they keep more diversity than their size predicts;
> - escape from self-incompatibility lets even large populations self,
>   so they lose diversity.
>
> To test this, we pool seeds from each phenotyped mother and skim them
> at low depth (about 4× per pool), with no reference genome and no
> mother tissue. The data give her genotype, her outcrossing and her
> fathers. Across mothers, they give each population's diversity,
> inbreeding, connectivity and Ne. These are then related to population
> size, isolation and reproductive status. The first step is a pilot of
> about $20k on the 14 populations whose status is known.

*Status:* draft for discussion, 2026-11-21.

**Contents.** [1. Goal](#1-goal) ·
[2. Hypotheses and objectives](#2-hypotheses-and-objectives) ·
[3. Starting point: populations, sizes and reproductive status](#3-starting-point-populations-sizes-and-reproductive-status) ·
[4. Sampling](#4-sampling) ·
[5. Sequencing](#5-sequencing) ·
[6. Bioinformatics and analyses](#6-bioinformatics-and-analyses) ·
[7. Pilot study](#7-pilot-study) ·
[8. What the pilot decides](#8-what-the-pilot-decides) ·
[References](#references)

---

## 1. Goal

**To estimate the genomic diversity and connectivity of slickspot
peppergrass populations, and to relate them to population size and to
predicted reproductive status.**

The species' range is split into isolated fragments, the Bottleneck
Lineages ([Buerki et al., 2026](#ref-buerki2026)), and its populations
are declining. Small, isolated populations lose diversity by genetic
drift. In a self-incompatible species, that loss has a direct cost:
plants run out of compatible mates
([`Seed_bulking.md` § 2](Seed_bulking.md#2-what-we-know-so-far)).

The phenotyping has given every typed population two things: a **size**
(fertile plants counted in 2025 and 2026) and a **predicted reproductive
status** from seed set for plant size. This project adds the genomic
side, and asks whether diversity follows size and connectivity, as
drift predicts, and where the breeding system makes populations
depart from that rule.

It also answers Recovery Action 7 of the species recovery plan, which
asks for genomics "to inform and prioritize slickspot peppergrass EOs"
([USFWS, 2026](#ref-usfws2026)).

**Why seeds and genome skims.** Every phenotyped mother already has a
seed lot in the LEPA database, with a known population and deme. Seeds
carry the mother and her mates, so one material gives the mother's
genotype and her pollen pool, with no return to the field. Genome
skims analyzed with k-mers need no reference genome
([Buerki et al., 2026](#ref-buerki2026)), which keeps costs low enough
to sample many populations and mothers.

---

## 2. Hypotheses and objectives

### 2.1 Hypotheses

**H1: Fragmentation drives drift in proportion to size and
connectivity.**
- Diversity rises with population size and with connectivity.
- Differentiation and inbreeding are highest in small, isolated
  populations.
- Effective size (Ne) is a fraction of census size that depends on the
  breeding system.

This defines the **expected diversity** of a population given its size
and isolation.

**H2: Self-incompatibility buffers mate-limited populations.**
- Plants that cannot self must outcross, and rare S-alleles are favored,
  because pollen carrying them is accepted by most plants.
- A small, mate-limited population therefore sets little seed but
  keeps **more diversity than expected** for its size.
- Its mothers are outbred (outcrossing about 1, low inbreeding), but
  each mother has few fathers (high correlated paternity).

**H3: Escape from self-incompatibility depletes even large
populations.**
- Selfing plants (over-producing populations) lose diversity through
  inbreeding, whatever their size.
- A large, over-producing population therefore holds **less diversity
  than expected**, with low outcrossing and high inbreeding.
- In such a population, size does not protect diversity.

**Expected pattern.** Plot diversity against population size (with
connectivity as a second axis):
- intact populations follow the drift line;
- mate-limited populations lie on or above it;
- over-producing populations lie below it.

| Status (from phenotyping) | Diversity for size and connectivity | Outcrossing | Fathers per mother | Mothers' inbreeding |
|---|---|---|---|---|
| 🟢 **Reproductively intact** | as expected (the drift line) | about 1 | many | low |
| 🟠 **Mate-limited** | as expected or higher (H2) | about 1 | few | low |
| 🔴 **Over-producing** | lower (H3) | well below 1 | few seeds outcrossed | high |

The breeding-system columns are what make the test causal: they show
*why* a population sits off the line (selfing vs few fathers), not only
that it does.

### 2.2 Objectives

1. **Genomic diversity** of each population and deme: heterozygosity,
   nucleotide diversity and its frequency spectrum, polymorphic markers,
   and inbreeding of the mothers, split into selfing and mating among
   relatives (§ 6.4).
2. **Connectivity** between demes, populations, EOs and Bottleneck
   Lineages, at two time scales: historical differentiation, and current
   pollen immigration; gene flow by pollen (nuclear markers) and by seed
   (maternal plastome) (§ 6.5).
3. **Breeding system** of each mother and population: outcrossing rate
   and correlated paternity (effective number of fathers) (§ 6.3).
4. **Effective population size (Ne)** at three time scales (long-term,
   recent, this season's breeding Ne) and its ratio to census size
   (§ 6.6).
5. **Link to the phenotyping:** relate diversity, inbreeding,
   connectivity and Ne to population size, isolation and predicted
   reproductive status, testing H1 – H3 (§ 6.7).

---

## 3. Starting point: populations, sizes and reproductive status

Summary of [`Seed_bulking.md`](Seed_bulking.md) (§ 6 – 7):

- **Units.** Slick spots less than 50 m apart form a **deme** (the
  plants that mate together), redrawn each season. Slick spots less than
  500 m apart over all seasons form a **population**. The 2025 and 2026
  surveys give **44 populations** in 21 EOs and five BLs. No population
  crosses an EO boundary, and 13 EOs hold exactly one population.
- **Typed populations.** **14 populations** (in 10 EOs) have two seasons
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
| P13 (EO27-1, BL1) | 395 / 191 | 🟢 intact |
| P2 (EO30-1, BL1) | 487 / 154 | 🔴 over-producing |
| P19 (EO8, BL2) | 156 / 720 | not yet clear (switches between seasons) |
| P35 (EO25-A, BL3) | 113 / 887 | 🟢 intact |
| P34 (EO18-7 + EO18-8, BL3) | 523 / 1 150 | 🟢 intact |
| P16 (EO27-1 + EO27RT, BL1) | 549 / 1 442 | 🟠 mate-limited |

  The table is sorted by mean size. It holds small intact populations
  (P43, P39), large mate-limited ones (P16, P8, P42) and a large
  over-producing one (P2), exactly the contrasts H1 – H3 need.
  Sizes vary between seasons (P35: 113 against 887), so size is taken
  as the two-season mean, and its variation is tested as well.
- **Mothers and demes.** These 14 populations hold **1 177 mothers
  measured for size and seed yield** (401 in 2025, 776 in 2026), in 60
  demes in 2025 and 116 in 2026. Each mother is one occurrence with a
  germplasmID, a deme and a seed set for her size.
- **SRK genotypes.** P34 (32 plants), P42 (74) and P13 (12) already
  have SRK genotypes, so their S-allele diversity can be compared with
  genome-wide diversity (§ 6.4).
- **Isolation.** Distances from each population to its nearest
  neighbors, and the number of populations within pollinator and seed
  dispersal range, are computed from the LEPA database. Only distances
  are reported, never coordinates.
- **Candidate sources.** P26 (EO29, BL2) and P28 (EO32, BL3) join the
  frame once their 2026 seed is cleaned
  ([`Seed_bulking.md` § 7.5.3](Seed_bulking.md#753-which-seed-to-clean-next)).

---

## 4. Sampling

### 4.1 Unit: seeds of one phenotyped mother

The sampling unit is the **mother**: one occurrence measured for size
and seed yield, with a germplasmID and a known deme. **No mother tissue
is used.** Her genotype is recovered from her seeds, because every seed
carries one of her two copies of each gene, and the seed coat is her
own tissue.

**Design A: 20 seeds per mother, split into two sub-pools.** Each
mother's 20 seeds are split at random into two sub-pools of 10 seeds, A
and B. Each sub-pool is ground, extracted and sequenced as one library
(about 4×, § 5.3), so each mother costs two libraries.

**Why 10 seeds per sub-pool.** The preliminary extractions (§ 5.3)
give about 20 ng of DNA per seed in small pools. Ten seeds give about
200 ng, safely above the 100 ng at which Illumina DNA Prep normalizes
library yield, with margin for losses, cleanup or a repeat. DNA per
seed is the lab limit that sets the sub-pool size.

```
 Mother's seed lot (germplasmID; known deme and seed set for size)
                     │
          take 20 seeds at random
          ┌──────────┴──────────┐
     sub-pool A            sub-pool B
      10 seeds              10 seeds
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
| Seed coat | 2 | **mum**: her full genotype (a small share of the DNA, assumed 10 %, measured in the lab in the pilot, § 7.2) |

**What one sub-pool of 10 seeds holds.**

| | Mum | Dads |
|---|---|---|
| Gene copies in 10 embryos | 10, all drawn from her 2 | 10, drawn from 1 to 10 fathers |
| Plus seed coats | her genotype again | — |
| **Share of the DNA** | **about 55 %** | **about 45 %** |

- **Mum is sampled over and over.** Ten draws from her 2 copies in each
  sub-pool (20 over both), plus the seed coats, show her full genotype.
  This is why **no mother tissue is needed**.
- **Dads are sampled thinly.** Each seed adds a single copy from its
  father, and there are 1 to 10 fathers per sub-pool (up to 20 over
  both).
- **The shares do not depend on the number of seeds.** With more seeds,
  each father's copy is a thinner slice of the paternal 45 %: about
  4.5 % of the pool per seed with 10 seeds. These are approximate,
  assuming 10 % seed coat and equal DNA per seed.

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
the dads are the alleles **mum does not carry**, at low frequency.

| Mum | Y from mum | Y from the dads | Y in the pool |
|---|:-:|:-:|:-:|
| XX | 0 | 0 – 45 % | 0 – 45 % |
| XY | about 28 % | 0 – 45 % | 28 – 73 % |
| YY | about 55 % | 0 – 45 % | 55 – 100 % |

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

**Why 2 × 10 seeds and not another split.**

| Option | Libraries per mother | What it gives | What it loses |
|---|:-:|---|---|
| 1 pool of 20 seeds | 1 | mum's genotype; foreign alleles (outcrossing) | cannot tell one dad from many at 4× |
| **2 pools of 10 seeds (design A)** | **2** | mum's genotype, outcrossing, **number of dads**, up to about 20 dads per mother; about 200 ng per pool | 30 seeds per mother with the 10 kept; each seed is a thinner slice of the DNA |
| Single seeds | 1 per seed | each seed's dad: full paternity | many times the cost: a fraction of the mothers |

**More seeds, thinner slices.** In a sub-pool of 10 seeds, each dad's
copy is about 4.5 % of the DNA. At about 2.3 reads per marker
(§ 7.3), a given seed's paternal copy is read about once in ten markers.
The signal never comes from a single read: it comes from combining
hundreds of thousands of markers in the model. In exchange, 2 × 10
seeds give:
- **20 paternal gametes per mother,** for the pollen pool, the
  population's allele frequencies (§ 6.4) and the effective number of
  pollen donors (§ 6.6);
- **100 seed pairs between A and B,** from which correlated paternity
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
**at least 10 seeds in every envelope**, so a mother qualifies with 30
seeds or more (20 used, 10 kept). Mothers whose seed is already
reserved for SRK genotyping are not used, so this project draws on no
other project's seed. In the 14 typed populations and P26 and P28,
**1 166 of the 1 215 mothers qualify**. **P10 is the only tight
population.** The pilot needs only 4 mothers per population and season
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

**How many populations and mothers.** H1 – H3 are tested *across*
populations, so the number of populations matters most: every typed
population is sampled, so that size and status vary independently
(§ 3).

**Within a population, the number of mothers is set by the demes, not
by population size.** The simulations of § 7.1 sampled 4 to 20 mothers
from populations built on six real deme structures, from 12 plants in
one deme (P6) to 1 442 plants in 29 demes (P16). They show:

| Estimate | Mothers needed | Depends on population size? |
|---|---|---|
| Diversity (He, within ± 5 %) | **4** | no |
| Reproductive status (intact, mate-limited, over-producing), 98 – 99 % correct | **8** | no |
| Outcrossing and correlated paternity (within ± 0.10, once their bias is calibrated) | **4 – 8** in intact populations; **8 – 20** in mate-limited and over-producing ones, where the number of fathers and selfing vary among mothers | partly: some large populations with many demes need more than 20 |
| Breeding Ne, pollen movement between demes | about 12 per season | through the number of demes |

**Rule, per population and season:**
1. **at least 8 mothers**, and about **12 per season** in the full study;
2. in small populations (P6, P36), **all mothers** with enough seed;
3. in large populations, mothers **spread across demes** in proportion
   to their fertile plants, at least one per deme of 20 or more plants,
   and **2 – 3 mothers in the largest demes**. These separate
   differences within and between demes, and inform the relatedness
   between mothers and their mates that the family model estimates
   (θ, § 6.3).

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

- **DNA extraction from seeds** (preliminary data below). Seeds of a
  sub-pool are ground **dry and together**, so every seed is represented
  and seed-coat mucilage does not swell.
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

**What this means for the sub-pools.** At about 20 ng per seed (the
yield of small pools), a sub-pool of 10 seeds gives **about 200 ng**,
about 8 ng/µL when eluted in 25 µL. That is **twice the 100 ng** at
which DNA Prep normalizes library yield, leaving margin for losses, a
cleanup to improve purity, or a repeat.

**Design: 2 × 10 seeds per mother** (20 seeds, 30 with the 10 kept in
the envelope). The sub-pool size is set by DNA per seed, a lab limit:
below 100 ng, each library would need its own quantification and more
PCR cycles, which brings more duplicates and uneven yields across about
300 libraries. The design fits 1 166 of the 1 215 mothers of the typed
populations and P26 and P28; P10 is tight. Sequencing cost is one
library per sub-pool.

**One nanogram is enough to represent the 10 seeds:** it holds about
400 genome copies, about 40 per seed, while 4× reads only a few copies
at any site. Representation depends on grinding the seeds evenly, not on
the amount of DNA. One seed is likewise enough for a library, so the
single seeds could be sequenced directly if ever needed.

---

## 6. Bioinformatics and analyses

**From reads to objectives.** One pipeline feeds all five objectives:

| Objective | Unit | Data from the pools | Approach | Main outputs |
|---|---|---|---|---|
| 1. Diversity (§ 6.4) | population, deme, mother | allele counts on the shared catalog | allele frequencies and frequency spectrum from counts | He, nucleotide diversity, polymorphic markers, mothers' F |
| 2. Connectivity (§ 6.5) | pairs of demes, populations, EOs, BLs | population allele frequencies; fathers' foreign alleles; plastid reads | differentiation for pools; assignment of fathers; plastome haplotypes | FST, isolation by distance, pollen immigration, pollen vs seed flow |
| 3. Breeding system (§ 6.3) | mother | sub-pools A and B | joint family model | outcrossing, correlated paternity, fathers |
| 4. Ne (§ 6.6) | population | 1 – 3 plus seed output from the phenotyping | three time scales | long-term Ne, breeding Ne (Nb), Nb / N |
| 5. Link to phenotyping (§ 6.7) | population, mother | all of the above | regressions on size, isolation, status | tests of H1 – H3 |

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
2. **The pilot pools themselves:** the reads of one population's pools
   add up to about 40 Gbp (8 mothers × 2 sub-pools × 2.5 Gbp) over
   about 100 genomes (mothers and fathers). That is deep enough to find
   the variants common in each population, with no extra sequencing.

**Check:** diversity comparisons are repeated with a catalog that
leaves out each population's own discoveries, so no population is
measured on a ruler built from itself.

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

### 6.3 Mother, fathers and breeding system (objective 3)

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
  carried into the test of H1 – H3 (§ 6.7).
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
  the deme differentiation). **θ is estimated from the pools
  themselves:** all mothers of a population are fitted at θ = 0, 0.02,
  0.05, 0.10 and 0.20 on a random subset of 5 000 markers, and the
  value with the highest total likelihood is kept for the full fit. In
  one-deme populations θ comes out at 0, as it should. The remaining
  bias is calibrated with in-silico pools of known parents (§ 7.3). The
  estimated θ is itself a measure of mating among relatives, which
  matters for H2.
- **The mother's share of the pool DNA must be known.** The fit needs
  the share of pool DNA that comes from the mother (embryo half plus
  seed coat). Told the right share, it gives the same results at 55 %
  and 70 %. Told the wrong share, outcrossing drops by about 0.3
  (§ 7.1). **It cannot be estimated from the pools:** extra seed-coat
  DNA and selfed seeds both add maternal alleles, so allele counts
  measure only their product (the outcrossed paternal share). The
  likelihood picks a share near 0 whether the truth is 10 % or 40 %
  (§ 7.1). The share is therefore **measured in the lab** (§ 7.2), or
  fixed by extracting embryos without their seed coats.
- **Status is called from thresholds set by simulation,** not from the
  raw estimates: over-producing if outcrossing is below the threshold,
  otherwise mate-limited if correlated paternity is above its
  threshold, otherwise intact. The thresholds come from populations
  simulated with the measured inputs (depth, error, maternal share) and
  are checked on other simulated populations (§ 7.1).
- **Paternity assignment.** Sampled mothers are also candidate fathers,
  since their genotypes are known from their own pools. Where most
  plants of a population are sampled (P6, P36: 12 – 16 fertile plants),
  the fathers of each pool can be **identified**, not only counted: at
  markers where mother *i* is XX and plant *j* carries Y, a likelihood
  tests whether *j* explains *i*'s foreign alleles. Shared foreign
  alleles between the pools of different mothers also show pollen-pool
  overlap between demes.

The simulations behind this model are in § 7.1.

### 6.4 Genomic diversity (objective 1)

**Two samples of each population in the same pools.** A mother's pools
carry her own genotype and the pollen gametes of her fathers. Per
population in the pilot:
- **mothers:** 8 genotypes, well measured because each mother is in
  every seed of her pools (§ 6.3);
- **the paternal gamete pool:** about 160 pollen gametes (8 mothers ×
  20 seeds), from more plants than the mothers themselves. The fathers'
  allele counts are what remains after the mother's share is removed.
  They are discounted for correlated paternity, since seeds sharing a
  father are not independent.

Population and deme **allele frequencies** combine the two, each
weighted by the number of independent genomes it represents. All
estimates below use the shared catalog (§ 6.2).

| Estimate | How | Reads on |
|---|---|---|
| **Expected heterozygosity (He)** | from allele frequencies, with an estimator that uses only pairs of reads from different libraries, so low depth does not inflate it (as in the simulations, § 7.1); rarefied to the same number of mothers | how much diversity a population holds (H1) |
| **Allele frequency spectrum (SFS), nucleotide diversity** | the spectrum estimated jointly from allele counts across markers (the genotype-likelihood approach of ANGSD, [Korneliussen et al., 2014](#ref-korneliussen2014), applied to k-mer counts); nucleotide diversity and Watterson's θ from it | rare alleles are lost first after a bottleneck: **Tajima's D > 0** flags a recent decline (H1) |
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

### 6.5 Connectivity (objective 2)

Connectivity is measured at **two time scales**. Their contrast is the
test of fragmentation (H1).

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
| low | absent | **recently isolated**: fragmentation has cut a once-connected population (H1) |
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
  recent decline through fragmentation (H1).

**Limits.** Ne is precise only when it is small. In large populations
(P16, about 1 000 fertile plants), Nb will come out as "large", with an
open upper bound. The hypotheses turn on the small populations, where
the estimates are precise. Nb depends on correlated paternity, so the
mating-among-relatives correction of § 6.3 is needed here too.

### 6.7 Linking genomics to size and reproductive status (objective 5)

One row per population (14 in the pilot) gives:
- **response variables:** diversity (He, nucleotide diversity, Tajima's
  D), inbreeding (F, and its selfing and relatives components), Nb / N,
  and differentiation from the rest of its lineage;
- **predictors:**
  - **size:** fertile plants, two-season mean, log scale;
  - **isolation:** geographic (distance to the nearest populations,
    populations within dispersal range, § 3) and genetic (historical FST
    and current pollen immigration, § 6.5);
  - **predicted reproductive status:** intact, mate-limited or
    over-producing;
  - **lineage (BL):** a grouping factor.

1. **H1, the drift line:** diversity against log size and isolation,
   fitted on the intact populations (or on all populations with status
   as a covariate). The expected trend is a positive slope with size and
   a negative one with isolation. Nb / N and the long-term Ne vs Nb
   contrast (§ 6.6) show whether drift is recent.
2. **H2 and H3, departures from the line:** each population's residual
   from the drift line, compared by status. Mate-limited populations
   should have zero or positive residuals; over-producing populations
   negative residuals with high F and low outcrossing.
3. **Mechanism:** within each status, outcrossing and correlated
   paternity (§ 6.3) and the two components of F (§ 6.4) explain the
   residuals:
   - a low residual should come with selfing;
   - a high residual with outcrossing, few fathers and, in small
     populations, mating among relatives.
4. **Mothers within populations:** mixed models with mothers nested in
   demes and season as a factor. They test whether a mother's own seed
   set for her size tracks her inbreeding, outcrossing and number of
   fathers. This links genomics to the phenotype plant by plant.

With 14 populations, the pilot estimates effect sizes and directions
more than it gives formal tests. Power grows as the one-season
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
- two sub-pools of 10 seeds per mother;
- 2.5 Gbp per sub-pool, about 2.4 reads per marker;
- the inputs measured in § 7.3: k-mer error of 0.05 %, uneven coverage
  across markers and the measured allele imbalance;
- the mother at 55 % of the pool DNA (embryo half plus 10 % seed coat).

Each mother was fitted with the family model of § 6.3, with θ estimated
from the pools. The mothers were then subsampled by computer to 4 – 20
per population. The pilot runs the same analysis on real data.

**Calling status.** A population is called over-producing if its mean
outcrossing is below a threshold, otherwise mate-limited if its mean
correlated paternity is above a threshold, otherwise intact. The
thresholds were set at 8 mothers on half of the replicate populations,
midway between the median estimates of the two statuses each threshold
separates: **outcrossing 0.60 and correlated paternity 0.35**. They
were scored on the other half only.

| At 8 mothers (90 % range) | Outcrossing | Correlated paternity |
|---|---|---|
| Intact: truth | 0.98 | 0.07 – 0.10 |
| Intact: estimate | 0.68 – 0.97 | 0.11 – 0.27 |
| Mate-limited: truth | 0.98 | 0.36 – 0.49 |
| Mate-limited: estimate | 0.64 – 0.96 | 0.36 – 0.67 |
| Over-producing: truth | 0.43 – 0.57 | 0.15 – 0.20 |
| Over-producing: estimate | 0.21 – 0.56 | 0.02 – 0.24 |

| Mothers | Status called correctly (deme differentiation 0.02 / 0.10) |
|:-:|:-:|
| 4 | 92 % / 98 % |
| **8** | **98 % / 99 %** |
| 12 | 99.6 % / 99.6 % |
| 20 | 100 % / 100 % |

<a id="fig-g1"></a>
![Figure G1](figures_genomics/sim_mothers_2x10.png)

**Figure G1.** Error of the population estimate against the number of
mothers sampled, for six real deme structures (columns, from 12 plants
in one deme to 1 442 plants in 29 demes; deme differentiation 0.10).
Design A: 2 × 10 seeds, 2.5 Gbp per sub-pool, mother 55 % of the pool
DNA, θ estimated from the pools. Lines and bands = 90 % range over
replicate populations and subsamples; green circles = intact, orange
squares = mate-limited, red triangles = over-producing; gray zone =
target precision. **Top:** diversity (He), % of the true value.
**Middle:** outcrossing, after removing the mean bias (estimated at 20
mothers). **Bottom:** correlated paternity (bias not removed: intact
populations sit about 0.1 above zero).

**What they show:**
- **Status is called correctly in 98 – 99 % of populations with 8
  mothers,** whatever the population size. The few errors are
  mate-limited populations called intact.
- **Diversity (He)** is within ± 5 % with 4 mothers in every structure,
  with a bias of about 1 %.
- **Outcrossing and correlated paternity are biased, consistently:**
  outcrossing reads about 0.1 – 0.2 too low, and correlated paternity
  in intact populations about 0.1 too high. The bias is the same across
  population sizes, so status calls hold, but raw estimates are not
  read at face value: they are calibrated with in-silico pools of known
  parents (§ 7.3).
- **They are least precise in large populations with many demes**
  (P34-, P16-like), where mate-limited outcrossing does not narrow to
  ± 0.10 even with 20 mothers (Figure G1). The statuses still stay
  apart.
- **θ estimated from the pools** comes out at 0 in one-deme populations
  and raises outcrossing by about 0.05 in multi-deme populations,
  against a fit without it. Single estimates of θ are noisy; they serve
  the fit, while deme differentiation itself comes from FST (§ 6.5).
- **More sequencing does not help:** at 3.4 Gbp per sub-pool, the
  ranges and status calls are the same as at 2.5 Gbp (compared in fits
  without θ). Precision is limited by seeds and mothers, not reads.
- **Allele imbalance** has no visible effect on the estimates.

**Sensitivity: the mother's share of the pool DNA.** The share depends
on how much DNA the seed coat holds, which is not yet measured. The
same populations were simulated with the mother at 70 % of the pool
DNA:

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
  alleles, so allele counts measure only their product. **The share is
  measured in the lab** (§ 7.2).

Scripts in [`Scripts/genomics/`](Scripts/genomics/):
[`pool_sim.py`](Scripts/genomics/pool_sim.py) (reads from a pool),
[`sim_mothers.py`](Scripts/genomics/sim_mothers.py) (populations and
pools), [`pool_fit.py`](Scripts/genomics/pool_fit.py) (family model),
[`refit.py`](Scripts/genomics/refit.py) (fits with θ estimated),
[`status_calls.py`](Scripts/genomics/status_calls.py) (thresholds and
status calls),
[`sim_mothers_summary.py`](Scripts/genomics/sim_mothers_summary.py)
(Figure G1) and
[`maternal_share_profile.py`](Scripts/genomics/maternal_share_profile.py)
(the maternal-share test).

### 7.2 Design

**All 14 typed populations, 8 mothers each (4 per season):**
**112 mothers and 224 libraries.**
- **Why all 14:** sampling every population, rather than a few in depth,
  is what lets diversity be related to size, isolation and status. The
  14 span 11 to about 1 000 fertile plants, all five lineages and all
  three statuses (§ 3).
- **Small populations:** P6 (4 mothers measured in 2025) and P36 take
  what they have. P10's tight seed lots still give 4 mothers per
  season.
- **Contrasts built into the pilot:**
  - small intact (P43, P39) vs small mate-limited (P6, P36): H2 at small
    size;
  - large intact (P34, P35) vs large over-producing (P2) and large
    mate-limited (P16, P8, P42): H3 and H2 at large size;
  - within EO27, the intact P13 next to the mate-limited P8, P10 and P16;
  - P34, P42 and P13 have SRK genotypes, for S-allele vs genome-wide
    diversity.

**Checks built into the pilot** (no separate preliminary phase):
- **DNA:** yield (Qubit), purity (A260/230 ≥ 1.8, since Qubit does not
  see seed-coat polysaccharides or phenolics) and fragment size are
  measured on every extraction; each 10-seed sub-pool should give
  ≥ 100 ng (§ 5.3).
- **Mother recovery:** each mother's genotype is called from sub-pool A
  alone and from B alone; the two calls must agree.
- **Mother's share of pool DNA (embryo half + seed coat):** the family
  model needs it (§ 6.3, § 7.1), and the pools cannot supply it, since
  seed coat and selfing both add maternal alleles. It is **measured in
  the lab** on seeds of a few mothers: embryos are separated from seed
  coats (after imbibition) and the DNA yield of each is measured with
  the same extraction. Alternative: extract embryos only, which fixes
  the share at 50 % by design but costs DNA per seed (§ 5.3). The
  plastid read share is still estimated from the pools.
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
| Pilot: seed sub-pools (112 mothers × 2) | 224 | ~$13.4k | ~$7.8k |
| Reruns and top-ups (~10 %) | — | ~$1.3k | ~$0.8k |
| **Total** | **~224** | **~$14.7k** | **~$8.6k** |

The rest of the $20k buys more mothers:
- **commercial prep:** about $5k, or about 40 more mothers (about 3 per
  population);
- **in-house prep:** about $11k, or about 160 more mothers (about 11 per
  population). That brings each population to about 19 mothers, enough
  per season for breeding Ne and for differences within and between
  demes.

---

## 8. What the pilot decides

| Question | Decided by | If yes | If no |
|---|---|---|---|
| Do 10 seeds give ≥ 100 ng of clean DNA every time? | the pilot's first extractions; preliminary extractions give about 20 ng per seed (§ 5.3) | 2 × 10 seeds per mother (fits 1 166 of 1 215 mothers; P10 is tight) | smaller elution volume, more seeds where lots allow, or a low-input library protocol |
| Do seed pools recover the mother? | agreement of sub-pools A and B; allele balance (§ 7.2) | seeds only, no mother tissue | more seeds per sub-pool |
| Is 4× enough? | calibration (§ 7.3); duplicate rates | 4× in the full study | 6×, fewer mothers |
| What share of the pool DNA is the mother's? | embryo vs seed-coat DNA on seeds of a few mothers (§ 7.2) | status thresholds and the family model set at the measured share (§ 7.1) | embryos extracted without seed coats, which fixes the share at 50 % |
| Does diversity follow size and isolation (H1)? | the 14 populations (§ 6.7) | drift line as the baseline | other drivers (history, lineage) examined |
| Do mate-limited populations sit on or above the line, and over-producing ones below (H2, H3)? | residuals, outcrossing, inbreeding (§ 6.7) | the predicted status is confirmed by genomics | statuses revised; resources or pollinators reconsidered |
| Is inheritance disomic? | a separate dataset | diploid model per subgenome | tetrasomic model (extension of § 6.3) |

**Full study.** If the pilot answers yes to the first three questions,
the design keeps all 14 typed populations with 12 mothers per season,
then adds P26 and P28 and the one-season populations as they gain a
second season. More populations give the across-population tests of
H1 – H3 their power. Results
feed the traffic light of [`Seed_bulking.md`](Seed_bulking.md) and the
EO ranks it recommends amending with genetics (§ 8 of that document).

---

## References

<a id="ref-austerlitz2001"></a>
- **Austerlitz, F. & Smouse, P. E. (2001).** Two-generation analysis of pollen flow across a landscape. II. Relation between ΦFT, pollen dispersal and interfemale distance. *Genetics* 157(2), 851–857. [doi:10.1093/genetics/157.2.851](https://doi.org/10.1093/genetics/157.2.851).

<a id="ref-buerki2026"></a>
- **Buerki, S., Geisler, M., Martinez, P., Beck, J. & Robertson, I. (2026).** Genomics and phylogenetics inform a species recovery plan for a threatened allopolyploid plant. *Botanical Journal of the Linnean Society* 212(3), 275–291. [doi:10.1093/botlinnean/boaf116](https://doi.org/10.1093/botlinnean/boaf116). Data: NCBI BioProject [PRJNA1305001](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1305001).

<a id="ref-ennos1994"></a>
- **Ennos, R. A. (1994).** Estimating the relative rates of pollen and seed migration among plant populations. *Heredity* 72(3), 250–259. [doi:10.1038/hdy.1994.35](https://doi.org/10.1038/hdy.1994.35).

<a id="ref-hivert2018"></a>
- **Hivert, V., Leblois, R., Petit, E. J., Gautier, M. & Vitalis, R. (2018).** Measuring genetic differentiation from Pool-seq data. *Genetics* 210(1), 315–330. [doi:10.1534/genetics.118.300900](https://doi.org/10.1534/genetics.118.300900).

<a id="ref-jonas2016"></a>
- **Jónás, Á., Taus, T., Kosiol, C., Schlötterer, C. & Futschik, A. (2016).** Estimating the effective population size from temporal allele frequency changes in experimental evolution. *Genetics* 204(2), 723–735. [doi:10.1534/genetics.116.191197](https://doi.org/10.1534/genetics.116.191197).

<a id="ref-korneliussen2014"></a>
- **Korneliussen, T. S., Albrechtsen, A. & Nielsen, R. (2014).** ANGSD: Analysis of Next Generation Sequencing Data. *BMC Bioinformatics* 15, 356. [doi:10.1186/s12859-014-0356-4](https://doi.org/10.1186/s12859-014-0356-4).

<a id="ref-smouse2001"></a>
- **Smouse, P. E., Dyer, R. J., Westfall, R. D. & Sork, V. L. (2001).** Two-generation analysis of pollen flow across a landscape. I. Male gamete heterogeneity among females. *Evolution* 55(2), 260–271. [doi:10.1554/0014-3820(2001)055\[0260:TGAOPF\]2.0.CO;2](https://doi.org/10.1554/0014-3820%282001%29055%5B0260:TGAOPF%5D2.0.CO;2).

<a id="ref-usfws2026"></a>
- **U.S. Fish and Wildlife Service (2026).** Recovery plan for slickspot peppergrass (*Lepidium papilliferum*). U.S. Fish and Wildlife Service, Region 1, Portland, Oregon, USA. iii + 32 pages. [ecos.fws.gov/ecp/species/4027](https://ecos.fws.gov/ecp/species/4027)
