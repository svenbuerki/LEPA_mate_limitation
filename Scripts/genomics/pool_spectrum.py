"""pool_spectrum.py — Figure G1: the three hypotheses inside one mother's pools.
One simulated family per status: 50 seeds split at random into sub-pools A and B
(25 embryos each, seed coats removed), no read sampling.

  top     who fathered the 50 seeds (numbers = fathers; "self" = selfed seed): the truth,
          not seen in the data
  bottom  what the pools show:
    left  outcrossing read from the AMOUNT of foreign alleles (alleles the mother lacks):
          t = 2 x mean share of the foreign allele / mean population frequency, at the
          markers where the mother is homozygous (separates H3)
    right rare foreign alleles (population frequency < 5 %, almost always from one
          father) found in BOTH sub-pools, % of those found (separates H2)
Output: ../../figures_genomics/pool_spectrum.png (run from Scripts/genomics).
"""
import matplotlib.pyplot as plt
import numpy as np

L = 30_000
N = 25                                   # seeds per sub-pool
RARE = 0.05
RNG = np.random.default_rng(2026)
COL = {"intact": "#2E7D32", "mate-limited": "#F57C00", "over-producing": "#C62828"}
FAMILIES = {                             # status: (selfing rate, fathers; None = one per seed)
    "intact": (0.0, None),
    "mate-limited": (0.0, 2),
    "over-producing": (0.7, None),
}
TITLE = {"intact": "H1: intact\nall seeds outcrossed, 50 fathers",
         "mate-limited": "H2: mate-limited\nall seeds outcrossed, 2 fathers",
         "over-producing": "H3: over-producing\n70 % of seeds selfed"}


def sfs_q(n, two_n=100):
    i = np.arange(1, two_n)
    w = 1 / i + 1 / (two_n - i)
    return RNG.choice(i, size=n, p=w / w.sum()) / two_n


def family(s, k):
    q = sfs_q(L)
    g_m = (RNG.random(L) < q).astype(int) + (RNG.random(L) < q)
    n_fathers = 2 * N if k is None else k
    g_f = (RNG.random((n_fathers, L)) < q).astype(int) + (RNG.random((n_fathers, L)) < q)
    father = np.arange(2 * N) if k is None else RNG.integers(0, k, 2 * N)
    selfed = RNG.random(2 * N) < s
    mat = RNG.random((2 * N, L)) < g_m / 2                         # egg: one of mum's copies
    pat_self = RNG.random((2 * N, L)) < g_m / 2                    # selfed: mum again
    pat_out = RNG.random((2 * N, L)) < g_f[father] / 2              # pollen: one of dad's copies
    pat = np.where(selfed[:, None], pat_self, pat_out)
    y = mat.astype(int) + pat                                       # Y copies per embryo
    seeds_y = np.stack([(y[:N] > 0).sum(0), (y[N:] > 0).sum(0)])     # seeds carrying Y, A and B
    share = np.stack([y[:N].sum(0), y[N:].sum(0)]) / (2 * N)        # share of Y, A and B
    return g_m, q, seeds_y, share, np.where(selfed, -1, father)


fig = plt.figure(figsize=(10.5, 6.6))
gs = fig.add_gridspec(2, 6, height_ratios=[0.5, 1], hspace=0.28, wspace=0.9)
t_hat, t_true, both = {}, {}, {}
for j, (st, (s, k)) in enumerate(FAMILIES.items()):
    g_m, q, seeds_y, share, who = family(s, k)
    xx = g_m == 0                                                   # Y is foreign
    t_hat[st] = 2 * share[:, xx].mean() / q[xx].mean()
    t_true[st] = (who >= 0).mean()
    rare = xx & (q < RARE)
    a, b = seeds_y[0][rare], seeds_y[1][rare]
    seen = (a > 0) | (b > 0)
    both[st] = 100 * ((a > 0) & (b > 0)).sum() / max(seen.sum(), 1)

    ax = fig.add_subplot(gs[0, 2 * j:2 * j + 2])
    for r, row in enumerate((who[:N], who[N:])):                   # each sub-pool: 5 x 5 block
        for i, f in enumerate(row):
            x, y = (i % 5) + 6 * r, -(i // 5)
            face = "#EEEEEE" if f < 0 else COL[st]
            ax.scatter(x, y, s=95, color=face, edgecolor="#555", lw=0.6,
                       alpha=1 if f < 0 else 0.35)
            ax.text(x, y, "self" if f < 0 else str(f + 1),
                    ha="center", va="center", fontsize=3.6 if f < 0 else 5, color="#222")
        ax.text(2 + 6 * r, 0.85, "AB"[r], ha="center", va="center", fontsize=9, weight="bold")
    ax.set_xlim(-0.7, 10.7)
    ax.set_ylim(-4.6, 1.3)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(TITLE[st], fontsize=10)

names = ["H1\nintact", "H2\nmate-limited", "H3\nover-producing"]
cols = [COL[st] for st in FAMILIES]
ax = fig.add_subplot(gs[1, 0:3])
v = [t_hat[st] for st in FAMILIES]
ax.bar(names, v, color=cols, width=0.55)
for x, (st, val) in enumerate(zip(FAMILIES, v)):
    ax.text(x, val + 0.03, f"{val:.2f}", ha="center", fontsize=9)
    ax.plot([x - 0.32, x + 0.32], [t_true[st]] * 2, color="#222", lw=1.5, ls=":")
ax.plot([], [], color="#222", lw=1.5, ls=":", label="true: share of\nseeds outcrossed")
ax.legend(frameon=False, fontsize=8, loc="center right", bbox_to_anchor=(1.02, 0.5))
ax.set_ylim(0, 1.15)
ax.set_ylabel("Outcrossing", fontsize=9)
ax.set_title("How much foreign DNA the pools hold\n→ outcrossing (separates H3)", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)

ax = fig.add_subplot(gs[1, 3:6])
v = [both[st] for st in FAMILIES]
ax.bar(names, v, color=cols, width=0.55)
for x, val in enumerate(v):
    ax.text(x, val + 2, f"{val:.0f} %", ha="center", fontsize=9)
ax.set_ylim(0, 110)
ax.set_ylabel("Rare foreign alleles found\nin both A and B (%)", fontsize=9)
ax.set_title("Whether A and B share foreign alleles\n→ correlated paternity (separates H2)", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)

fig.savefig("../../figures_genomics/pool_spectrum.png", dpi=200, bbox_inches="tight")
print("wrote ../../figures_genomics/pool_spectrum.png", {k: round(v, 2) for k, v in t_hat.items()},
      {k: round(v) for k, v in both.items()})
