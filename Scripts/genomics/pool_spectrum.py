"""pool_spectrum.py — the model behind the seed pools, drawn: expected allele shares
in the two sub-pools (A, B; 10 embryos each, seed coats removed) of one mother, for
the three reproductive statuses. No read sampling: these are the levels the family
model (pool_fit.py) fits from read counts summed over markers.

  top    allele shares in sub-pool A: the mother's backbone (markers where she is
         heterozygous, around 25 - 75 %) and the fathers' foreign alleles (markers
         where she is homozygous, in steps of 5 % = one seed)
  bottom foreign-allele share in A against B at the same markers (darker = more
         markers); r = correlation of A and B beyond what the population allele
         frequency predicts: shared fathers put the same foreign alleles in both
Output: ../../figures_genomics/pool_spectrum.png (run from Scripts/genomics).
"""
import matplotlib.pyplot as plt
import numpy as np

L = 30_000
N = 10                                   # seeds per sub-pool
RNG = np.random.default_rng(2026)
COL = {"intact": "#2E7D32", "mate-limited": "#F57C00", "over-producing": "#C62828"}
BACKBONE = "#9E9E9E"
FAMILIES = {                             # status: (selfing rate, fathers; None = one per seed)
    "intact": (0.0, None),
    "mate-limited": (0.0, 2),
    "over-producing": (0.7, None),
}
TITLE = {"intact": "Intact\nall seeds outcrossed, 20 fathers",
         "mate-limited": "Mate-limited\nall seeds outcrossed, 2 fathers",
         "over-producing": "Over-producing\n70 % of seeds selfed"}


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
    share = np.stack([y[:N].sum(0), y[N:].sum(0)]) / (2 * N)        # A, B: share of allele Y
    return g_m, share, q


fig, axes = plt.subplots(2, 3, figsize=(10.5, 6.4), gridspec_kw=dict(height_ratios=[1, 1.15]))
for ax in axes[0, 1:]:
    ax.sharey(axes[0, 0])
edges = np.arange(-0.025, 1.026, 0.05)
for j, (st, (s, k)) in enumerate(FAMILIES.items()):
    g_m, share, q = family(s, k)
    hom = g_m != 1
    foreign = np.where(g_m == 0, share, 1 - share)                  # allele mum lacks
    ax = axes[0, j]
    het_a = share[0][~hom]
    for_a = foreign[0][hom]
    fa = for_a[for_a > 0]
    ax.hist([fa, het_a], bins=edges, stacked=True, color=[COL[st], BACKBONE], rwidth=0.85,
            weights=[np.full(fa.size, 100 / L), np.full(het_a.size, 100 / L)],
            label=["mother homozygous: fathers' foreign alleles",
                   "mother heterozygous: her alleles + fathers'"])
    ax.text(0.98, 0.95, f"no foreign allele:\n{100 * (for_a == 0).sum() / L:.0f} % of markers",
            transform=ax.transAxes, ha="right", va="top", fontsize=8, color="#555")
    ax.set_title(TITLE[st], fontsize=10)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "25", "50", "75", "100"])
    ax.set_xlabel("Share of the allele in sub-pool A (%)", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    if j == 0:
        ax.set_ylabel("Markers (%)", fontsize=9)

    ax = axes[1, j]
    fa_ab = foreign[:, hom]
    seen = (fa_ab > 0).any(0)
    lev = np.arange(0, 0.551, 0.05)
    h, _, _ = np.histogram2d(fa_ab[0][seen], fa_ab[1][seen], bins=[lev - 0.025, lev - 0.025])
    h = 100 * h / max(seen.sum(), 1)
    ax.imshow(np.ma.masked_equal(h.T, 0), origin="lower", cmap="Greys",
              extent=(-0.025, 0.525, -0.025, 0.525), vmin=0, vmax=max(h.max(), 1e-9) * 0.6)
    ax.plot([0, 0.5], [0, 0.5], color=COL[st], lw=1, ls="--")
    ax.set_xlim(-0.025, 0.525)
    ax.set_ylim(-0.025, 0.525)
    ax.set_xticks([0, 0.25, 0.5], ["0", "25", "50"])
    ax.set_yticks([0, 0.25, 0.5], ["0", "25", "50"])
    ax.set_xlabel("Foreign allele in A (%)", fontsize=9)
    if j == 0:
        ax.set_ylabel("Foreign allele in B (%)", fontsize=9)
    qf = np.where(g_m == 0, q, 1 - q)[hom]                            # foreign allele's frequency
    X = np.stack([np.ones(qf.size), qf], 1)
    res = [v - X @ np.linalg.lstsq(X, v, rcond=None)[0] for v in fa_ab]
    r = np.corrcoef(res[0], res[1])[0, 1]                           # beyond allele frequency
    ax.set_title(f"shared fathers: r = {r:.2f}", fontsize=9, color="#333")
    ax.set_aspect("equal")

h1, l1 = axes[0, 0].get_legend_handles_labels()
fig.legend([h1[1]], [l1[1]], loc="upper left", bbox_to_anchor=(0.06, 1.0), frameon=False, fontsize=9)
fig.legend([h1[0]], ["mother homozygous: fathers' foreign alleles (colored by status)"],
           loc="upper right", bbox_to_anchor=(0.98, 1.0), frameon=False, fontsize=9)
fig.tight_layout(rect=(0, 0, 1, 0.95))
fig.savefig("../../figures_genomics/pool_spectrum.png", dpi=200)
print("wrote ../../figures_genomics/pool_spectrum.png")
