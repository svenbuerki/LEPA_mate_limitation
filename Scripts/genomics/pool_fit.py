"""pool_fit.py — joint (composite-likelihood) family model for two seed
sub-pools of one mother, no mother tissue. Replaces the call-then-count
estimator of pool_sim.estimate (biased: paternal alleles leak into the
mother's calls when sires are few).

Family configuration = selfed seeds per sub-pool (sA, sB) + K' sires, the
outcrossed seeds of each sub-pool spread over them round-robin (equal seed
DNA assumed). Per site, with population frequency q (other mothers' pools):
  mother g ~ HWE(q); maternal-origin alt gametes in A ~ Bin(n + sA, g/2)
  (maternal gametes + selfed 'paternal' gametes), same for B;
  sire j with (kAj, kBj) seeds: h ~ HWE(q), alt gametes Bin(kAj, h/2), Bin(kBj, h/2);
  pool alt fraction = c g/2 + (1 - c) i / (2n), i = alt gametes in the sub-pool;
  reads ~ Binomial with symmetric error.
Summed over g and i, multiplied over sites; the best configuration gives
t = outcrossed share and rp = P(two outcrossed seeds from different
sub-pools share a sire); Nep = 1 / rp. Mother genotypes = per-site posterior.

Options (defaults reproduce the original model):
  theta  mating among relatives: sires come from the mother's deme, whose allele
         frequency is correlated with her genotype (Balding-Nichols, F_ST = theta).
         Given mother genotype g, sire alleles are drawn at
         q_g = (q (1 - theta) / theta + g) / ((1 - theta) / theta + 2),
         and sire genotypes carry inbreeding theta around q_g.
  bal    per-marker capture share of the alt allele (allele imbalance, from the
         catalog plant); read fraction f -> f b / (f b + (1 - f)(1 - b)).
  f_grid the mother's own inbreeding F (e.g. from past selfing), fitted per mother
         over these values: mother prior (1-q)^2 + F q(1-q), 2q(1-q)(1-F), q^2 + F q(1-q).
         Without it, an inbred mother's excess homozygosity is absorbed by theta,
         which then expects too few foreign alleles and overestimates outcrossing.
         Returned as F_hat. None (default) = outbred mother (F = 0).
Sites are grouped by frequency bin, so each configuration costs small matrix products.
"""
from __future__ import annotations

import numpy as np
from scipy.signal import convolve2d
from scipy.stats import binom

N_BINS = 40
K_CAND = (1, 2, 3, 4, 5, 6, 8, 10, 14, 20)


def configs(n):
    out = []
    for S in range(2 * n + 1):
        sA, sB = (S + 1) // 2, S // 2
        oA, oB = n - sA, n - sB
        if oA + oB == 0:
            out.append((sA, sB, [], 0.0, 0))
            continue
        for K in sorted({min(k, oA + oB) for k in K_CAND}):
            kA = np.bincount(np.arange(oA) % K, minlength=K)              # A: sires 0, 1, ...
            kB = np.bincount(K - 1 - np.arange(oB) % K, minlength=K)      # B: from the other end
            if K < max(oA, oB) and K > 0:                                 # few sires: both pools share
                kB = np.bincount(np.arange(oB) % K, minlength=K)
            rp = float((kA * kB).sum() / (oA * oB)) if oA * oB else np.nan
            out.append((sA, sB, list(zip(kA, kB)), rp, K))
    return out


def prior_tables(n, cfg, qbins, sire_f=0.0):
    """P(iA, iB | g, q-bin) for one configuration: array (bins, 3, 2n+1, 2n+1).
    sire_f: sire genotypes drawn with inbreeding sire_f around the bin frequency
    (a sire from a drifted deme is more homozygous relative to the population)."""
    sA, sB, sires, _, _ = cfg
    S = 2 * n + 1
    out = np.zeros((len(qbins), 3, S, S))
    for b, q in enumerate(qbins):
        pq = q * (1 - q)
        hw = np.array([(1 - q) ** 2 + sire_f * pq, 2 * pq * (1 - sire_f), q ** 2 + sire_f * pq])
        sire_dist = np.ones((1, 1))
        for kA, kB in sires:
            ker = sum(hw[h] * np.outer(binom.pmf(np.arange(kA + 1), kA, h / 2),
                                       binom.pmf(np.arange(kB + 1), kB, h / 2)) for h in range(3))
            sire_dist = convolve2d(sire_dist, ker)
        for g in range(3):
            mat = np.outer(binom.pmf(np.arange(n + sA + 1), n + sA, g / 2),
                           binom.pmf(np.arange(n + sB + 1), n + sB, g / 2))
            d = convolve2d(mat, sire_dist)
            out[b, g, :d.shape[0], :d.shape[1]] = d[:S, :S]
    return out


def fit_family(aA, tA, aB, tB, q, n, c=0.10, err=5e-4, cache=None, theta=0.0, bal=None,
               f_grid=None):
    qc = np.clip(q, 0.01, 0.99)
    edges = np.linspace(0.01, 0.99, N_BINS + 1)
    qbins = (edges[:-1] + edges[1:]) / 2

    def binof(x):
        return np.clip(np.digitize(np.clip(x, 0.01, 0.99), edges) - 1, 0, N_BINS - 1)

    S = 2 * n + 1
    i = np.arange(S)
    pq = qc * (1 - qc)
    priors = [(F, np.stack([(1 - qc) ** 2 + F * pq, 2 * pq * (1 - F), qc ** 2 + F * pq], 1))
              for F in (f_grid if f_grid is not None else (0.0,))]            # mother prior (L, 3)
    em, groups = {}, {}
    for g in range(3):
        f = np.broadcast_to(c * g / 2 + (1 - c) * i / (2 * n), (len(q), S))
        if bal is not None:
            b = bal[:, None]
            f = f * b / (f * b + (1 - f) * (1 - b))
        f = f * (1 - err) + (1 - f) * err
        em[("A", g)] = binom.pmf(aA[:, None], tA[:, None], f)
        em[("B", g)] = binom.pmf(aB[:, None], tB[:, None], f)
        qg = qc if theta <= 0 else (qc * (1 - theta) / theta + g) / ((1 - theta) / theta + 2)
        bi = binof(qg)                                                     # sire-frequency bin
        groups[g] = [(b, np.flatnonzero(bi == b)) for b in np.unique(bi)]
    best = None
    for cfg in configs(n):
        key = (n, cfg[0], cfg[1], tuple(cfg[2]), theta)
        if cache is not None and key in cache:
            P = cache[key]
        else:
            P = prior_tables(n, cfg, qbins, sire_f=max(theta, 0.0))
            if cache is not None:
                cache[key] = P
        site_g = np.empty((len(q), 3))
        for g in range(3):
            eA, eB = em[("A", g)], em[("B", g)]
            for b, idx in groups[g]:
                site_g[idx, g] = ((eA[idx] @ P[b, g]) * eB[idx]).sum(1)
        for F, hw_site in priors:
            sg = site_g * hw_site
            lik = sg.sum(1)
            ll = np.log(np.maximum(lik, 1e-300)).sum()
            if best is None or ll > best[0]:
                best = (ll, cfg, sg / np.maximum(lik[:, None], 1e-300), F)
    ll, (sA, sB, sires, rp, K), post, F_hat = best
    t_hat = 1 - (sA + sB) / (2 * n)
    return dict(t_hat=t_hat, rp_hat=rp if t_hat > 0 else np.nan, K_hat=K,
                g_post=post, ll=ll, F_hat=F_hat)
