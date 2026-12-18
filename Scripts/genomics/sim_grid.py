"""sim_grid.py — the whole range from intact to self-compatible: populations simulated
on a grid of mean selfing (0 - 90 %) x number of fathers per mother (1 - 20), with the
pilot design (8 mothers, 2 x 25 embryos, seed coats removed, measured depth, error,
allele imbalance and coverage noise). Pools are saved (npz) for refit.py; calls and
the figure come from grid_calls.py.

  PYTHONHASHSEED=0 python sim_grid.py <out_dir> [reps] [workers]
Each population: deme structure of P42 2026 (334 plants, 3 demes), deme
differentiation 0.02; every plant draws its selfing rate (beta, mean s, concentration
20) and its number of fathers (1 + Poisson(k)), as in sim_mothers.py.
File names: P42_2026_s<selfing %>-k<k>_<f_deme>_<rep>.npz (status field = grid cell).
"""
import os
import sys

os.environ.setdefault("SEEDS", "25")
os.environ.setdefault("READS", "2.4")
os.environ.setdefault("C_TRUE", "0.0")          # embryos only: mother 50 %
#   whole seeds: C_TRUE=0.33 (seed coat a third of the DNA, mother 67 %), C_SD per mother
os.environ.setdefault("IMBAL", "1")
os.environ.setdefault("OVERDISP", "0.04")
os.environ.setdefault("FDEME", "0.02")
os.environ["FIT"] = "0"

from multiprocessing import Pool  # noqa: E402

import sim_mothers as sm  # noqa: E402

SELFING = (0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 0.9)
EXTRA_FATHERS = (0, 1, 2, 4, 9, 19)               # fathers per mother = 1 + Poisson(k)
STRUCT = "P42_2026"
M_MOTHERS = 8


def cell(s, k):
    return f"s{round(100 * s):02d}-k{k}"


def init(out):
    sm.SAVE = out
    sm.M_MAX = M_MOTHERS
    for s in SELFING:
        for k in EXTRA_FATHERS:
            sm.STATUS[cell(s, k)] = dict(s=max(s, 0.005), kappa=20.0, k=float(k))


def main():
    out = sys.argv[1]
    reps = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    workers = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    os.makedirs(out, exist_ok=True)
    sizes = sm.deme_sizes()[STRUCT]
    jobs = [(STRUCT, sizes, cell(s, k), sm.FDEME[0], r)
            for s in SELFING for k in EXTRA_FATHERS for r in range(reps)]
    with Pool(workers, initializer=init, initargs=(out,)) as pool:
        for i, _ in enumerate(pool.imap_unordered(sm.replicate, jobs)):
            print(f"{i + 1}/{len(jobs)}", flush=True)
    print("done")


if __name__ == "__main__":
    main()
