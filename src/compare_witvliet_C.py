"""Compare the Witvliet rules found with the authors' C and with each adult's own (Witvliet-adjusted) C.

Usage (from the repository root): python src/compare_witvliet_C.py
Needs the runs in results/witvliet_adult{1,2} and results/witvliet_adult{1,2}_ownC (see README).
Writes results/witvliet_ownC_comparison.csv and prints a summary.
"""
import numpy as np
from plot_si_figures import GENES
from scm import load

IU = np.triu_indices(18)
PAIRS = [f"{GENES[i]}/{GENES[j]}" for i, j in zip(*IU)]
SAME = np.array([i == j for i, j in zip(*IU)])
ALPHAS = {1: ("15.8490", "15.8490"), 2: ("6.3096", "7.9430")}  # cross-validated alpha: authors' C, own C


def z(folder, a):
    return load(f"{folder}/zscores_{a}.csv")[IU]


def rules(Z):
    return set(np.where(np.nan_to_num(Z) >= 2)[0])


cook = rules(z("results/authors_inputs", "0.2150"))
rows, sets = {}, {}
for setting in ("cross-validated", "0.215"):
    print(f"\n== alpha: {setting}")
    for k in (1, 2):
        a_old, a_new = ALPHAS[k] if setting == "cross-validated" else ("0.2150", "0.2150")
        old, new = z(f"results/witvliet_adult{k}", a_old), z(f"results/witvliet_adult{k}_ownC", a_new)
        rows[f"adult{k} {setting} authors' C"], rows[f"adult{k} {setting} own C"] = old, new
        r_old, r_new = rules(old), rules(new)
        sets[k, setting] = r_new, r_old
        ok = ~np.isnan(old) & ~np.isnan(new)
        print(f"adult {k} (alpha {float(a_old):g} -> {float(a_new):g}): rules {len(r_old)} -> {len(r_new)}, "
              f"kept {len(r_old & r_new)}, lost {sorted(PAIRS[i] for i in r_old - r_new)}, "
              f"gained {sorted(PAIRS[i] for i in r_new - r_old)}")
        print(f"   same-gene rules {sum(SAME[i] for i in r_old)} -> {sum(SAME[i] for i in r_new)}; "
              f"also in Cook {len(r_old & cook)} -> {len(r_new & cook)}; "
              f"z-score correlation old vs new {np.corrcoef(old[ok], new[ok])[0, 1]:.3f}")
    both_old = sets[1, setting][1] & sets[2, setting][1]
    both_new = sets[1, setting][0] & sets[2, setting][0]
    print(f"rules in both adults: {len(both_old)} -> {len(both_new)}: {sorted(PAIRS[i] for i in both_new)}")

with open("results/witvliet_ownC_comparison.csv", "w") as f:
    f.write("gene_pair," + ",".join(f"z {c}" for c in rows) + "\n")
    for i, p in enumerate(PAIRS):
        f.write(p + "," + ",".join("" if np.isnan(v[i]) else f"{v[i]:.3f}" for v in rows.values()) + "\n")
