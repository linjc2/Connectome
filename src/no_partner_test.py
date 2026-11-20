"""Test whether left/right partner neurons drive the same-gene rules: refit the SCM without partner pairs.

Partners (e.g. AVAL and AVAR) have identical rows in X and often share a gap junction. Here every left/right partner
pair is removed from the contact matrix C (and so from the fit and the randomization), and the SCM is rerun on all
four connectomes at the alphas of the main analysis.

Usage (from the repository root): python src/no_partner_test.py [lr|class]
  lr    (default) remove left/right partner pairs (AVAL-AVAR): 83 pairs
  class remove every pair of neurons in the same class, including dorsal/ventral members (IL1DL-IL1VL): 160 pairs
Writes results/no_partners[_class]/<connectome>_<alpha>/ and prints the comparison.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from plot_si_figures import GENES
from scm import load

REF = "data/reference_authors"
MODE = sys.argv[1] if len(sys.argv) > 1 else "lr"
OUT = "results/no_partners" + ("_class" if MODE == "class" else "")
RUNS = {  # name: (B, original results folder, alphas)
    "cook": (f"{REF}/GapJunctContact.csv", "results/authors_inputs", ["0.2150"]),
    "varshney": ("data/processed/B_varshney.csv", "results/varshney", ["0.1200", "0.2150"]),
    "witvliet_adult1": ("data/processed/B_witvliet_adult1.csv", "results/witvliet_adult1", ["15.8490", "0.2150"]),
    "witvliet_adult2": ("data/processed/B_witvliet_adult2.csv", "results/witvliet_adult2", ["6.3096", "0.2150"]),
}
SAME_GENE = [f"{g}/{g}" for g in GENES]


def partner_matrix(names):
    idx = {n: i for i, n in enumerate(names)}
    P = np.zeros((len(names), len(names)), dtype=int)
    for n in names:
        if n.endswith("L") and n[:-1] + "R" in idx:
            P[idx[n], idx[n[:-1] + "R"]] = P[idx[n[:-1] + "R"], idx[n]] = 1
    return P


def class_matrix(names):
    """Same-class pairs: strip the L/R side, then a D/V position when the class has both (IL1DL, IL1VL -> IL1)."""
    s = set(names)
    side = {n: n[:-1] if n[-1] in "LR" and n[:-1] + ("R" if n[-1] == "L" else "L") in s else n for n in names}
    bases = set(side.values())
    cls = {n: b[:-1] if b[-1] in "DV" and {b[:-1] + "D", b[:-1] + "V"} <= bases and b != "RID" else b
           for n, b in side.items()}  # RID is a single neuron, not a dorsal RIV
    P = np.array([[int(cls[a] == cls[b] and a != b) for b in names] for a in names])
    return P


def run(job):
    name, a, C_path, B_path, X_path = job
    out = f"{OUT}/{name}_{a}"
    if not os.path.exists(f"{out}/zscores_{a}.csv"):
        subprocess.run([sys.executable, "-W", "ignore", "src/scm.py", C_path, B_path, X_path, a, out], check=True)
    return name, a


def main():
    os.makedirs(f"{OUT}/inputs", exist_ok=True)
    names = open(f"{REF}/NeurNamesContact.csv").read().split()
    C, X_path = load(f"{REF}/ContactSubgraphMatrix.csv", int), f"{REF}/INXExpressionJustContact.csv"
    P = partner_matrix(names) if MODE == "lr" else class_matrix(names)
    C2 = C * (1 - P)
    np.savetxt(f"{OUT}/inputs/C_no_partners.csv", C2, fmt="%d", delimiter=",")
    print(f"{MODE} pairs: {int(np.triu(P).sum())}, of which touching: {int(np.triu(P * C).sum())} (removed from C)")
    jobs = []
    for name, (B_path, _, alphas) in RUNS.items():
        B = load(B_path, int)
        print(f"{name}: partner gap junctions removed {int(np.triu(B * P).sum())} of {int(np.triu(B).sum())}")
        np.savetxt(f"{OUT}/inputs/B_{name}.csv", B * C2, fmt="%d", delimiter=",")
        jobs += [(name, a, f"{OUT}/inputs/C_no_partners.csv", f"{OUT}/inputs/B_{name}.csv", X_path) for a in alphas]
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(run, jobs))

    IU = np.triu_indices(18)
    pairs = [f"{GENES[i]}/{GENES[j]}" for i, j in zip(*IU)]
    for a_set in ("main", "0.2150"):
        print(f"\n== z-scores, with partners -> without partners ({'main alphas' if a_set == 'main' else 'alpha 0.215'})")
        before, after = {}, {}
        for name, (_, orig, alphas) in RUNS.items():
            a = alphas[0] if a_set == "main" else "0.2150"
            before[name] = load(f"{orig}/zscores_{a}.csv")[IU]
            after[name] = load(f"{OUT}/{name}_{a}/zscores_{a}.csv")[IU]
        sig_b = np.array([np.nan_to_num(before[n]) >= 2 for n in RUNS])
        sig_a = np.array([np.nan_to_num(after[n]) >= 2 for n in RUNS])
        for k, p in enumerate(pairs):
            if sig_b[:, k].sum() >= 3 or sig_a[:, k].sum() >= 3 or p in ("inx-9/inx-9", "inx-3/inx-3"):
                row = "  ".join(f"{before[n][k]:5.1f}->{after[n][k]:5.1f}" for n in RUNS)
                print(f"{p:15s} {row}   in {int(sig_b[:, k].sum())}/4 -> {int(sig_a[:, k].sum())}/4")
        same = [pairs.index(s) for s in SAME_GENE]
        diff = [k for k in range(len(pairs)) if k not in same]
        print("significant same-gene rules (sum over 4 connectomes):", int(sig_b[:, same].sum()), "->",
              int(sig_a[:, same].sum()))
        print("significant different-gene rules:", int(sig_b[:, diff].sum()), "->", int(sig_a[:, diff].sum()))
        print("rules in all four:", [pairs[k] for k in np.where(sig_a.all(0))[0]])


if __name__ == "__main__":
    main()
