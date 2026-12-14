"""Two checks on the significance test: the variance of O under chance, and multiple testing.

1. Variance. b' lists every touching pair twice, as (i, j) and (j, i), but both entries are the same link, one coin
   flip in the randomized ensemble. The authors' formula, var(O) = A^2 p(1 - p), treats them as two independent coins
   and so leaves out their covariance. Here each link is one coin: the two columns of A are added first, then squared.
   For a same-gene rule both copies count equally, so its standard deviation grows by sqrt(2).
2. Multiple testing. z >= 2 is applied to ~168 gene pairs at once without correction. Here: the expected number of
   chance passes, Benjamini-Hochberg false discovery rate (5%) and Bonferroni, with both variance formulas.

Usage (from the repository root): python src/variance_check.py
Writes results/variance_check/zscores_onecoin_<connectome>_<alpha>.csv and results/variance_check/summary.csv.
"""
import os
import subprocess
import tempfile
import numpy as np
from scipy.stats import norm
from plot_si_figures import GENES
from scm import load, ridge_operator

REF = "data/reference_authors"
OUT = "results/variance_check"
BIN = os.path.abspath("results/bin/alpha_matrix.out")
C, X = load(f"{REF}/ContactSubgraphMatrix.csv", int), load(f"{REF}/INXExpressionJustContact.csv", int)
RUNS = {  # name: (B, cross-validated alpha)
    "cook": (f"{REF}/GapJunctContact.csv", 0.215),
    "varshney": ("data/processed/B_varshney.csv", 0.12),
    "witvliet_adult1": ("data/processed/B_witvliet_adult1.csv", 15.849),
    "witvliet_adult2": ("data/processed/B_witvliet_adult2.csv", 6.3096),
}
IU = np.triu_indices(18)
PAIRS = [f"{GENES[i]}/{GENES[j]}" for i, j in zip(*IU)]
SAME = np.array([i == j for i, j in zip(*IU)])


def link_probabilities(B):
    """p_ij of the authors' maximum-entropy ensemble (alpha_matrix.cpp, 100 iterations)."""
    n = len(B)
    with tempfile.TemporaryDirectory() as wd:
        np.savetxt(f"{wd}/B.txt", B, fmt="%d", delimiter="\t", newline="\t")
        np.savetxt(f"{wd}/C.txt", C, fmt="%d", delimiter="\t", newline="\t")
        subprocess.run([BIN, "B.txt", "C.txt", str(n), "100"], cwd=wd, check=True, capture_output=True)
        return load(f"{wd}/alpha_exp_B.txt_C.txt_100.csv")


def zscores(B, alpha):
    """z-scores with the authors' variance and with one coin per link."""
    n = len(B)
    _, A = ridge_operator(C, X, alpha)
    rows = np.flatnonzero(C.flatten() == 1)
    p = link_probabilities(B).flatten()[rows]
    O, mean = A @ B.flatten()[rows], A @ p
    var_authors = (A * A) @ (p * (1 - p))
    i, j = np.divmod(rows, n)
    col = {r: c for c, r in enumerate(rows)}
    mirror = np.array([col[b * n + a] for a, b in zip(i, j)])
    keep = i <= j  # one column per link: (i, j) plus its mirror (j, i); self-contacts once
    W = A[:, keep] + np.where((i < j)[keep], A[:, mirror[keep]], 0)
    var_onecoin = (W * W) @ (p[keep] * (1 - p[keep]))
    with np.errstate(invalid="ignore", divide="ignore"):
        za = ((O - mean) / np.sqrt(var_authors)).reshape(18, 18)[IU]
        z1 = ((O - mean) / np.sqrt(var_onecoin)).reshape(18, 18)[IU]
    return za, z1


def corrections(z):
    """Rules passing z >= 2, false discovery rate 5% (Benjamini-Hochberg, one-sided) and Bonferroni."""
    ok = ~np.isnan(z)
    zz, m = z[ok], int(ok.sum())
    p = norm.sf(zz)
    order = np.argsort(p)
    passed = np.where(p[order] <= 0.05 * np.arange(1, m + 1) / m)[0]
    fdr = set(np.flatnonzero(ok)[order[: passed.max() + 1]]) if len(passed) else set()
    bonf = set(np.flatnonzero(ok)[zz >= norm.isf(0.05 / m)])
    return {"tests": m, "expected_by_chance": m * norm.sf(2), "z2": set(np.flatnonzero(ok)[zz >= 2]),
            "fdr": fdr, "bonferroni": bonf}


def main():
    os.makedirs(OUT, exist_ok=True)
    lines = ["connectome,alpha,variance,tests,expected_by_chance,z_ge_2,z_ge_2_same_gene,fdr5,bonferroni"]
    for name, (b_path, alpha) in RUNS.items():
        B = load(b_path, int)
        za, z1 = zscores(B, alpha)
        full = np.full((18, 18), np.nan)
        full[IU] = z1
        full.T[IU] = z1
        np.savetxt(f"{OUT}/zscores_onecoin_{name}_{alpha:.4f}.csv", full, delimiter=",")
        print(f"\n== {name} (alpha {alpha})")
        r = np.sqrt((za / z1)[~np.isnan(za)] ** 2)
        print(f"sd ratio one-coin / authors: same-gene {np.median(r[SAME[~np.isnan(za)]]):.3f}, "
              f"different-gene {np.median(r[~SAME[~np.isnan(za)]]):.3f} (medians)")
        for label, z in (("authors", za), ("one coin per link", z1)):
            c = corrections(z)
            lines.append(f"{name},{alpha},{label},{c['tests']},{c['expected_by_chance']:.2f},{len(c['z2'])},"
                         f"{int(SAME[list(c['z2'])].sum())},{len(c['fdr'])},{len(c['bonferroni'])}")
            print(f"{label:18s} z>=2: {len(c['z2'])} ({int(SAME[list(c['z2'])].sum())} same-gene), "
                  f"expected by chance {c['expected_by_chance']:.1f}, FDR 5%: {len(c['fdr'])}, "
                  f"Bonferroni: {len(c['bonferroni'])} {sorted(PAIRS[k] for k in c['bonferroni'])}")
        lost = [PAIRS[k] for k in np.where((np.nan_to_num(za) >= 2) & (np.nan_to_num(z1) < 2))[0]]
        print("lost with one coin per link:", lost)
    open(f"{OUT}/summary.csv", "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
