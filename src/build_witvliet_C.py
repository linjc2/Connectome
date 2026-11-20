"""Build a Witvliet-adjusted contact matrix C for each Witvliet et al. 2021 adult, and the matching B.

The authors' C records which of the 185 neurons touch, measured in the White et al. animals. Witvliet's worms are
different individuals, so some neurons touch in them but not in C: 17 and 21 of their gap junctions fell between
neurons that "don't touch" and had to be dropped. Two neurons that share a synapse of any kind must touch, so:

  1. Start from the authors' C.
  2. Add every pair (and every neuron with a self-synapse) joined by a chemical or electrical synapse in that adult.
  3. Remove the 5 neurons missing from Witvliet's reconstruction (SABD, VB01, VB02, VC01, VD01): their contacts are
     unknown, and leaving them in would count them as "touching with no gap junction".
  4. B = that adult's gap junctions, binarized and symmetrized, now with none dropped.

Contacts can only be added, not removed: a pair that touched in the White animals but not in Witvliet's stays in C.

Usage (from the repository root): python src/build_witvliet_C.py
Writes data/processed/C_witvliet_adult{1,2}.csv and data/processed/B_witvliet_adult{1,2}_ownC.csv.
"""
import numpy as np
import pandas as pd

names = open("data/reference_authors/NeurNamesContact.csv").read().split()
idx = {n: i for i, n in enumerate(names)}
C = np.loadtxt("data/reference_authors/ContactSubgraphMatrix.csv", delimiter=",", dtype=int)


def pairs(df, kind):
    M = np.zeros_like(C)
    for s, t in df.loc[df["type"] == kind, ["pre", "post"]].astype(str).itertuples(index=False):
        if s in idx and t in idx:
            M[idx[s], idx[t]] = M[idx[t], idx[s]] = 1
    return M


def upper(M):
    """Number of pairs, counting each neuron's self-contact once."""
    return int(np.triu(M).sum())


for k in (1, 2):
    df = pd.read_excel(f"data/raw/connectome/witvliet2021_adult{k}.xlsx")
    present = set(df["pre"].astype(str)) | set(df["post"].astype(str))
    missing = [n for n in names if n not in present]
    chem, elec = pairs(df, "chemical"), pairs(df, "electrical")
    syn = np.maximum(chem, elec)

    Cw = np.maximum(C, syn)  # step 2
    added = Cw - C
    keep = np.array([n in present for n in names], int)
    Cw = Cw * np.outer(keep, keep)  # step 3
    B = elec * Cw  # step 4

    np.savetxt(f"data/processed/C_witvliet_adult{k}.csv", Cw, fmt="%d", delimiter=",")
    np.savetxt(f"data/processed/B_witvliet_adult{k}_ownC.csv", B, fmt="%d", delimiter=",")
    print(f"adult {k}: authors' C {upper(C)} contacts; added {upper(added)} "
          f"({upper(added * elec)} with a gap junction, {upper(added * chem * (1 - elec))} chemical only); "
          f"removed {upper(C * (1 - np.outer(keep, keep)))} contacts of missing neurons {missing}; "
          f"Witvliet C {upper(Cw)} contacts")
    print(f"         gap junctions kept {upper(B)} of {upper(elec)} (with the authors' C: {upper(elec * C)})")
