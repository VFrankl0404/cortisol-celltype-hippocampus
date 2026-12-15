"""Statistics review, project 03 - depth matching WITHIN donor and dissection (common-support check for s4).
The published matching (revision_donantes.py) pooled the DG-CA4 (donors H19.30.001/002) and CA1 (donor H18.30.002) dissections,
so matched CA1-3 nuclei could come from another donor and dissection. Here the same algorithm (20 log-UMI quantile bins, equal
numbers drawn per bin) is applied inside each donor of the DG-CA4 dissection, averaged over 200 random draws.
Output: outputs/s4b_matched_within_donor.csv"""
from pathlib import Path

import numpy as np
import pandas as pd

O = Path(__file__).resolve().parents[1] / "outputs"
TY = {"Granular del giro dentado": "granule", "Piramidal CA1-3": "CA13", "Neurona de CA4 (hilio)": "CA4"}
G = ["NR3C1", "FKBP5", "NR3C2", "CRHR1", "SGK1", "TSC22D3"]
d = pd.read_csv(O / "nucleos_siletti.csv.gz", usecols=["dissection", "donor", "label", "umis"] + G)
d = d[(d.dissection == "hip_DG_CA4") & d.label.isin(TY)].copy(); d["type"] = d.label.map(TY)
rng = np.random.default_rng(5)


def emparejar(u1, u2):
    l1, l2 = np.log10(u1), np.log10(u2)
    b = np.quantile(np.concatenate([l1, l2]), np.linspace(0, 1, 21))
    b1, b2 = np.clip(np.digitize(l1, b[1:-1]), 0, 19), np.clip(np.digitize(l2, b[1:-1]), 0, 19)
    i1, i2 = [], []
    for k in range(20):
        a, c = np.where(b1 == k)[0], np.where(b2 == k)[0]; m = min(len(a), len(c))
        if m:
            i1 += list(rng.choice(a, m, replace=False)); i2 += list(rng.choice(c, m, replace=False))
    return np.array(i1, int), np.array(i2, int)


rows = []
for don, s in d.groupby("donor"):
    for a in ("granule", "CA4"):
        A, B = s[s.type == a], s[s.type == "CA13"]
        res = {g: [] for g in G}; nm = []
        for _ in range(200):
            ia, ib = emparejar(A.umis.values, B.umis.values); nm.append(len(ia))
            for g in G:
                res[g].append((100 * (A[g].values[ia] > 0).mean(), 100 * (B[g].values[ib] > 0).mean()))
        for g in G:
            v = np.array(res[g])
            rows.append({"donor": don, "contrast": f"{a} vs CA1-3", "gene": g, "n_matched_per_group_mean": float(np.mean(nm)),
                         "n_a_total": len(A), "n_ref_total": len(B), "pct_a_matched": v[:, 0].mean(), "pct_ref_matched": v[:, 1].mean(),
                         "RD_matched": (v[:, 0] - v[:, 1]).mean(), "RD_2.5pct_draws": np.percentile(v[:, 0] - v[:, 1], 2.5),
                         "RD_97.5pct_draws": np.percentile(v[:, 0] - v[:, 1], 97.5)})
t = pd.DataFrame(rows); t.to_csv(O / "s4b_matched_within_donor.csv", index=False)
print(t.round(1).to_string())
