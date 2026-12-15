"""Statistics review, project 03 - corrected cell-type labels (_corr) and re-computed tables.
Bug confirmed in web_build/procesar_siletti.py::tipos_celulares: after the supercluster/interneuron labelling, ANY neuronal
nucleus with >= 2 reads of CRH, CHAT, TH+SLC6A3, DBH or TPH2 is relabelled as a neuromodulatory neuron, regardless of its
supercluster. In the hippocampal dissections this moves 791 CA1-3, 26 CA4, 13 granule and ~130 interneuron nuclei to
"serotonergic (TPH2+)" and 701 CGE interneurons (plus others) to "CRH+ neurons".
Correction: identical rules, but the neuromodulatory relabelling is applied only to non-telencephalic superclusters
(Splatter, midbrain-derived inhibitory, rhombic lip, mammillary, thalamic, miscellaneous); telencephalic superclusters keep
their atlas/interneuron label. Outputs (suffix _corr):
  outputs/nucleos_siletti_corr.csv.gz (label replaced by corrected label; original kept as label_orig)
  outputs/Table1_corr.csv, outputs/Table2_corr.csv, outputs/cell_index_corr.json, outputs/Table3_corr_mrgr_cp10k.csv"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, _os.path.join(DATA_DIR, "web_build"))
import procesar_siletti as PS  # noqa: E402  (constants only)

O = Path(__file__).resolve().parents[1] / "outputs"
d = pd.read_csv(O / "nucleos_siletti.csv.gz")
TELEN = {"Hippocampal CA1-3", "Hippocampal CA4", "Hippocampal dentate gyrus", "Upper-layer intratelencephalic", "Deep-layer intratelencephalic",
         "Deep-layer near-projecting", "Deep-layer corticothalamic and 6b", "Amygdala excitatory", "MGE interneuron", "CGE interneuron",
         "LAMP5-LHX6 and Chandelier", "Medium spiny neuron", "Eccentric medium spiny neuron"}
sup = d.supercluster.astype(str).values
lab = np.array([PS.SUPER_ES.get(s, s) for s in sup], dtype=object)
c = {g: d[g].values for g in ["PVALB", "SST", "VIP", "LAMP5", "TAC1", "PENK", "CRH", "CHAT", "TH", "SLC6A3", "DBH", "TPH2"]}
mge = sup == "MGE interneuron"
lab[mge & (c["PVALB"] > 0) & (c["PVALB"] >= c["SST"])] = "Interneurona PV (PVALB+)"
lab[mge & (c["SST"] > 0) & (c["SST"] > c["PVALB"])] = "Interneurona SST+"
cge = sup == "CGE interneuron"
lab[cge & (c["VIP"] > 0)] = "Interneurona VIP+"
lab[cge & (c["VIP"] == 0) & (c["LAMP5"] > 0)] = "Interneurona LAMP5+"
msn = np.isin(sup, ["Medium spiny neuron", "Eccentric medium spiny neuron"])
lab[msn & (c["TAC1"] > c["PENK"])] = "MSN D1 (TAC1+)"
lab[msn & (c["PENK"] > c["TAC1"])] = "MSN D2 (PENK+)"
nm = np.isin(sup, list(PS.NEURONALES)) & ~np.isin(sup, list(TELEN))
lab[nm & (c["CRH"] >= 2)] = "Neurona CRH+"
lab[nm & (c["CHAT"] >= 2)] = "Neurona colinérgica (CHAT+)"
lab[nm & (c["TH"] >= 2) & (c["SLC6A3"] >= 1)] = "Neurona dopaminérgica (TH+ DAT+)"
lab[nm & (c["DBH"] >= 2)] = "Neurona noradrenérgica (DBH+)"
lab[nm & (c["TPH2"] >= 2)] = "Neurona serotoninérgica (TPH2+)"
d["label_orig"] = d.label; d["label"] = lab
d.to_csv(O / "nucleos_siletti_corr.csv.gz", index=False, compression="gzip")
H = d.dissection.isin(["hip_DG_CA4", "hip_CA1"])
moved = pd.crosstab(d.label_orig[H], d.label[H])
res = {"hippocampal_relabelled": {f"{a} -> {b}": int(moved.loc[a, b]) for a in moved.index for b in moved.columns if a != b and moved.loc[a, b] > 0}}


def wilson(k, n, z=1.96):
    p = k / n; dd = 1 + z * z / n; cc = (p + z * z / (2 * n)) / dd; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / dd
    return 100 * (cc - h), 100 * (cc + h)


EN = {"Granular del giro dentado": "Dentate granule cells", "Piramidal CA1-3": "CA1-3 pyramidal neurons", "Neurona de CA4 (hilio)": "CA4/hilar neurons",
      "Interneurona SST+": "SST interneurons", "Interneurona PV (PVALB+)": "PV interneurons", "Interneurona MGE": "MGE interneurons",
      "Interneurona VIP+": "VIP interneurons", "Interneurona CGE": "CGE interneurons", "Interneurona LAMP5+": "LAMP5 interneurons",
      "Interneurona LAMP5-LHX6 / candelabro": "LAMP5-LHX6 / chandelier interneurons"}
G = ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "CRHR1"]
rows = []
for l, en in EN.items():
    s = d[H & (d.label == l)]
    r = {"cell_type": en, "nuclei": len(s), "nuclei_original_labels": int((H & (d.label_orig == l)).sum()),
         "donors": "; ".join(f"{k}: {v}" for k, v in s.donor.value_counts().items())}
    for g in G:
        k = int((s[g] > 0).sum()); lo, hi = wilson(k, len(s))
        r[g] = f"{100 * k / len(s):.1f} ({lo:.1f}-{hi:.1f})"
    rows.append(r)
pd.DataFrame(rows).to_csv(O / "Table1_corr.csv", index=False)
# Table 2: pooled, pooled matching (published algorithm, seed 5), within donor (DG-CA4), within-donor matching (200 draws)
rng = np.random.default_rng(5)


def emparejar(u1, u2):
    l1, l2 = np.log10(u1), np.log10(u2)
    b = np.quantile(np.concatenate([l1, l2]), np.linspace(0, 1, 21))
    b1, b2 = np.clip(np.digitize(l1, b[1:-1]), 0, 19), np.clip(np.digitize(l2, b[1:-1]), 0, 19)
    i1, i2 = [], []
    for k in range(20):
        a, cc = np.where(b1 == k)[0], np.where(b2 == k)[0]; m = min(len(a), len(cc))
        if m:
            i1 += list(rng.choice(a, m, replace=False)); i2 += list(rng.choice(cc, m, replace=False))
    return np.array(i1, int), np.array(i2, int)


t2 = []
h = d[H]
for a in ("Granular del giro dentado", "Neurona de CA4 (hilio)"):
    A, B = h[h.label == a], h[h.label == "Piramidal CA1-3"]
    ia, ib = emparejar(A.umis.values, B.umis.values)
    for g in ("NR3C1", "FKBP5", "CRHR1"):
        r = {"contrast": f"{EN[a]} vs CA1-3", "gene": g, "pooled_a": 100 * (A[g] > 0).mean(), "pooled_ref": 100 * (B[g] > 0).mean(),
             "pooled_matched_a": 100 * (A[g].values[ia] > 0).mean(), "pooled_matched_ref": 100 * (B[g].values[ib] > 0).mean(), "n_pooled_matched": len(ia),
             "share_ref_matched_from_H18_CA1": float((B.dissection.values[ib] == "hip_CA1").mean())}
        for don in ("H19.30.001", "H19.30.002"):
            Ad, Bd = A[(A.donor == don) & (A.dissection == "hip_DG_CA4")], B[(B.donor == don) & (B.dissection == "hip_DG_CA4")]
            r[f"{don}_n_a"], r[f"{don}_n_ref"] = len(Ad), len(Bd)
            r[f"{don}_a"], r[f"{don}_ref"] = 100 * (Ad[g] > 0).mean(), 100 * (Bd[g] > 0).mean()
            v = []
            for _ in range(200):
                ja, jb = emparejar(Ad.umis.values, Bd.umis.values)
                v.append((100 * (Ad[g].values[ja] > 0).mean(), 100 * (Bd[g].values[jb] > 0).mean(), len(ja)))
            v = np.array(v)
            r[f"{don}_matched_a"], r[f"{don}_matched_ref"], r[f"{don}_n_matched"] = v[:, 0].mean(), v[:, 1].mean(), v[:, 2].mean()
        t2.append(r)
pd.DataFrame(t2).to_csv(O / "Table2_corr.csv", index=False)
# cellular index (PC1 of 5 GR-pathway genes across dissection x type groups with >= 30 nuclei)
VIA = ["NR3C1", "FKBP5", "SGK1", "TSC22D3", "HSD11B1"]
grp = d.groupby(["dissection", "label"])
P = grp[VIA].agg(lambda x: 100 * (x > 0).mean())[grp.size() >= 30]
X = P.values; Z = (X - X.mean(0)) / X.std(0)
u, s, vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
if np.corrcoef(u[:, 0], Z[:, 0])[0, 1] < 0:
    vt = -vt
res["cell_index_corr"] = {"n_groups": int(len(P)), "var_pc1": float(s[0] ** 2 / (s ** 2).sum()), "loadings": dict(zip(VIA, map(float, vt[0])))}
P0 = d.groupby(["dissection", "label_orig"]).size()
res["n_groups_original_labels_check"] = int((P0 >= 30).sum())
# MR/GR: detection ratio and pseudobulk CP10k ratio (sum of counts / sum of UMIs x 1e4), neurons, per donor x region
REGION = {"hip_DG_CA4": "Hippocampus", "hip_CA1": "Hippocampus", "pfc_A46": "Prefrontal cortex", "pfc_A25": "Prefrontal cortex", "acc_A24": "Prefrontal cortex",
          "amy_BL": "Amygdala", "amy_CEN": "Amygdala", "amy_CMN": "Amygdala", "hth_PVN_MPN": "Hypothalamus", "hth_tuberal": "Hypothalamus",
          "pons_DTg_LC": "Brainstem", "pons_PB": "Brainstem", "pag_DR": "Brainstem"}
NO_NEUR = ("Oligodendro", "Astrocito", "Microglía", "OPC", "vascular", "Fibroblasto", "ependim", "Plexo", "Precursor")
d["region"] = d.dissection.map(REGION)
ne = d[d.region.notna() & ~d.label.astype(str).str.contains("|".join(NO_NEUR))]
t3 = []
for (reg, don), s in ne.groupby(["region", "donor"]):
    if len(s) < 50:
        continue
    t3.append({"region": reg, "donor": don, "n": len(s), "median_umis": float(s.umis.median()),
               "pct_GR": 100 * (s.NR3C1 > 0).mean(), "pct_MR": 100 * (s.NR3C2 > 0).mean(),
               "MR_GR_detection": (s.NR3C2 > 0).mean() / (s.NR3C1 > 0).mean(),
               "GR_cp10k": 1e4 * s.NR3C1.sum() / s.umis.sum(), "MR_cp10k": 1e4 * s.NR3C2.sum() / s.umis.sum(),
               "MR_GR_cp10k": s.NR3C2.sum() / s.NR3C1.sum(),
               "MR_GR_mean_of_nucleus_cp10k": float((1e4 * s.NR3C2 / s.umis).mean() / (1e4 * s.NR3C1 / s.umis).mean())})
t3 = pd.DataFrame(t3); t3.to_csv(O / "Table3_corr_mrgr_cp10k.csv", index=False)
cmp = {}
for don, s in t3.groupby("donor"):
    s = s.set_index("region")
    cmp[don] = {f"hip_gt_{r}_{m}": bool(s.loc["Hippocampus", m] > s.loc[r, m]) for r in ("Prefrontal cortex", "Amygdala") for m in ("MR_GR_detection", "MR_GR_cp10k")}
res["mrgr_hip_comparisons"] = cmp
(O / "s10_corr.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
print(json.dumps(res, indent=1, ensure_ascii=False, default=float))
print(pd.DataFrame(rows).to_string()); print(pd.DataFrame(t2).round(1).T.to_string()); print(t3.round(3).to_string())
