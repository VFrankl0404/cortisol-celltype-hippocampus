"""FINAL 15-dic, project 03 - pseudobulk FKBP5 and NR3C1 (counts per million UMIs, CPM) per cell type and donor.
Answers the audit request: detection (>= 1 read) depends on depth; pseudobulk CPM (sum of gene counts / sum of UMIs x 1e6 in
each donor x cell type) is a depth-independent expression measure. Inputs are the nucleus-level tables extracted earlier
(read-only): atlas (Siletti 2023, corrected labels), post-mortem replication (Franjic 2022) and surgical replication (Ayhan 2021).
Cell classes follow the original scripts (s10/s4 atlas labels; f2_replicacion_franjic.py; s6_ayhan_donantes.py).
Donor-level summary: log2 CPM ratio per donor; number of donors with the same sign; exact two-sided sign test; paired t on
log2 ratios (descriptive with few donors). Outputs: salidas/e1_pseudobulk_*.csv, salidas/e1_pseudobulk.json"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

OUT = Path(__file__).resolve().parent / "salidas"; OUT.mkdir(exist_ok=True)
A = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/03/estadistica/outputs"))
F = Path(_os.path.join(DATA_DIR, "revision_franjic_2026-11-21/03/outputs"))
G = ["FKBP5", "NR3C1"]


def pb(df, by):
    g = df.groupby(by)
    t = g[["umis"] + G].sum().astype("float64")
    t["n_nuclei"] = g.size()
    for x in G:
        t[f"{x}_CPM"] = t[x] / t["umis"] * 1e6
    return t.reset_index()


def contrast(t, dcol, a, b, name, ds, min_n=20):
    rows = []
    for don, s in t.groupby(dcol):
        sa, sb = s[s.cls == a], s[s.cls == b]
        if len(sa) == 0 or len(sb) == 0 or sa.n_nuclei.iloc[0] < min_n or sb.n_nuclei.iloc[0] < min_n:
            continue
        r = {"dataset": ds, "contrast": name, "donor": don, "n_a": int(sa.n_nuclei.iloc[0]), "n_b": int(sb.n_nuclei.iloc[0])}
        for x in G:
            ca, cb = float(sa[f"{x}_CPM"].iloc[0]), float(sb[f"{x}_CPM"].iloc[0])
            r[f"{x}_CPM_a"], r[f"{x}_CPM_b"], r[f"{x}_log2ratio"] = ca, cb, float(np.log2(ca / cb)) if ca > 0 and cb > 0 else np.nan
        rows.append(r)
    return rows


def summary(rows):
    df = pd.DataFrame(rows); out = []
    for (ds, c), s in df.groupby(["dataset", "contrast"], sort=False):
        r = {"dataset": ds, "contrast": c, "n_donors": len(s)}
        for x in G:
            v = s[f"{x}_log2ratio"].dropna().values
            k = int((v > 0).sum())
            r[f"{x}_mean_ratio"] = float(2 ** v.mean()) if len(v) else np.nan
            r[f"{x}_min_ratio"], r[f"{x}_max_ratio"] = (float(2 ** v.min()), float(2 ** v.max())) if len(v) else (np.nan, np.nan)
            r[f"{x}_donors_ratio_gt1"] = k
            r[f"{x}_sign_test_p"] = float(stats.binomtest(k, len(v), 0.5).pvalue) if len(v) else np.nan
            r[f"{x}_paired_t_p"] = float(stats.ttest_1samp(v, 0).pvalue) if len(v) > 2 else np.nan
        out.append(r)
    return pd.DataFrame(out)


rows = []
# ---- atlas: hippocampal dissections, corrected labels
d = pd.read_csv(A / "nucleos_siletti_corr.csv.gz", usecols=["dissection", "donor", "label", "umis"] + G, encoding="latin1",
                dtype={"umis": "float32", "FKBP5": "int32", "NR3C1": "int32"})
d = d[d.dissection.str.startswith("hip")].copy()
lab = d.label.astype(str)
cls = np.full(len(d), "Other", dtype=object)
cls[lab.str.contains("Granular del giro").values] = "granule"
cls[lab.str.contains("Piramidal CA1-3").values] = "CA1-3"
cls[lab.str.contains(r"Neurona de CA4").values] = "CA4 (CA3-like)"
cls[lab.str.startswith("Interneurona").values] = "interneurons"
d["cls"] = cls
d["key"] = d.donor + "|" + d.dissection
ex = d[d.cls.isin(["granule", "CA1-3", "CA4 (CA3-like)"])].copy(); ex["cls"] = "excitatory"
ta = pb(pd.concat([d, ex]), ["key", "cls"])
ta.to_csv(OUT / "e1_pseudobulk_atlas_by_donor_type.csv", index=False)
for a, b, n in [("granule", "CA1-3", "granule vs CA1-3"), ("CA4 (CA3-like)", "CA1-3", "CA4 (CA3-like) vs CA1-3"),
                ("interneurons", "excitatory", "interneurons vs excitatory")]:
    rows += contrast(ta, "key", a, b, n, "Atlas (Siletti)")
# ---- post-mortem replication (Franjic): hippocampal regions
f = pd.read_csv(F / "nucleos_franjic.csv.gz", usecols=["donor", "region", "cluster", "umis"] + G,
                dtype={"umis": "float32", "FKBP5": "int32", "NR3C1": "int32"})
f = f[f.region.isin(["DG", "CA24", "CA1", "SUB"])].copy()
cl = f.cluster.astype(str)
cls = np.full(len(f), "Other", dtype=object)
for pre, nm in [("DG GC", "granule"), ("DG MC", "mossy"), ("CA1", "CA1"), ("CA2", "CA2"), ("CA3", "CA3"), ("SUB", "subiculum")]:
    cls[cl.str.startswith(pre).values] = nm
cls[cl.str.startswith("InN").values] = "interneurons"
f["cls"] = cls
c13 = f[f.cls.isin(["CA1", "CA2", "CA3"])].copy(); c13["cls"] = "CA1-3"
exf = f[f.cls.isin(["granule", "mossy", "CA1", "CA2", "CA3", "subiculum"])].copy(); exf["cls"] = "excitatory"
tf = pb(pd.concat([f, c13, exf]), ["donor", "cls"])
tf.to_csv(OUT / "e1_pseudobulk_franjic_by_donor_type.csv", index=False)
for a, b, n in [("granule", "CA1-3", "granule vs CA1-3"), ("CA3", "CA1", "CA3 vs CA1"), ("mossy", "CA1-3", "mossy vs CA1-3"),
                ("interneurons", "excitatory", "interneurons vs excitatory")]:
    rows += contrast(tf, "donor", a, b, n, "Post-mortem replication (Franjic)")
# ---- surgical replication (Ayhan): marker-defined classes as in s6
y = pd.read_csv(A / "nucleos_ayhan.csv.gz")
y["donor"] = y.donor.astype(str).str[1:]  # A56/P56 = anterior/posterior samples of subject 56 -> pooled per subject (5 subjects)
p = {g: y[g].values > 0 for g in ["GAD1", "GAD2", "SLC17A7", "SLC17A6", "PROX1"]}
cls = np.full(len(y), "Other", dtype=object)
cls[p["GAD1"] | p["GAD2"]] = "interneurons"
exm = (p["SLC17A7"] | p["SLC17A6"]) & ~(p["GAD1"] | p["GAD2"])
cls[exm & p["PROX1"]] = "granule"; cls[exm & ~p["PROX1"]] = "CA/hilar"
y["cls"] = cls
exy = y[y.cls.isin(["granule", "CA/hilar"])].copy(); exy["cls"] = "excitatory"
ty = pb(pd.concat([y, exy]), ["donor", "cls"])
ty.to_csv(OUT / "e1_pseudobulk_ayhan_by_donor_type.csv", index=False)
for a, b, n in [("granule", "CA/hilar", "granule vs CA/hilar"), ("interneurons", "excitatory", "interneurons vs excitatory")]:
    rows += contrast(ty, "donor", a, b, n, "Surgical replication (Ayhan)")
R = pd.DataFrame(rows); R.to_csv(OUT / "e1_pseudobulk_contrasts_by_donor.csv", index=False)
S = summary(rows); S.to_csv(OUT / "e1_pseudobulk_summary.csv", index=False)
(OUT / "e1_pseudobulk.json").write_text(json.dumps({"summary": S.to_dict(orient="records")}, indent=1, default=float), encoding="utf-8")
pd.set_option("display.width", 250)
print(R.round(3).to_string()); print(S.round(3).to_string())
