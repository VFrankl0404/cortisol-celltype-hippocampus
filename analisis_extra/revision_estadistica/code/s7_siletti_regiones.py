"""Statistics review, project 03 - Human Brain Cell Atlas: donor-level and depth-standardised checks beyond the hippocampus.
(a) FKBP5 in interneurons vs excitatory neurons within each donor x dissection (crude and depth-standardised RD);
(b) neuronal MR/GR ratio per donor x region, crude and depth-standardised (logistic regression of NR3C1 and NR3C2 detection
    on a cubic B-spline of log10 UMIs fitted within each donor x region, predictions averaged over one common reference
    distribution of neuronal UMIs = all neurons of the 13 dissections), hippocampus vs prefrontal cortex per donor;
(c) VIP and PV interneuron FKBP5 per donor x dissection; (d) ambient-RNA indicators per dissection (SNAP25 reads in
    oligodendrocytes, PLP1 reads in neurons) and FKBP5 >= 2 UMI threshold; (e) glial FKBP5 detection.
Output: outputs/s7_siletti.json, outputs/TableS_mrgr_depth_standardised.csv, outputs/TableS_interneuron_fkbp5_by_donor.csv"""
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

warnings.filterwarnings("ignore")
O = Path(__file__).resolve().parents[1] / "outputs"
d = pd.read_csv(O / "nucleos_siletti.csv.gz", usecols=["dissection", "donor", "sample", "supercluster", "label", "umis", "NR3C1", "NR3C2", "FKBP5", "SNAP25", "PLP1"])
REGION = {"hip_DG_CA4": "Hippocampus", "hip_CA1": "Hippocampus", "pfc_A46": "Prefrontal cortex", "pfc_A25": "Prefrontal cortex",
          "acc_A24": "Prefrontal cortex", "amy_BL": "Amygdala", "amy_CEN": "Amygdala", "amy_CMN": "Amygdala", "hth_PVN_MPN": "Hypothalamus",
          "hth_tuberal": "Hypothalamus", "pons_DTg_LC": "Brainstem", "pons_PB": "Brainstem", "pag_DR": "Brainstem"}
NO_NEUR = ("Oligodendro", "Astrocito", "Microglía", "OPC", "vascular", "Fibroblasto", "ependim", "Plexo", "Precursor")
INTER = {"MGE interneuron", "CGE interneuron", "LAMP5-LHX6 and Chandelier"}
EXC = {"Hippocampal CA1-3", "Hippocampal CA4", "Hippocampal dentate gyrus", "Upper-layer intratelencephalic", "Deep-layer intratelencephalic",
       "Deep-layer near-projecting", "Deep-layer corticothalamic and 6b", "Amygdala excitatory"}
d["neuron"] = ~d.label.astype(str).str.contains("|".join(NO_NEUR))
d["lu"] = np.log10(d.umis)
d["region"] = d.dissection.map(REGION)
LO, HI = round(float(d.lu.min()) - 0.01, 4), round(float(d.lu.max()) + 0.01, 4)
res = {}
# (a) interneurons vs excitatory, FKBP5
rows = []
for (dis, don), s in d[d.supercluster.isin(INTER | EXC)].groupby(["dissection", "donor"]):
    s = s.copy(); s["A"] = s.supercluster.isin(INTER).astype(int); s["y"] = (s.FKBP5 > 0).astype(int)
    if s.A.sum() < 30 or (1 - s.A).sum() < 30:
        continue
    kn = [round(float(k), 4) for k in np.quantile(s.lu, [0.25, 0.5, 0.75])]
    m = smf.glm(f"y ~ A + bs(lu, knots={kn}, degree=3, lower_bound={LO}, upper_bound={HI})", s, family=sm.families.Binomial()).fit()
    x1, x0 = s.copy(), s.copy(); x1["A"] = 1; x0["A"] = 0
    rows.append({"dissection": dis, "donor": don, "n_inter": int(s.A.sum()), "n_exc": int((1 - s.A).sum()),
                 "pct_inter": 100 * s.y[s.A == 1].mean(), "pct_exc": 100 * s.y[s.A == 0].mean(),
                 "median_umis_inter": float(s.umis[s.A == 1].median()), "median_umis_exc": float(s.umis[s.A == 0].median()),
                 "adj_RD": 100 * float(m.predict(x1).mean() - m.predict(x0).mean()), "adj_OR": float(np.exp(m.params["A"]))})
ta = pd.DataFrame(rows); ta.to_csv(O / "TableS_interneuron_fkbp5_by_donor.csv", index=False)
res["interneuron_vs_excitatory_FKBP5"] = {"units": len(ta), "units_negative_adjRD": int((ta.adj_RD < 0).sum()),
                                          "adjRD_range": [float(ta.adj_RD.min()), float(ta.adj_RD.max())],
                                          "per_donor_mean_adjRD": ta.groupby("donor").adj_RD.mean().to_dict()}
# (b) MR/GR depth standardised
neu = d[d.neuron & d.region.notna()].copy()
ref = neu.lu.sample(20000, random_state=1).to_frame()
kn = [round(float(k), 4) for k in np.quantile(neu.lu, [0.25, 0.5, 0.75])]
rows = []
for (reg, don), s in neu.groupby(["region", "donor"]):
    if len(s) < 50:
        continue
    out = {"region": reg, "donor": don, "n": len(s), "median_umis": float(s.umis.median()),
           "pct_GR": 100 * (s.NR3C1 > 0).mean(), "pct_MR": 100 * (s.NR3C2 > 0).mean()}
    out["MR_GR_crude"] = out["pct_MR"] / out["pct_GR"]
    for g, k in (("NR3C1", "GR"), ("NR3C2", "MR")):
        s2 = s.copy(); s2["y"] = (s2[g] > 0).astype(int)
        m = smf.glm(f"y ~ bs(lu, knots={kn}, degree=3, lower_bound={LO}, upper_bound={HI})", s2, family=sm.families.Binomial()).fit()
        out[f"pct_{k}_std"] = 100 * float(m.predict(ref).mean())
    out["MR_GR_std"] = out["pct_MR_std"] / out["pct_GR_std"]
    rows.append(out)
tb = pd.DataFrame(rows); tb.to_csv(O / "TableS_mrgr_depth_standardised.csv", index=False)
cmp = {}
for don, s in tb.groupby("donor"):
    s = s.set_index("region")
    cmp[don] = {f"hip_minus_{r}_{t}": float(s.loc["Hippocampus", f"MR_GR_{t}"] - s.loc[r, f"MR_GR_{t}"])
                for r in ("Prefrontal cortex", "Amygdala") for t in ("crude", "std") if "Hippocampus" in s.index and r in s.index}
res["mrgr_hip_vs_others_by_donor"] = cmp
res["reference_umis_median"] = float(10 ** ref.lu.median())
# (c) VIP / PV
vp = d[d.label.isin(["Interneurona VIP+", "Interneurona PV (PVALB+)"])]
res["vip_pv_fkbp5"] = [{"label": l, "dissection": di, "donor": do, "n": len(s), "pct_FKBP5": 100 * float((s.FKBP5 > 0).mean()), "median_umis": float(s.umis.median())}
                       for (l, di, do), s in vp.groupby(["label", "dissection", "donor"]) if len(s) >= 30]
# (d) ambient indicators
amb = []
for dis, s in d.groupby("dissection"):
    ol = s[s.supercluster == "Oligodendrocyte"]; ne = s[s.neuron]
    amb.append({"dissection": dis, "pct_oligo_SNAP25": 100 * float((ol.SNAP25 > 0).mean()) if len(ol) else None,
                "pct_neuron_PLP1": 100 * float((ne.PLP1 > 0).mean()), "median_umis_neuron": float(ne.umis.median())})
res["ambient"] = amb
hip = d[(d.dissection == "hip_DG_CA4")]
res["fkbp5_threshold2_DG_CA4"] = {l: {"ge1": 100 * float((s.FKBP5 >= 1).mean()), "ge2": 100 * float((s.FKBP5 >= 2).mean()), "n": len(s)}
                                  for l, s in hip.groupby("label") if len(s) >= 100}
# (e) glia
gl = d[d.supercluster.isin(["Microglia", "Astrocyte", "Oligodendrocyte", "Oligodendrocyte precursor"])]
res["glia_fkbp5"] = {k: {"pct_FKBP5": 100 * float((s.FKBP5 > 0).mean()), "pct_NR3C1": 100 * float((s.NR3C1 > 0).mean()), "n": len(s),
                         "median_umis": float(s.umis.median())} for k, s in gl.groupby("supercluster")}
res["glia_fkbp5_hippocampus"] = {k: {"pct_FKBP5": 100 * float((s.FKBP5 > 0).mean()), "n": len(s)}
                                 for k, s in gl[gl.dissection.isin(["hip_DG_CA4", "hip_CA1"])].groupby("supercluster")}
(O / "s7_siletti.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
print(json.dumps(res, indent=1, default=float)[:7000])
print(tb.round(3).to_string())
