"""Project 03, figures v2: intervals that were not stored. (1) Atlas interneuron-vs-excitatory FKBP5 odds ratios per donor x hippocampal
dissection with Wald 95% CI (same model as s7_siletti_regiones.py: logistic GLM on group + cubic B-spline of log10 UMIs, knots at the
quartiles; the OR is checked against TableS_interneuron_fkbp5_by_donor.csv). (2) Post-mortem (Franjic) CA3 vs CA1 per-donor FKBP5 odds
ratios with Wald CI (same Firth/B-spline machinery as r2/r4 of the 21-Nov review; the point estimates are checked against r4_extra_synthesis.csv).
Inputs are read only; outputs go to ../salidas/."""
import os as _os  # repository configuration (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
import json, warnings
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm, statsmodels.formula.api as smf
warnings.filterwarnings("ignore")
H = Path(__file__).resolve().parent.parent
O = H / "salidas"
ATL = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/03/estadistica/outputs"))
RV = Path(_os.path.join(DATA_DIR, "revision_franjic_2026-11-21/03/revision_estadistica"))
# ---- (1) atlas interneurons
INTER = {"MGE interneuron", "CGE interneuron", "LAMP5-LHX6 and Chandelier"}
EXC = {"Hippocampal CA1-3", "Hippocampal CA4", "Hippocampal dentate gyrus", "Upper-layer intratelencephalic", "Deep-layer intratelencephalic",
       "Deep-layer near-projecting", "Deep-layer corticothalamic and 6b", "Amygdala excitatory"}
chunks = [c[c.dissection.str.startswith("hip")] for c in pd.read_csv(ATL / "nucleos_siletti.csv.gz", usecols=["dissection", "donor", "supercluster", "umis", "FKBP5"], chunksize=400000)]
d = pd.concat(chunks); del chunks
# bounds as in s7: computed on all nuclei of the file; reproduce from the stored table if possible
lu_all = np.log10(pd.read_csv(ATL / "nucleos_siletti.csv.gz", usecols=["umis"]).umis)
LO, HI = round(float(lu_all.min()) - 0.01, 4), round(float(lu_all.max()) + 0.01, 4); del lu_all
d["lu"] = np.log10(d.umis)
stored = pd.read_csv(ATL / "TableS_interneuron_fkbp5_by_donor.csv"); stored = stored[stored.dissection.str.startswith("hip")]
rows = []
for (dis, don), s in d[d.supercluster.isin(INTER | EXC)].groupby(["dissection", "donor"]):
    s = s.copy(); s["A"] = s.supercluster.isin(INTER).astype(int); s["y"] = (s.FKBP5 > 0).astype(int)
    if s.A.sum() < 30 or (1 - s.A).sum() < 30:
        continue
    kn = [round(float(k), 4) for k in np.quantile(s.lu, [0.25, 0.5, 0.75])]
    m = smf.glm(f"y ~ A + bs(lu, knots={kn}, degree=3, lower_bound={LO}, upper_bound={HI})", s, family=sm.families.Binomial()).fit()
    ci = m.conf_int().loc["A"].values
    rows.append({"dissection": dis, "donor": don, "adj_OR": float(np.exp(m.params["A"])), "adj_OR_lo": float(np.exp(ci[0])), "adj_OR_hi": float(np.exp(ci[1]))})
ai = pd.DataFrame(rows).merge(stored[["dissection", "donor", "adj_OR"]], on=["dissection", "donor"], suffixes=("", "_stored"))
ai["max_abs_diff_vs_stored"] = (ai.adj_OR - ai.adj_OR_stored).abs()
ai.to_csv(O / "h1_atlas_interneuron_FKBP5_CI.csv", index=False); print(ai.round(3).to_string())
# ---- (2) Franjic CA3 vs CA1 per donor
src = (RV / "r2_contrastes_independientes.py").read_text(encoding="utf-8").split("# contrast definitions")[0]
ns = {"__file__": str(RV / "r2_contrastes_independientes.py")}
exec(src, ns)
dd, fit, dl_hk = ns["d"], ns["fit"], ns["dl_hk"]
out = []
for g in ("FKBP5",):
    for don, s in dd.groupby("donor"):
        ma, mb = s["CA3"].values, s["CA1"].values
        if ma.sum() < 20 or mb.sum() < 20:
            continue
        ss = s[ma | mb]; a = ss["CA3"].values; y = (ss[g] > 0).values.astype(float)
        b, se, rd = fit(ss, a, y, None, "bs", "firth")
        out.append({"gene": g, "donor": don, "n_a": int(a.sum()), "n_b": int((~a).sum()), "OR": float(np.exp(b)), "lo": float(np.exp(b - 1.96 * se)), "hi": float(np.exp(b + 1.96 * se))})
ca = pd.DataFrame(out); r = dl_hk(np.log(ca.OR), (np.log(ca.hi) - np.log(ca.lo)) / 3.92)
ca.to_csv(O / "h1_franjic_CA3_vs_CA1_FKBP5_by_donor.csv", index=False); print(ca.round(3).to_string(), r)
