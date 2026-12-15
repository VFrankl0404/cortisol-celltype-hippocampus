"""Statistics review, project 03 - donor-aware, depth-adjusted replication in Ayhan et al. 2021 (GSE160189).
Per-nucleus table from s2 (outputs/nucleos_ayhan.csv.gz). Classes follow replicacion_ayhan.py exactly. For each donor
(barcode prefix without the A/P letter: anterior and posterior samples of the same subject are pooled, with position as a covariate) with >= 20 nuclei in both groups: crude and depth-standardised risk differences (logistic regression on a
cubic B-spline of log10 total UMIs, g-computation) for granule vs CA/hilar excitatory neurons (NR3C1, NR3C2, FKBP5) and for
interneurons vs all excitatory neurons (FKBP5). Donor-level synthesis: number of donors with the same sign, exact sign test,
one-sample t-test on donor RDs and random-effects (DerSimonian-Laird + Hartung-Knapp) pooled log-OR.
Also: FKBP5/NR3C1 detection per class pooled and per donor; ambient indicators (SNAP25 in oligodendrocytes).
Output: outputs/s6_ayhan.json, outputs/TableS_ayhan_donor_level.csv"""
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

warnings.filterwarnings("ignore")
O = Path(__file__).resolve().parents[1] / "outputs"
d = pd.read_csv(O / "nucleos_ayhan.csv.gz")
p = {g: d[g].values > 0 for g in d.columns if g not in ("cell", "donor", "umis", "ngenes")}
neur = p["GAD1"] | p["GAD2"] | p["SLC17A7"] | p["SLC17A6"]
c = np.full(len(d), "Other", dtype=object)
c[(p["MBP"] | p["MOBP"]) & ~neur] = "Oligodendrocytes"
c[(p["AQP4"] | p["GFAP"]) & ~neur] = "Astrocytes"
c[(p["P2RY12"] | p["CSF1R"]) & ~neur] = "Microglia"
c[p["PDGFRA"] & p["VCAN"] & ~neur] = "OPC"
c[p["GAD1"] | p["GAD2"]] = "Interneurons"
exc = (p["SLC17A7"] | p["SLC17A6"]) & ~(p["GAD1"] | p["GAD2"])
c[exc & p["PROX1"]] = "Dentate granule cells"
c[exc & ~p["PROX1"]] = "CA/hilar excitatory neurons"
d["cls"] = c
d["lu"] = np.log10(d.umis.clip(lower=1))
d["sample"] = d.donor
d["pos"] = d.donor.str[0]  # A = anterior, P = posterior hippocampus
d["donor"] = d.donor.str[1:]  # subject id: A56/P56 are the same individual
res = {"n_nuclei": len(d), "n_donors": int(d.donor.nunique()), "donors": d.donor.value_counts().to_dict(), "samples": d["sample"].value_counts().to_dict(),
       "median_umis_by_class": d.groupby("cls").umis.median().to_dict()}
# check reproduction of published pooled numbers
res["pooled_pct"] = {k: {g: float(100 * (s[g] > 0).mean()) for g in ("NR3C1", "NR3C2", "FKBP5", "SGK1")} | {"n": len(s)} for k, s in d.groupby("cls")}
res["per_donor_class_counts"] = d.groupby(["donor", "cls"]).size().unstack(fill_value=0).to_dict(orient="index")
KN = [round(float(k), 4) for k in np.quantile(d.lu, [0.25, 0.5, 0.75])]
SPL = f"bs(lu, knots={KN}, degree=3, lower_bound={round(float(d.lu.min()) - 0.01, 4)}, upper_bound={round(float(d.lu.max()) + 0.01, 4)})"


def model(s, a_mask):
    s = s.copy(); s["A"] = a_mask.astype(int)
    m = smf.glm(f"y ~ A + {SPL}" + (" + C(pos)" if s.pos.nunique() > 1 else ""), s, family=sm.families.Binomial()).fit()
    x1, x0 = s.copy(), s.copy(); x1["A"] = 1; x0["A"] = 0
    return float(m.params["A"]), float(m.bse["A"]), float(m.predict(x1).mean() - m.predict(x0).mean())


def synth(lor, lse, rds):
    lor, lse, rds = map(np.array, (lor, lse, rds)); k = len(lor)
    w = 1 / lse ** 2; fe = (w * lor).sum() / w.sum(); Q = float((w * (lor - fe) ** 2).sum())
    tau2 = max(0.0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())); wr = 1 / (lse ** 2 + tau2); re = (wr * lor).sum() / wr.sum()
    hk = np.sqrt((wr * (lor - re) ** 2).sum() / ((k - 1) * wr.sum())); tc = stats.t.ppf(0.975, k - 1)
    npos = int((rds > 0).sum())
    return {"k_donors": k, "n_positive_RD": npos, "sign_test_p": float(stats.binomtest(npos, k).pvalue),
            "mean_RD": float(rds.mean()), "t_test_p": float(stats.ttest_1samp(rds, 0).pvalue),
            "RD_CI": [float(rds.mean() - tc * rds.std(ddof=1) / np.sqrt(k)), float(rds.mean() + tc * rds.std(ddof=1) / np.sqrt(k))],
            "RE_HK_OR": float(np.exp(re)), "RE_HK_CI": [float(np.exp(re - tc * hk)), float(np.exp(re + tc * hk))],
            "RE_HK_p": float(2 * stats.t.sf(abs(re / hk), k - 1)), "tau": float(np.sqrt(tau2)),
            "I2": float(max(0, (Q - (k - 1)) / Q)) if Q > 0 else 0.0,
            "PI_OR": [float(np.exp(re - stats.t.ppf(0.975, k - 2) * np.sqrt(tau2 + hk ** 2))), float(np.exp(re + stats.t.ppf(0.975, k - 2) * np.sqrt(tau2 + hk ** 2)))] if k > 2 else None}


rows, contr = [], {}
for name, A, B, genes in [("granule vs CA/hilar", ["Dentate granule cells"], ["CA/hilar excitatory neurons"], ["NR3C1", "NR3C2", "FKBP5"]),
                          ("interneurons vs excitatory", ["Interneurons"], ["Dentate granule cells", "CA/hilar excitatory neurons"], ["FKBP5", "NR3C1"])]:
    for g in genes:
        d["y"] = (d[g] > 0).astype(int)
        lor, lse, rds, crude = [], [], [], []
        for don, s in d.groupby("donor"):
            ma, mb = s.cls.isin(A).values, s.cls.isin(B).values
            if ma.sum() < 20 or mb.sum() < 20:
                continue
            ss = s[ma | mb]; am = ss.cls.isin(A).values
            b, se, rd = model(ss, am)
            cr = 100 * (ss.y[am].mean() - ss.y[~am].mean())
            lor.append(b); lse.append(se); rds.append(100 * rd); crude.append(cr)
            rows.append({"contrast": name, "gene": g, "donor": don, "n_a": int(am.sum()), "n_b": int((~am).sum()),
                         "pct_a": 100 * ss.y[am].mean(), "pct_b": 100 * ss.y[~am].mean(), "crude_RD": cr,
                         "median_umis_a": float(ss.umis[am].median()), "median_umis_b": float(ss.umis[~am].median()),
                         "adj_OR": float(np.exp(b)), "adj_OR_lo": float(np.exp(b - 1.96 * se)), "adj_OR_hi": float(np.exp(b + 1.96 * se)), "adj_RD": 100 * rd})
        contr[f"{name} | {g}"] = {"depth_adjusted": synth(lor, lse, rds), "crude_n_positive": int((np.array(crude) > 0).sum()),
                                  "crude_sign_test_p": float(stats.binomtest(int((np.array(crude) > 0).sum()), len(crude)).pvalue)}
        print(name, g, contr[f"{name} | {g}"], flush=True)
res["contrasts"] = contr
amb = d[d.cls == "Oligodendrocytes"]
res["ambient"] = {"pct_oligodendrocytes_with_SNAP25": float(100 * (amb.SNAP25 > 0).mean()),
                  "pct_granule_with_MBP": float(100 * (d[d.cls == "Dentate granule cells"].MBP > 0).mean())}
pd.DataFrame(rows).to_csv(O / "TableS_ayhan_donor_level.csv", index=False)
(O / "s6_ayhan.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
print(json.dumps({k: res[k] for k in ("n_donors", "donors", "median_umis_by_class", "ambient")}, default=float))
