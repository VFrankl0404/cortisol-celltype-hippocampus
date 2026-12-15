"""Statistics review, project 03 - donor-aware and depth-adjusted models for the hippocampal cell-type contrasts.
Data: outputs/nucleos_siletti.csv.gz (s1). Contrasts use only the dentate gyrus-CA4 dissection, the only dissection in which
granule, CA4/hilar and CA1-3 nuclei come from the same donors (H19.30.001, H19.30.002; 2 libraries each).
Models per gene and contrast (A vs CA1-3 pyramidal):
  M0 crude risk difference (RD, Newcombe CI) per donor;
  M1 per-donor logistic regression: detected ~ type + cubic B-spline(log10 UMI) -> depth-adjusted OR (Wald 95% CI) and
     depth-standardised RD (g-computation over the two groups' pooled UMI distribution; 95% CI by 300 nucleus bootstraps);
  M2 GEE logistic (both donors): detected ~ type + spline + donor, clusters = libraries, exchangeable, bias-reduced
     (Mancl-DeRouen) covariance; only 4 clusters;
  M3 Bayesian mixed logistic (BinomialBayesMixedGLM, variational Bayes): detected ~ type + spline, random intercepts for
     library and a random type-by-donor deviation; with 2 donors the variance is prior-driven;
  M4 donor-level synthesis of M1 log-ORs: fixed effect (conditional on these donors), Cochran Q, I2, random effects
     (DerSimonian-Laird) with Hartung-Knapp t(df = 1) interval (inference to a new donor);
  M5 library-level pseudobulk: depth-standardised RD per library and exact sign-flip test;
  S1 threshold sensitivity: detection defined as >= 2 UMIs.
Also predicted detection at fixed depths per type and gene (depth curves).
Outputs: outputs/s4_hipocampo.json, outputs/TableS_hippocampal_models.csv, outputs/TableS_depth_curves.csv"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.genmod.bayes_mixed_glm import BinomialBayesMixedGLM

warnings.filterwarnings("ignore")
O = Path(__file__).resolve().parents[1] / "outputs"
SUF = sys.argv[1] if len(sys.argv) > 1 else ""  # "_corr" -> corrected labels (s10)
GENES = ["NR3C1", "FKBP5", "NR3C2", "SGK1", "TSC22D3", "CRHR1"]
TY = {"Granular del giro dentado": "granule", "Piramidal CA1-3": "CA13", "Neurona de CA4 (hilio)": "CA4"}
d = pd.read_csv(O / f"nucleos_siletti{SUF}.csv.gz", usecols=["dissection", "donor", "sample", "label", "umis"] + GENES)
d = d[(d.dissection == "hip_DG_CA4") & d.label.isin(TY)].copy()
d["type"] = d.label.map(TY)
d["lu"] = np.log10(d.umis)
rng = np.random.default_rng(2026)
KN = [round(float(k), 4) for k in np.quantile(d.lu, [0.25, 0.5, 0.75])]
LO, HI = round(float(d.lu.min()) - 0.01, 4), round(float(d.lu.max()) + 0.01, 4)
SPL = f"bs(lu, knots={KN}, degree=3, lower_bound={LO}, upper_bound={HI})"


def fit_logit(df):
    return smf.glm(f"y ~ C(type, Treatment('CA13')) + {SPL}", df, family=sm.families.Binomial()).fit()


def g_rd(m, df, a):
    x1 = df.copy(); x1["type"] = a
    x0 = df.copy(); x0["type"] = "CA13"
    return float(m.predict(x1).mean() - m.predict(x0).mean())


def wilson(k, n, z=1.96):
    p = k / n; dd = 1 + z * z / n; c = (p + z * z / (2 * n)) / dd
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / dd
    return c - h, c + h


def newcombe(k1, n1, k2, n2):
    p1, p2 = k1 / n1, k2 / n2
    l1, u1 = wilson(k1, n1); l2, u2 = wilson(k2, n2)
    return p1 - p2, p1 - p2 - np.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), p1 - p2 + np.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2)


rows = []
out = {"cell_counts": d.groupby(["donor", "sample", "type"]).size().reset_index().values.tolist(),
       "median_umis": d.groupby(["donor", "type"]).umis.median().reset_index().values.tolist(), "results": []}
for thr in (1, 2):
    for g in GENES:
        d["y"] = (d[g] >= thr).astype(int)
        for a in ("granule", "CA4"):
            sub = d[d.type.isin([a, "CA13"])].copy()
            r = {"gene": g, "contrast": f"{a} vs CA1-3", "threshold_umis": thr, "donors": []}
            lor, lse = [], []
            for don, s in sub.groupby("donor"):
                ia, ib = (s.type == a).values, (s.type == "CA13").values
                na, nb, ka, kb = ia.sum(), ib.sum(), s.y.values[ia].sum(), s.y.values[ib].sum()
                rd, rl, ru = newcombe(ka, na, kb, nb)
                e = {"donor": don, "n_a": int(na), "n_ref": int(nb), "pct_a": 100 * ka / na, "pct_ref": 100 * kb / nb,
                     "median_umis_a": float(s.umis[ia].median()), "median_umis_ref": float(s.umis[ib].median()),
                     "crude_RD": 100 * rd, "crude_RD_lo": 100 * rl, "crude_RD_hi": 100 * ru}
                try:
                    m = fit_logit(s); b = float(m.params.iloc[1]); se = float(m.bse.iloc[1])
                    e.update(adj_OR=float(np.exp(b)), adj_OR_lo=float(np.exp(b - 1.96 * se)), adj_OR_hi=float(np.exp(b + 1.96 * se)),
                             adj_RD=100 * g_rd(m, s, a))
                    if thr == 1 and g in ("NR3C1", "FKBP5"):
                        bsv = []
                        wa, wb = np.where(ia)[0], np.where(ib)[0]
                        for _ in range(300):
                            ss = s.iloc[np.concatenate([rng.choice(wa, len(wa)), rng.choice(wb, len(wb))])]
                            try:
                                bsv.append(g_rd(fit_logit(ss), ss, a))
                            except Exception:
                                pass
                        e["adj_RD_lo"], e["adj_RD_hi"] = 100 * np.percentile(bsv, 2.5), 100 * np.percentile(bsv, 97.5)
                    if np.isfinite(se) and se < 10:
                        lor.append(b); lse.append(se)
                except Exception as ex:
                    e["error"] = str(ex)[:80]
                r["donors"].append(e)
            if len(lor) == 2:
                lor, lse = np.array(lor), np.array(lse); w = 1 / lse ** 2
                fe = (w * lor).sum() / w.sum(); fse = np.sqrt(1 / w.sum()); Q = float((w * (lor - fe) ** 2).sum())
                I2 = max(0.0, (Q - 1) / Q) if Q > 0 else 0.0
                tau2 = max(0.0, (Q - 1) / (w.sum() - (w ** 2).sum() / w.sum()))
                wr = 1 / (lse ** 2 + tau2); re = (wr * lor).sum() / wr.sum()
                hk = np.sqrt((wr * (lor - re) ** 2).sum() / wr.sum()); tcrit = stats.t.ppf(0.975, 1)
                r["meta"] = {"FE_OR": float(np.exp(fe)), "FE_lo": float(np.exp(fe - 1.96 * fse)), "FE_hi": float(np.exp(fe + 1.96 * fse)),
                             "Q": Q, "p_Q": float(stats.chi2.sf(Q, 1)), "I2": I2, "tau": float(np.sqrt(tau2)),
                             "RE_HK_OR": float(np.exp(re)), "RE_HK_lo": float(np.exp(re - tcrit * hk)), "RE_HK_hi": float(np.exp(re + tcrit * hk)),
                             "RE_HK_p": float(2 * stats.t.sf(abs(re / hk), 1)) if hk > 0 else None}
            if thr == 1:
                try:
                    gee = smf.gee(f"y ~ C(type, Treatment('CA13')) + {SPL} + C(donor)", "sample", sub, family=sm.families.Binomial(),
                                  cov_struct=sm.cov_struct.Exchangeable()).fit(cov_type="bias_reduced")
                    b, se = float(gee.params.iloc[1]), float(gee.bse.iloc[1])
                    r["GEE"] = {"OR": float(np.exp(b)), "lo": float(np.exp(b - 1.96 * se)), "hi": float(np.exp(b + 1.96 * se)),
                                "p_z": float(gee.pvalues.iloc[1]), "p_t_df3": float(2 * stats.t.sf(abs(b / se), 3)),
                                "n_clusters": int(sub["sample"].nunique())}
                except Exception as ex:
                    r["GEE"] = {"error": str(ex)[:100]}
                lib = []
                for lb, s in sub.groupby("sample"):
                    if (s.type == a).sum() >= 10 and (s.type == "CA13").sum() >= 10:
                        try:
                            lib.append([lb, s.donor.iloc[0], 100 * g_rd(fit_logit(s), s, a), int((s.type == a).sum()), int((s.type == "CA13").sum())])
                        except Exception:
                            pass
                diffs = np.array([x[2] for x in lib]); k = len(diffs)
                if k:
                    signs = np.array(np.meshgrid(*[[1, -1]] * k)).reshape(k, -1).T
                    nul = np.abs((signs * diffs).mean(1))
                    r["library_pseudobulk"] = {"libraries": lib, "mean_adj_RD": float(diffs.mean()),
                                               "sign_flip_p": float((nul >= abs(diffs.mean()) - 1e-12).mean()), "min_possible_p": 2 / 2 ** k}
                try:
                    sub2 = sub.copy(); sub2["isA"] = (sub2.type == a).astype(float)
                    vc = {"lib": "0 + C(sample)", "typedonor": "0 + C(donor):isA"}
                    bm = BinomialBayesMixedGLM.from_formula(f"y ~ isA + {SPL}", vc, sub2, vcp_p=1.0, fe_p=2.0).fit_vb()
                    i = list(bm.model.exog_names).index("isA"); b, sd = float(bm.fe_mean[i]), float(bm.fe_sd[i])
                    r["BayesMixed"] = {"OR": float(np.exp(b)), "lo": float(np.exp(b - 1.96 * sd)), "hi": float(np.exp(b + 1.96 * sd)),
                                       "vc_sd_posterior_mean": dict(zip(bm.model.vcp_names, map(float, np.exp(bm.vcp_mean))))}
                except Exception as ex:
                    r["BayesMixed"] = {"error": str(ex)[:100]}
            out["results"].append(r)
            for e in r["donors"]:
                rows.append({"gene": g, "contrast": r["contrast"], "threshold_umis": thr, **e,
                             **{f"meta_{k}": v for k, v in r.get("meta", {}).items()},
                             **{f"GEE_{k}": v for k, v in r.get("GEE", {}).items()},
                             **{f"Bayes_{k}": v for k, v in r.get("BayesMixed", {}).items() if k != "vc_sd_posterior_mean"},
                             "library_sign_flip_p": r.get("library_pseudobulk", {}).get("sign_flip_p")})
            print(g, a, thr, [(e["donor"][-3:], round(e["crude_RD"], 1), round(e.get("adj_RD", np.nan), 1), round(e.get("adj_OR", np.nan), 2)) for e in r["donors"]],
                  {k: (round(v["OR"], 2), round(v["lo"], 2), round(v["hi"], 2)) for k, v in r.items() if k in ("GEE", "BayesMixed") and "OR" in v},
                  {k: round(v, 3) for k, v in r.get("meta", {}).items() if k in ("RE_HK_lo", "RE_HK_hi", "I2", "p_Q")},
                  r.get("library_pseudobulk", {}).get("sign_flip_p"), flush=True)
pd.DataFrame(rows).to_csv(O / f"TableS_hippocampal_models{SUF}.csv", index=False)
curv = []
for g in ["NR3C1", "NR3C2", "FKBP5"]:
    d["y"] = (d[g] >= 1).astype(int)
    m = smf.glm(f"y ~ C(type) * {SPL} + C(donor)", d, family=sm.families.Binomial()).fit()
    for t in ("granule", "CA13", "CA4"):
        lt = d.lu[d.type == t]
        for u in (5000, 10000, 20000, 40000, 80000):
            lu = np.log10(u)
            p = m.predict(pd.DataFrame({"type": [t] * 2, "lu": [lu] * 2, "donor": ["H19.30.001", "H19.30.002"]})).mean()
            curv.append({"gene": g, "type": t, "umis": u, "pred_pct": 100 * float(p),
                         "within_type_5_95pct_depth": bool(lt.quantile(0.05) <= lu <= lt.quantile(0.95))})
pd.DataFrame(curv).to_csv(O / f"TableS_depth_curves{SUF}.csv", index=False)
(O / f"s4_hipocampo{SUF}.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
print("ok")
