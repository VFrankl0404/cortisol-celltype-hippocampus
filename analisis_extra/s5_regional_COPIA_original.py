"""Statistics review, project 03 - regional cortisol-sensitivity index vs ENIGMA MDD maps.
Re-uses the project helpers (resultados/comun/analisis.py: spin permutations cached in spin_dk_10000.npy, BrainSMASH surrogates)
to (1) reproduce rho, p_spin, p_variogram and BH q across the four maps; (2) test partial Spearman correlations controlling for
the sensorimotor-association (S-A) axis (resultados/10_codigo/salidas/10_saaxis_dk.csv) with spin and variogram nulls on the
index; (3) check robustness across the six AHBA donors (donor-specific index); (4) single-gene correlations; (5) gene-set
specificity: PC1 of 5,000 random 5-gene sets (expression-matched by deciles) vs the adult MDD map; (6) hemisphere check.
Output: outputs/s5_regional.json"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import rankdata

sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402

O = Path(__file__).resolve().parents[1] / "outputs"
VIA = ["NR3C1", "FKBP5", "SGK1", "TSC22D3", "HSD11B1"]
MAPS = ["MDD_GROSOR", "MDDREC_GROSOR", "MDDADOL_GROSOR", "MDD_AREA"]


def pc1(Mx):
    Z = (Mx - Mx.mean(0)) / Mx.std(0)
    u, s, vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
    ind = u[:, 0] * s[0]
    if np.corrcoef(ind, Z[:, 0])[0, 1] < 0:
        ind, vt = -ind, -vt
    return ind, vt[0], float(s[0] ** 2 / (s ** 2).sum())


def rres(y, x):
    ry, rx = rankdata(y), rankdata(x)
    X = np.c_[np.ones_like(rx), rx]
    return ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]


def partial(x, y, z):
    return float(np.corrcoef(rres(x, z), rres(y, z))[0, 1])


genes, M, Mdon, don = A.ahba()
gi = [genes.index(g) for g in VIA]
ind, load, ve = pc1(M[:, gi])
E = A.enigma(); perms = A.permutaciones_spin()
SA = A.vector(A.tabla(Path(_os.path.join(DATA_DIR, "resultados/10_codigo/salidas/10_saaxis_dk.csv")))["SA_AXIS"])
if A.spearman(SA, A.estado()["MIELINA"])[0] > 0:
    SA = -SA  # oriented as in analisis_10.py: high = association cortex
res = {"var_pc1": ve, "loadings": dict(zip(VIA, map(float, load))), "n_genes_ahba": len(genes)}
# (1) reproduction
tab = {}
for k in MAPS:
    r, p, n = A.p_spin(E[k], ind, perms)
    tab[k] = {"rho": r, "p_spin": float(p), "p_smash": float(A.p_smash(E[k], ind)), "n": n}
qs, qv = A.fdr([tab[k]["p_spin"] for k in MAPS]), A.fdr([tab[k]["p_smash"] for k in MAPS])
for k, a, b in zip(MAPS, qs, qv):
    tab[k]["q_spin"], tab[k]["q_smash"] = float(a), float(b)
res["reproduction"] = tab
# (2) S-A axis
r_sa_ind = A.p_spin(SA, ind, perms); res["index_vs_SA"] = {"rho": r_sa_ind[0], "p_spin": float(r_sa_ind[1]), "p_smash": float(A.p_smash(SA, ind))}
res["MDD_vs_SA"] = {k: {"rho": A.spearman(E[k], SA)[0]} for k in MAPS}
from brainsmash.mapgen.base import Base  # noqa: E402
D = A.distancias_euclideas()
sur = Base(ind, D, seed=3)(n=10000)
part = {}
for k in MAPS:
    obs = partial(E[k], ind, SA)
    nul_spin = np.array([partial(E[k], ind[p], SA) for p in perms])
    nul_smash = np.array([partial(E[k], s, SA) for s in sur])
    part[k] = {"partial_rho_given_SA": obs, "p_spin": float((1 + np.sum(np.abs(nul_spin) >= abs(obs))) / (1 + len(nul_spin))),
               "p_smash": float((1 + np.sum(np.abs(nul_smash) >= abs(obs))) / (1 + len(nul_smash)))}
for key in ("p_spin", "p_smash"):
    for k, q in zip(MAPS, A.fdr([part[k][key] for k in MAPS])):
        part[k]["q" + key[1:]] = float(q)
res["partial_SA"] = part
# (3) donor-specific index
dd = []
if Mdon is not None:
    for j, nm in enumerate(don):
        X = Mdon[j][:, gi]
        ok = np.all(np.isfinite(X), 1)
        if ok.sum() < 30:
            dd.append({"donor": str(nm), "n_regions": int(ok.sum())}); continue
        ii = np.full(len(ind), np.nan); ii[ok] = pc1(X[ok])[0]
        r, n = A.spearman(E["MDD_GROSOR"], ii)
        dd.append({"donor": str(nm), "n_regions": n, "rho_adult_MDD": r, "rho_with_group_index": A.spearman(ii, ind)[0]})
res["ahba_donor_specific"] = dd
# (4) single genes
res["single_genes"] = {g: dict(zip(("rho", "p_spin", "n"), A.p_spin(E["MDD_GROSOR"], M[:, genes.index(g)], perms))) for g in VIA + ["NR3C2"]}
# (5) random gene-set null (expression-matched by decile)
rng = np.random.default_rng(17)
ok = np.all(np.isfinite(M), 0)
mean = np.nanmean(M, 0); dec = np.digitize(mean, np.nanpercentile(mean[ok], np.arange(10, 100, 10)))
pool = {dv: np.where((dec == dv) & ok)[0] for dv in np.unique(dec)}
nul = []
for _ in range(5000):
    sel = [rng.choice(pool[dec[j]]) for j in gi]
    nul.append(A.spearman(E["MDD_GROSOR"], pc1(M[:, sel])[0])[0])
nul = np.abs(np.array(nul))
res["random_geneset_null"] = {"obs_abs_rho": abs(tab["MDD_GROSOR"]["rho"]), "p": float((1 + np.sum(nul >= abs(tab["MDD_GROSOR"]["rho"]))) / (1 + len(nul))),
                              "null_median_abs_rho": float(np.median(nul)), "null_95pct_abs_rho": float(np.percentile(nul, 95))}
# (6) hemispheres
nL = len(A.NOMBRES["L"])
res["hemisphere"] = {"index_L_vs_R_identical": bool(np.allclose(ind[:nL], ind[nL:])), "rho_L_R": float(np.corrcoef(ind[:nL], ind[nL:])[0, 1]),
                     "rho_left_only_adult": A.spearman(E["MDD_GROSOR"][:nL], ind[:nL])[0], "rho_right_only_adult": A.spearman(E["MDD_GROSOR"][nL:], ind[nL:])[0]}
(O / "s5_regional.json").write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
print(json.dumps(res, indent=1, default=float)[:6000])
