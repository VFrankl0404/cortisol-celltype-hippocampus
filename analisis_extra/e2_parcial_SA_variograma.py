"""FINAL 15-dic, project 03 - re-test of the partial correlation between the regional cortisol-sensitivity index and the ENIGMA
MDD thickness maps controlling for the sensorimotor-association (S-A) axis.
Problem found in the audit (copy of the original code: s5_regional_COPIA_original.py): the variogram null was built from
surrogates of the RAW index and S-A was partialled afterwards. Raw surrogates keep the index's large-scale smoothness but not
its alignment with S-A, so after partialling they remain smoother than the observed residual -> null too narrow (p < .001).
Correct approach (residualize first, then preserve the autocorrelation of what is actually tested):
  r_obs = Pearson(rank-residual(MDD | SA), rank-residual(index | SA))  [= partial Spearman]
  V1: BrainSMASH surrogates of the residualized MDD map (10,000; same direction as the unadjusted test in the paper, which
      generated surrogates of the MDD map), correlated with the residualized index;
  V2: BrainSMASH surrogates of the residualized index (10,000), correlated with the residualized MDD map;
  S1: spin null rotating the residualized index (10,000 rotations, cached permutations);
  S2: spin as in the original code (rotate raw index, then partial).
BH-FDR across the four maps for each null. Run with the Python environment of requirements.txt (brainsmash)."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))
import json, sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402
from brainsmash.mapgen.base import Base  # noqa: E402

OUT = Path(__file__).resolve().parent / "salidas"; OUT.mkdir(exist_ok=True)
VIA = ["NR3C1", "FKBP5", "SGK1", "TSC22D3", "HSD11B1"]
MAPS = ["MDD_GROSOR", "MDDREC_GROSOR", "MDDADOL_GROSOR", "MDD_AREA"]


def pc1(Mx):
    Z = (Mx - Mx.mean(0)) / Mx.std(0)
    u, s, vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
    ind = u[:, 0] * s[0]
    if np.corrcoef(ind, Z[:, 0])[0, 1] < 0:
        ind = -ind
    return ind


def rres(y, x):
    ry, rx = rankdata(y), rankdata(x)
    X = np.c_[np.ones_like(rx), rx]
    return ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]


def pr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def p2(nul, obs):
    nul = np.asarray(nul); return float((1 + np.sum(np.abs(nul) >= abs(obs))) / (1 + len(nul)))


genes, M, Mdon, don = A.ahba()
ind = pc1(M[:, [genes.index(g) for g in VIA]])
E = A.enigma(); perms = A.permutaciones_spin()
SA = A.vector(A.tabla(Path(_os.path.join(DATA_DIR, "resultados/10_codigo/salidas/10_saaxis_dk.csv")))["SA_AXIS"])
if A.spearman(SA, A.estado()["MIELINA"])[0] > 0:
    SA = -SA
D = A.distancias_euclideas()
ri = rres(ind, SA)
sur_i = Base(ri, D, seed=11)(n=10000)
res = {}
for k in MAPS:
    rm = rres(E[k], SA)
    obs = pr(rm, ri)
    sur_m = Base(rm, D, seed=7)(n=10000)
    res[k] = {"partial_rho": obs,
              "p_variogram_MDDresid": p2([pr(s, ri) for s in sur_m], obs),
              "p_variogram_indexresid": p2([pr(rm, s) for s in sur_i], obs),
              "p_spin_indexresid": p2([pr(rm, ri[p]) for p in perms], obs),
              "p_spin_original": p2([pr(rm, rres(ind[p], SA)) for p in perms], obs)}
for key in ("p_variogram_MDDresid", "p_variogram_indexresid", "p_spin_indexresid", "p_spin_original"):
    for k, q in zip(MAPS, A.fdr([res[k][key] for k in MAPS])):
        res[k]["q" + key[1:]] = float(q)
(OUT / "e2_parcial_SA.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
print(json.dumps(res, indent=1))
