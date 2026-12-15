"""FASE 3 (15-dic), project 03 - reviewer (ciencia #3): is the regional cortisol-sensitivity index collinear with the
parvalbumin-interneuron gradient (PVALB) and with the sensorimotor-association axis? Computed in this paper's own data
(abagen AHBA, 68 DK regions); spin p from the 10,000 cached rotations used in the paper. Light (<1 min)."""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402

VIA = ["NR3C1", "FKBP5", "SGK1", "TSC22D3", "HSD11B1"]


def pc1(Mx):  # identical to e2_parcial_SA_variograma.pc1
    Z = (Mx - Mx.mean(0)) / Mx.std(0)
    u, s, vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
    ind = u[:, 0] * s[0]
    if np.corrcoef(ind, Z[:, 0])[0, 1] < 0:
        ind = -ind
    return ind


genes, M, Mdon, don = A.ahba()
ind = pc1(M[:, [genes.index(g) for g in VIA]])
perms = A.permutaciones_spin()
out = {}
for g in ["PVALB", "SST", "NR3C1", "FKBP5"]:
    if g in genes:
        x = M[:, genes.index(g)]
        r, p = A.spearman(ind, x)[:2]
        out[g] = {"rho": float(r)}
        try:
            out[g]["p_spin"] = float(A.p_spin(ind, x, perms)[1])
        except Exception as e:
            out[g]["p_spin_err"] = str(e)
pv = M[:, genes.index("PVALB")]
out["NR3C1_vs_PVALB_rho"] = float(A.spearman(M[:, genes.index("NR3C1")], pv)[0])
print(json.dumps(out, indent=1))
json.dump(out, open(Path(__file__).resolve().parent / "salidas" / "e6_indice_vs_pvalb.json", "w"), indent=1)
