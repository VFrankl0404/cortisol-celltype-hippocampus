"""FINAL 15-dic, project 03 - rebuilt Figure 3 (the 21-Nov version had a small panel A with large empty space and no
variogram/partial results). (A) regional cortisol-sensitivity index on fsaverage5 (lateral/medial, both hemispheres; RdBu_r,
diverging, readable for red-green colour blindness through lightness); (B) index vs adult MDD thickness d with the three
inference results; (C) both maps residualized on the sensorimotor-association axis (values from salidas/e2_parcial_SA.json).
Run with the Python environment of requirements.txt (nilearn). Output: ../figuras/Figure3.(tif|pdf|png)"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))
import json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import rankdata
sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402
import nibabel as nib  # noqa: E402
from nilearn import datasets, plotting  # noqa: E402

H = Path(__file__).resolve().parent; OUT = H.parent / "figuras"
E2 = json.loads((H / "salidas" / "e2_parcial_SA.json").read_text(encoding="utf-8"))["MDD_GROSOR"]
VIA = ["NR3C1", "FKBP5", "SGK1", "TSC22D3", "HSD11B1"]


def pc1(Mx):
    Z = (Mx - Mx.mean(0)) / Mx.std(0)
    u, s, vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
    ind = u[:, 0] * s[0]
    return -ind if np.corrcoef(ind, Z[:, 0])[0, 1] < 0 else ind


def rres(y, x):
    ry, rx = rankdata(y), rankdata(x); X = np.c_[np.ones_like(rx), rx]
    return ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]


genes, M, _, _ = A.ahba()
ind = pc1(M[:, [genes.index(g) for g in VIA]]); z = (ind - ind.mean()) / ind.std()
E = A.enigma()["MDD_GROSOR"]
SA = A.vector(A.tabla(Path(_os.path.join(DATA_DIR, "resultados/10_codigo/salidas/10_saaxis_dk.csv")))["SA_AXIS"])
if A.spearman(SA, A.estado()["MIELINA"])[0] > 0:
    SA = -SA
plt.rcParams.update({"font.family": "Arial", "font.size": 8})  # FASE 3: >= 8 pt
fig = plt.figure(figsize=(7.0, 5.4))
fs = datasets.fetch_surf_fsaverage("fsaverage5")
pos = [[0.0, 0.62, 0.25, 0.33], [0.24, 0.62, 0.25, 0.33], [0.48, 0.62, 0.25, 0.33], [0.72, 0.62, 0.25, 0.33]]
vlim = float(np.nanmax(np.abs(z))); k = 0
for lado, h in (("L", "left"), ("R", "right")):
    lab, _, nn = nib.freesurfer.read_annot(A.ATLAS / "freesurfer_icbm152" / "fsaverage_label" / f"{'lh' if lado == 'L' else 'rh'}.aparc.annot")
    lab = lab[:10242]; dato = np.full(lab.shape, np.nan)
    for j, nombre in enumerate(nn):
        rname = f"{nombre.decode()}_{lado}"
        if rname in A.REGIONES:
            dato[lab == j] = z[A.REGIONES.index(rname)]
    for vista in ("lateral", "medial"):
        ax = fig.add_axes(pos[k], projection="3d")
        plotting.plot_surf_stat_map(fs[f"infl_{h}"], dato, hemi=h, view=vista, bg_map=fs[f"sulc_{h}"], cmap="RdBu_r",
                                    vmax=vlim, symmetric_cbar=True, colorbar=False, axes=ax, figure=fig)
        ax.set_title(f"{'Left' if lado == 'L' else 'Right'} {vista}", fontsize=8, pad=-2); k += 1
cax = fig.add_axes([0.35, 0.60, 0.3, 0.018])
sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=plt.Normalize(-vlim, vlim)); fig.colorbar(sm, cax=cax, orientation="horizontal")
cax.set_xlabel("Cortisol-sensitivity index (z)", fontsize=8); cax.tick_params(labelsize=8)
fig.text(0.005, 0.97, "A", weight="bold", fontsize=11)
axb = fig.add_axes([0.09, 0.09, 0.38, 0.40]); axc = fig.add_axes([0.61, 0.09, 0.38, 0.40])
axb.scatter(E, z, s=12, c="#0072B2", edgecolor="white", lw=0.3)
m, b = np.polyfit(E, z, 1); xs = np.linspace(E.min(), E.max(), 10); axb.plot(xs, m * xs + b, color="#D55E00", lw=1)
axb.set_xlabel("Cortical thickness, adult MDD (Cohen's d)"); axb.set_ylabel("Cortisol-sensitivity index (z)")
axb.text(0.02, 0.98, "ρ = 0.60\nspin p = .003\nvariogram p = .034 (q = .134)\nrandom gene sets p = .051", transform=axb.transAxes,
         va="top", fontsize=8)
rm, ri = rres(E, SA), rres(ind, SA)
axc.scatter(rm, ri, s=12, c="#009E73", edgecolor="white", lw=0.3)
m, b = np.polyfit(rm, ri, 1); xs = np.linspace(rm.min(), rm.max(), 10); axc.plot(xs, m * xs + b, color="#D55E00", lw=1)
axc.set_xlabel("MDD thickness rank, S-A axis removed\n(residual)"); axc.set_ylabel("Index rank, S-A axis removed (residual)")


def fp(p):
    return "< .001" if p < .001 else "= " + f"{p:.3f}".lstrip("0")


axc.text(0.02, 0.98, f"partial ρ = {E2['partial_rho']:.2f}\nspin p {fp(E2['p_spin_indexresid'])}\n"
         f"variogram p {fp(E2['p_variogram_MDDresid'])}", transform=axc.transAxes, va="top", fontsize=8)
for ax_, L in ((axb, "B"), (axc, "C")):
    ax_.spines[["top", "right"]].set_visible(False); ax_.text(-0.16, 1.04, L, transform=ax_.transAxes, weight="bold", fontsize=11)
import figsave  # FASE 3: TIFF RGB without alpha, width check
figsave.save(fig, OUT, "Figure3")
print("ok")
