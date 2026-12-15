"""Projects 03 and 08 — donor-level and depth-matched single-nucleus analyses added after peer review.
For the relevant Human Brain Cell Atlas dissections (atlas/siletti2023/*.h5ad), cell types are assigned exactly as in
web_build/procesar_siletti.py. For each donor × cell type we compute the percentage of nuclei with ≥ 1 read of each gene and the
median total UMIs. Contrasts between cell types are repeated (i) per donor and (ii) after matching the two groups on total-UMI
distribution (20 log-UMI bins, equal numbers drawn from each bin), so that differences in sequencing depth cannot explain them.
Output: resultados/03_codigo/salidas/siletti_donor_level.json"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))

import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np

RAIZ = Path(DATA_DIR)
sys.path.insert(0, str(RAIZ / "web_build"))
from procesar_siletti import leer, tipos_celulares  # noqa: E402

CARP = RAIZ / "atlas" / "siletti2023"
GENES = ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "CRHR1", "ADRA2A", "OPRM1"]
DISEC = {"hip_DG_CA4": "Hippocampus", "hip_CA1": "Hippocampus", "pfc_A46": "Prefrontal cortex", "pfc_A25": "Prefrontal cortex",
         "acc_A24": "Prefrontal cortex", "amy_BL": "Amygdala", "amy_CEN": "Amygdala", "amy_CMN": "Amygdala",
         "hth_PVN_MPN": "Hypothalamus", "hth_tuberal": "Hypothalamus", "pons_DTg_LC": "Brainstem", "pons_PB": "Brainstem", "pag_DR": "Brainstem"}
NO_NEUR = ("Oligodendro", "Astrocito", "Microglía", "OPC", "vascular", "Fibroblasto", "ependim", "Plexo", "Precursor")


def emparejar(u1, u2, rng):
    """Indices of two groups matched on log-UMI distribution (20 bins)."""
    l1, l2 = np.log10(u1), np.log10(u2)
    bordes = np.quantile(np.concatenate([l1, l2]), np.linspace(0, 1, 21))
    b1, b2 = np.clip(np.digitize(l1, bordes[1:-1]), 0, 19), np.clip(np.digitize(l2, bordes[1:-1]), 0, 19)
    i1, i2 = [], []
    for b in range(20):
        a, c = np.where(b1 == b)[0], np.where(b2 == b)[0]
        k = min(len(a), len(c))
        if k:
            i1 += list(rng.choice(a, k, replace=False)); i2 += list(rng.choice(c, k, replace=False))
    return np.array(i1), np.array(i2)


def main():
    rng = np.random.default_rng(5)
    out = {"per_donor": [], "contrasts": [], "mr_gr_donor": []}
    datos = {}
    for clave, region in DISEC.items():
        ruta = CARP / f"{clave}.h5ad"
        a = ad.read_h5ad(ruta, backed="r"); donante = a.obs["donor_id"].astype(str).to_numpy(); a.file.close()
        cuentas, sup, umis, genes = leer(ruta)
        et = tipos_celulares(sup, cuentas, genes)
        gi = {g: i for i, g in enumerate(genes)}
        det = {g: (np.asarray(cuentas[:, gi[g]].todense()).ravel() > 0) for g in GENES if g in gi}
        datos[clave] = (et, donante, umis, det)
        for t in set(et):
            for d in sorted(set(donante)):
                m = (et == t) & (donante == d)
                if m.sum() >= 20:
                    out["per_donor"].append({"dissection": clave, "region": region, "cell_type": t, "donor": d, "n": int(m.sum()),
                                             "median_umis": float(np.median(umis[m])),
                                             **{g: float(100 * det[g][m].mean()) for g in det}})
        print(clave, len(et), "nuclei", sorted(set(donante)))
    # pooled hippocampus for H1 (DG–CA4 and CA1 dissections)
    def pool(claves):
        et = np.concatenate([datos[k][0] for k in claves]); do = np.concatenate([datos[k][1] for k in claves])
        um = np.concatenate([datos[k][2] for k in claves]); de = {g: np.concatenate([datos[k][3][g] for k in claves]) for g in GENES}
        return et, do, um, de
    contrastes = [("hip", ["hip_DG_CA4", "hip_CA1"], "Granular del giro dentado", "Piramidal CA1-3", ["NR3C1", "FKBP5"]),
                  ("hip", ["hip_DG_CA4", "hip_CA1"], "Neurona de CA4 (hilio)", "Piramidal CA1-3", ["NR3C1", "FKBP5"]),
                  ("pons", ["pons_PB", "pons_DTg_LC"], "Neurona noradrenérgica (DBH+)", "Neurona colinérgica (CHAT+)", ["CRHR1", "ADRA2A", "FKBP5", "NR3C1"])]
    for nombre, claves, A, B, gs in contrastes:
        et, do, um, de = pool(claves)
        ma, mb = et == A, et == B
        ia, ib = emparejar(um[ma], um[mb], rng)
        for g in gs:
            fila = {"set": nombre, "a": A, "b": B, "gene": g, "n_a": int(ma.sum()), "n_b": int(mb.sum()),
                    "median_umis_a": float(np.median(um[ma])), "median_umis_b": float(np.median(um[mb])),
                    "pct_a": float(100 * de[g][ma].mean()), "pct_b": float(100 * de[g][mb].mean()),
                    "pct_a_matched": float(100 * de[g][ma][ia].mean()), "pct_b_matched": float(100 * de[g][mb][ib].mean()),
                    "n_matched": int(len(ia)), "donors": []}
            for d in sorted(set(do)):
                xa, xb = ma & (do == d), mb & (do == d)
                if xa.sum() >= 10 and xb.sum() >= 10:
                    fila["donors"].append({"donor": d, "n_a": int(xa.sum()), "n_b": int(xb.sum()),
                                           "pct_a": float(100 * de[g][xa].mean()), "pct_b": float(100 * de[g][xb].mean())})
            fila["same_direction_all_donors"] = bool(fila["donors"]) and all(np.sign(x["pct_a"] - x["pct_b"]) == np.sign(fila["pct_a"] - fila["pct_b"]) for x in fila["donors"])
            out["contrasts"].append(fila)
    # MR/GR per region and donor (neurons)
    for region in sorted(set(DISEC.values())):
        claves = [k for k, r in DISEC.items() if r == region]
        et, do, um, de = pool(claves)
        neur = np.array([not any(x in t for x in NO_NEUR) for t in et])
        for d in sorted(set(do)):
            m = neur & (do == d)
            if m.sum() >= 50:
                out["mr_gr_donor"].append({"region": region, "donor": d, "n": int(m.sum()),
                                           "mr_gr": float(de["NR3C2"][m].mean() / max(de["NR3C1"][m].mean(), 1e-9)),
                                           "median_umis": float(np.median(um[m]))})
    (Path(__file__).parent / "salidas" / "siletti_donor_level.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
    for c in out["contrasts"]:
        print(c["a"][:14], c["b"][:14], c["gene"], round(c["pct_a"], 1), round(c["pct_b"], 1), "matched", round(c["pct_a_matched"], 1),
              round(c["pct_b_matched"], 1), "donors", [(x["donor"][-4:], round(x["pct_a"], 1), round(x["pct_b"], 1)) for x in c["donors"]])
    for r in out["mr_gr_donor"]:
        print(r)


if __name__ == "__main__":
    main()
