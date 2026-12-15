"""Project 03 — Cellular and regional map of cortisol sensitivity. Reproduces the tables and figures of
03_extended_results.docx. Usage: python analisis_03.py"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))

import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import norm, rankdata

AQUI = Path(__file__).parent
sys.path.insert(0, _os.path.join(REPO_DIR, "analisis_extra/comun"))
import analisis as A  # noqa: E402
from traduccion import cel, DISECCION_EN  # noqa: E402

RAIZ = A.RAIZ
FIG = AQUI.parent / "03_figuras"; FIG.mkdir(exist_ok=True)
OUT = AQUI / "salidas"; OUT.mkdir(exist_ok=True)
GENES = ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "HSD11B1", "CRHR1", "CRHR2", "CRH", "CRHBP"]
VIA_GR = ["NR3C1", "FKBP5", "SGK1", "TSC22D3", "HSD11B1"]
NO_NEURONA = ("Oligodendro", "Astrocito", "Microglía", "OPC", "vascular", "Fibroblasto", "ependim", "Plexo", "Precursor", "OPC comprometido")
REGION = {"Hippocampus": ["hip_CA1", "hip_DG_CA4"], "Prefrontal cortex": ["pfc_A46", "pfc_A25", "acc_A24"],
          "Amygdala": ["amy_BL", "amy_CEN", "amy_CMN"], "Hypothalamus": ["hth_PVN_MPN", "hth_tuberal"], "Brainstem": ["pons_DTg_LC", "pons_PB", "pag_DR"]}


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def dos_proporciones(k1, n1, k2, n2):
    p = (k1 + k2) / (n1 + n2); se = np.sqrt(p * (1 - p) * (1 / n1 + 1 / n2))
    z = (k1 / n1 - k2 / n2) / se if se > 0 else 0
    return z, 2 * norm.sf(abs(z))


def main():
    S = json.loads((RAIZ / "web_build" / "siletti_data.json").read_text(encoding="utf-8"))
    filas = []
    for clave, d in S["disecciones"].items():
        gi = {g: d["genes"].index(g) for g in GENES if g in d["genes"]}
        for t in d["tipos"]:
            if t["n"] < 30:
                continue
            f = {"diseccion": clave, "tipo": cel(t["tipo"]), "n": t["n"], "neurona": not any(x in t["tipo"] for x in NO_NEURONA)}
            for g, j in gi.items():
                f[g] = t["pct"][j]
            filas.append(f)
    # sensitivity index (PC1 of the standardised GR pathway across rows)
    X = np.array([[f.get(g, np.nan) for g in VIA_GR] for f in filas], float)
    Z = (X - np.nanmean(X, 0)) / np.nanstd(X, 0)
    Z = np.nan_to_num(Z)
    u, s, vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
    pc1 = u[:, 0] * s[0]
    if np.corrcoef(pc1, Z[:, 0])[0, 1] < 0:
        pc1, vt[0] = -pc1, -vt[0]
    var_exp = float(s[0] ** 2 / (s ** 2).sum())
    for f, v in zip(filas, pc1):
        f["indice"] = float(v)
        f["mr_gr"] = (f.get("NR3C2", np.nan) / f["NR3C1"]) if f.get("NR3C1") else np.nan
    res = {"var_pc1": var_exp, "cargas": dict(zip(VIA_GR, map(float, vt[0]))), "n_filas": len(filas)}

    # H1: hippocampal neurons
    hip = [f for f in filas if f["diseccion"] in ("hip_DG_CA4", "hip_CA1") and f["neurona"]]
    for f in filas:
        f["dissection"], f["cell_type"], f["neuron"] = f["diseccion"], f["tipo"], f["neurona"]
        f["index"] = f.get("indice")
    agrup = {}
    for f in hip:
        a = agrup.setdefault(f["tipo"], {"n": 0, **{g: 0.0 for g in GENES}})
        a["n"] += f["n"]
        for g in GENES:
            a[g] += f.get(g, 0) / 100 * f["n"]
    h1 = []
    for tipo, a in sorted(agrup.items(), key=lambda kv: -kv[1]["n"]):
        fila = {"cell_type": tipo, "n": a["n"]}
        for g in ("NR3C1", "FKBP5", "NR3C2", "SGK1", "TSC22D3", "CRHR1"):
            k = a[g]; lo, hi = wilson(k, a["n"])
            fila[g] = (100 * k / a["n"], 100 * lo, 100 * hi)
        h1.append(fila)
    res["h1"] = h1
    ref = agrup.get("CA1-3 pyramidal neurons")
    comp = []
    for tipo in ("Dentate granule cells", "CA4/hilar neurons"):
        if tipo in agrup and ref:
            for g in ("NR3C1", "FKBP5"):
                z, p = dos_proporciones(agrup[tipo][g], agrup[tipo]["n"], ref[g], ref["n"])
                comp.append({"comparison": f"{tipo} vs CA1-3 pyramidal neurons", "gene": g, "z": float(z), "p": float(p),
                             "pct_type": 100 * agrup[tipo][g] / agrup[tipo]["n"], "pct_ref": 100 * ref[g] / ref["n"]})
    q = A.fdr([c["p"] for c in comp])
    for c, qq in zip(comp, q):
        c["q"] = float(qq)
    res["h1_comparaciones"] = comp

    # H2: MR/GR ratio per region (neurons, nucleus-weighted), CI by binomial resampling
    rng = np.random.default_rng(11)
    h2 = []
    for region, claves in REGION.items():
        sel = [f for f in filas if f["diseccion"] in claves and f["neurona"] and "NR3C1" in f and "NR3C2" in f]
        n = np.array([f["n"] for f in sel]); kgr = np.array([f["NR3C1"] / 100 * f["n"] for f in sel]); kmr = np.array([f["NR3C2"] / 100 * f["n"] for f in sel])
        cociente = kmr.sum() / kgr.sum()
        boots = [rng.binomial(n, kmr / n).sum() / max(1, rng.binomial(n, kgr / n).sum()) for _ in range(5000)]
        h2.append({"region": region, "nuclei": int(n.sum()), "pct_GR": 100 * kgr.sum() / n.sum(), "pct_MR": 100 * kmr.sum() / n.sum(),
                   "MR_GR": float(cociente), "ic_lo": float(np.percentile(boots, 2.5)), "ic_hi": float(np.percentile(boots, 97.5))})
    res["h2"] = h2

    # regional index (AHBA) and correspondence with depression (H3)
    genes, M, Mdon, donantes = A.ahba()
    gi = [genes.index(g) for g in VIA_GR if g in genes]
    Zr = (M[:, gi] - M[:, gi].mean(0)) / M[:, gi].std(0)
    u2, s2, vt2 = np.linalg.svd(Zr - Zr.mean(0), full_matrices=False)
    ind = u2[:, 0] * s2[0]
    if np.corrcoef(ind, Zr[:, 0])[0, 1] < 0:
        ind, vt2[0] = -ind, -vt2[0]
    E = A.enigma(); perms = A.permutaciones_spin()
    h3 = {}
    for clave in ("MDD_GROSOR", "MDDADOL_GROSOR", "MDDREC_GROSOR", "MDD_AREA"):
        if clave in E:
            r, p, n = A.p_spin(E[clave], ind, perms)
            h3[clave] = {"rho": r, "p_spin": p, "p_smash": A.p_smash(E[clave], ind), "n": n}
    res["h3"] = h3; res["cargas_regional"] = dict(zip([VIA_GR[i] for i in range(len(gi))], map(float, vt2[0])))
    res["var_regional"] = float(s2[0] ** 2 / (s2 ** 2).sum())
    # subcortex: index in 14 structures vs ENIGMA volumes (label permutation; small n)
    a = np.load(A.AQUI / "ahba_dk.npz", allow_pickle=True)
    reg = list(a["regiones"]); sub = [i for i, e in enumerate(a["estructura"]) if e != "cortex" and "brainstem" not in reg[i]]
    Ms = a["expr_media"][sub][:, [list(a["genes"]).index(g) for g in VIA_GR]]
    Zs = (Ms - Ms.mean(0)) / Ms.std(0); ind_s = Zs @ vt2[0]
    mapa = {"thalamusproper": "thal", "caudate": "caud", "putamen": "put", "pallidum": "pal", "accumbensarea": "accumb", "hippocampus": "hippo", "amygdala": "amyg"}
    vol = {}
    for row in csv.DictReader(open(RAIZ / "atlas" / "enigma" / "mdd_case-controls_SubVol.csv", encoding="utf-8")):
        g = row[list(row)[0]]
        vol.setdefault(g, {})[row["Structure"]] = float(row["d_icv"])
    grupo = max(vol, key=lambda k: len(vol[k]))
    grupos = list(vol)
    y = np.array([vol[grupo].get(("L" if reg[i].endswith("_L") else "R") + mapa[reg[i].rsplit("_", 1)[0]], np.nan) for i in sub])
    ok = np.isfinite(y)
    r_sub = float(np.corrcoef(rankdata(ind_s[ok]), rankdata(y[ok]))[0, 1])
    nul = [np.corrcoef(rankdata(ind_s[ok]), rankdata(rng.permutation(y[ok])))[0, 1] for _ in range(10000)]
    res["subcortical"] = {"enigma_group": grupo, "available_groups": grupos, "rho": r_sub, "p_perm": float((1 + np.sum(np.abs(nul) >= abs(r_sub))) / 10001),
                          "values": [(reg[i], float(ind_s[k]), float(y[k])) for k, i in enumerate(sub)]}
    # subfields (Julich) with AHBA samples within 2.5 mm
    T = np.load(RAIZ / "web_build" / "ahba_todos.npz", allow_pickle=True)
    from scipy.spatial import cKDTree
    arbol = cKDTree(T["xyz"]); gt = [str(g) for g in T["genes"]]
    Ez = (T["expr"] - np.nanmean(T["expr"], 0)) / np.nanstd(T["expr"], 0)
    C = np.load(RAIZ / "web_build" / "coords_estructuras.npz")
    sub_res = []
    for sf, nombre in (("hip_dg", "Dentate gyrus"), ("hip_ca3", "CA3"), ("hip_ca2", "CA2"), ("hip_ca1", "CA1"), ("hip_sub", "Subiculum")):
        idx = sorted({j for lado in ("L", "R") for lst in arbol.query_ball_point(C[f"{sf}_{lado}"], 2.5) for j in lst})
        if idx:
            vals = {g: float(np.nanmean(Ez[idx, gt.index(g)])) for g in VIA_GR + ["NR3C2"] if g in gt}
            sub_res.append({"subfield": nombre, "samples": len(idx), **vals,
                            "index": float(np.nanmean([vals[g] * w for g, w in zip(VIA_GR, vt2[0])]))})
    res["subcampos"] = sub_res

    # figures
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sel = [f for f in filas if f["diseccion"] in ("hip_DG_CA4", "hip_CA1", "pfc_A46", "amy_BL", "hth_PVN_MPN", "pons_PB") and f["n"] >= 100]
    Hm = np.array([[f.get(g, np.nan) for g in GENES] for f in sel])
    fig, ax = plt.subplots(figsize=(7.5, 0.24 * len(sel) + 1.5))
    im = ax.imshow(Hm, aspect="auto", cmap="magma_r", vmin=0, vmax=np.nanpercentile(Hm, 98))
    ax.set_xticks(range(len(GENES))); ax.set_xticklabels(GENES, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(sel))); ax.set_yticklabels([f"{DISECCION_EN[f['diseccion']]} · {f['tipo'][:34]}" for f in sel], fontsize=6.5)
    fig.colorbar(im, ax=ax, label="% of nuclei expressing the gene"); ax.set_title("Cortisol-response machinery by cell type", fontsize=10)
    fig.savefig(FIG / "fig1_mapa_calor.png", dpi=300, bbox_inches="tight"); fig.savefig(FIG / "fig1_mapa_calor.svg", bbox_inches="tight"); plt.close(fig)
    fig, ax = plt.subplots(figsize=(5, 3))
    xs = range(len(h2)); ax.bar(xs, [h["MR_GR"] for h in h2], color="#2b5d8a",
                                 yerr=[[h["MR_GR"] - h["ic_lo"] for h in h2], [h["ic_hi"] - h["MR_GR"] for h in h2]], capsize=3)
    ax.set_xticks(list(xs)); ax.set_xticklabels([h["region"] for h in h2], rotation=20, fontsize=8); ax.set_ylabel("MR/GR ratio (neurons)")
    ax.spines[["top", "right"]].set_visible(False); ax.set_title("MR/GR balance by region", fontsize=10)
    fig.savefig(FIG / "fig2_mr_gr.png", dpi=300, bbox_inches="tight"); fig.savefig(FIG / "fig2_mr_gr.svg", bbox_inches="tight"); plt.close(fig)
    A.figura_cortex((ind - ind.mean()) / ind.std(), "Regional cortisol-sensitivity index (AHBA, PC1 of the GR pathway)", FIG / "fig3_indice_cortical")
    A.figura_dispersion(E["MDD_GROSOR"], ind, "Cohen's d (thickness, adult MDD)", "Cortisol-sensitivity index",
                        "Cortisol sensitivity and depression", FIG / "fig4_dispersion",
                        f"ρ = {h3['MDD_GROSOR']['rho']:.2f}; p_spin = {h3['MDD_GROSOR']['p_spin']:.4f}")
    (OUT / "03_results.json").write_text(json.dumps(res, ensure_ascii=False, indent=1, default=float), encoding="utf-8")
    with open(OUT / "03_cell_table.csv", "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=["dissection", "cell_type", "n", "neuron", *GENES, "index", "mr_gr"], extrasaction="ignore")
        w.writeheader(); w.writerows(filas)
    print(json.dumps({k: res[k] for k in ("var_pc1", "cargas", "h3", "subcortical", "h2")}, default=float, ensure_ascii=False)[:3000])
    for c in comp:
        print(c)
    for s_ in sub_res:
        print(s_)


if __name__ == "__main__":
    main()
