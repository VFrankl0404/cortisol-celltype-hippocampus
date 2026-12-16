"""Project 03, figures v2 (16-dic). Fig. 1 forest plots by donor (promoted from former Supplementary Fig. S1), Fig. 2 hippocampal detection
heatmap (former Fig. 1A), Fig. 3 MR/GR ratios (former Fig. 2B-C), Fig. 4 regional index (former Fig. 3A-B + index vs PVALB),
Supplementary Fig. S1 (other dissections, former Fig. 1B), S2 (within-donor contrasts with Wilson CIs, former Fig. 2A), S3 (partial correlation,
former Fig. 3C). No model is refit except the two sets of intervals in h1_intervalos.py (documented there)."""
import os as _os  # repository configuration (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", ".."))
import json
from matplotlib.lines import Line2D
import matplotlib.ticker as mt
import numpy as np, pandas as pd
from scipy.stats import rankdata
from fig_comun import *

H = Path(__file__).resolve().parent.parent
O = Path(_os.path.join(DATA_DIR, "revision_franjic_2026-11-21/03/outputs"))
AP = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/03/estadistica/outputs"))
R = Path(_os.path.join(DATA_DIR, "revision_franjic_2026-11-21/03/outputs/figuras_relabel"))
S = H / "salidas"
COL = {"Atlas": "#0072B2", "Ayhan": "#E69F00", "Franjic": "#009E73"}
MK = {"Atlas": "o", "Ayhan": "s", "Franjic": "^"}
DN = {"H19.30.001": 1, "H19.30.002": 2, "H18.30.002": 3}
GEN = ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "HSD11B1", "CRHR1", "CRH"]


# ------------------------------------------------------------------ Fig 1 forest
def fig1():
    at = pd.read_csv(AP / "TableS_hippocampal_models_corr.csv"); at = at[at.threshold_umis == 1]
    ai = pd.read_csv(S / "h1_atlas_interneuron_FKBP5_CI.csv")
    ay = pd.read_csv(AP / "TableS_ayhan_donor_level.csv"); ayj = json.load(open(AP / "s6_ayhan.json"))
    fr = pd.read_csv(O / "TableS_franjic_donor_level.csv"); fr = fr[(fr.design == "all hippocampal dissections") & (fr.threshold_umis == 1)]
    fj = json.load(open(O / "f2_franjic.json"))["contrasts"]
    ca3 = pd.read_csv(S / "h1_franjic_CA3_vs_CA1_FKBP5_by_donor.csv")
    HK3 = (2.7367542935, 1.6984358256, 4.4098365428)  # pooled CA3 vs CA1, r4_extra_synthesis.csv (reproduced in h1)
    def panel_rows(g, ca, cy, cf):
        rows = []
        if ca:
            s = at[(at.gene == g) & (at.contrast.str.startswith(ca.split(" vs")[0]))]
            for i, r in enumerate(s.itertuples(), 1):
                rows.append(("Atlas", f"Atlas donor {i}", r.adj_OR, r.adj_OR_lo, r.adj_OR_hi, False))
        if cy:
            for r in ay[(ay.gene == g) & (ay.contrast == cy)].itertuples():
                rows.append(("Ayhan", f"Surgical {r.donor}", r.adj_OR, r.adj_OR_lo, r.adj_OR_hi, False))
            p = ayj["contrasts"][f"{cy} | {g}"]["depth_adjusted"]
            rows.append(("Ayhan", "Surgical pooled", p["RE_HK_OR"], *p["RE_HK_CI"], True))
        if cf:
            for r in fr[(fr.gene == g) & (fr.contrast == cf)].itertuples():
                rows.append(("Franjic", f"Post-mortem {r.donor}", r.adj_OR, r.adj_OR_lo, r.adj_OR_hi, False))
            p = fj[f"all hippocampal dissections | thr1 | {cf} | {g}"]
            rows.append(("Franjic", "Post-mortem pooled", p["RE_HK_OR"], *p["RE_HK_CI"], True))
        return rows
    P = {}
    P["A"] = ("FKBP5: granule vs CA1-3 neurons", panel_rows("FKBP5", "granule vs CA1-3", "granule vs CA/hilar", "granule vs CA1-3"))
    P["B"] = ("NR3C1: granule vs CA1-3 neurons", panel_rows("NR3C1", "granule vs CA1-3", "granule vs CA/hilar", "granule vs CA1-3"))
    c = panel_rows("FKBP5", "CA4 vs CA1-3", None, None)
    c = [(a, l.replace("Atlas donor", "Atlas CA4 vs CA1-3, donor"), o, lo, hi, p) for a, l, o, lo, hi, p in c]
    for r in ca3.itertuples():
        c.append(("Franjic", f"Post-mortem CA3 vs CA1, {r.donor}", r.OR, r.lo, r.hi, False))
    c.append(("Franjic", "Post-mortem CA3 vs CA1, pooled", *HK3, True))
    P["C"] = ("FKBP5: CA3-like vs CA1 (CA3 vs CA1 post mortem: exploratory)", c)
    P["D"] = ("FKBP5: mossy cells vs CA1-3 (post mortem; not the atlas CA4)", panel_rows("FKBP5", None, None, "mossy (CA4/hilar) vs CA1-3"))
    e = []
    for r in ai.itertuples():
        e.append(("Atlas", f"Atlas donor {DN[r.donor]}, {r.dissection.replace('hip_', '').replace('_', '-')}", r.adj_OR, r.adj_OR_lo, r.adj_OR_hi, False))
    e += panel_rows("FKBP5", None, "interneurons vs excitatory", "interneurons vs excitatory")
    P["E"] = ("FKBP5: interneurons vs excitatory neurons", e)
    fig = plt.figure(figsize=(190 * MM, 215 * MM))
    pos = {"A": (0.30, 0.76), "B": (0.30, 0.76), "C": (0.30, 0.41), "D": (0.30, 0.41), "E": (0.30, 0.06)}
    W, Hh = 0.17, 0.17
    xl = {"A": 0.30, "B": 0.80}
    layout = {"A": (0.255, 0.775, 0.215, 0.185), "B": (0.755, 0.775, 0.215, 0.185),
              "C": (0.255, 0.425, 0.215, 0.20), "D": (0.755, 0.425, 0.215, 0.20), "E": (0.255, 0.06, 0.215, 0.20)}
    for L, (tit, rows) in P.items():
        x0, y0, w, h = layout[L]
        ax = fig.add_axes([x0, y0, w, h]); n = len(rows); y = np.arange(n)[::-1]
        for yy, (ds, lab, orr, lo, hi, pooled) in zip(y, rows):
            if np.isfinite(lo):
                ax.plot([lo, hi], [yy, yy], color=COL[ds], lw=2.4 if pooled else 1.2, solid_capstyle="butt")
            ax.plot(orr, yy, marker="D" if pooled else MK[ds], ms=7 if pooled else 5, color=COL[ds], mec="black" if pooled else COL[ds], zorder=3)
        ax.axvline(1, color="black", lw=0.8, ls="--"); ax.set_xscale("log"); ax.set_yticks(y); ax.set_yticklabels([r[1] for r in rows])
        lo_all = min(r[3] for r in rows if np.isfinite(r[3])); hi_all = max(r[4] for r in rows if np.isfinite(r[4]))
        ax.set_xlim(min(lo_all, 1) / 1.5, max(hi_all, 1) * 1.5)
        ticks = [t for t in (0.03, 0.1, 0.3, 1, 3, 10, 30) if ax.get_xlim()[0] <= t <= ax.get_xlim()[1]]
        ax.xaxis.set_major_locator(mt.FixedLocator(ticks)); ax.xaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.xaxis.set_minor_formatter(mt.NullFormatter()); ax.set_ylim(-0.7, n - 0.3)
        ax.set_xlabel("Depth-adjusted odds ratio (log scale)"); ax.spines[["top", "right"]].set_visible(False); ax.tick_params(axis="y", length=0)
        fig.text(x0 - 0.235 if L in "ACE" else x0 - 0.235, y0 + h + 0.012, L, fontsize=10, fontweight="bold", va="bottom")
        fig.text(x0 - 0.205, y0 + h + 0.012, tit, fontsize=8, va="bottom", fontweight="bold")
    # key / notes in the empty cell
    axk = fig.add_axes([0.52, 0.06, 0.46, 0.20]); axk.axis("off")
    h = [Line2D([], [], color=COL["Atlas"], marker="o", ls="-", label="Human Brain Cell Atlas"),
         Line2D([], [], color=COL["Ayhan"], marker="s", ls="-", label="Surgical dataset (Ayhan et al.)"),
         Line2D([], [], color=COL["Franjic"], marker="^", ls="-", label="Post-mortem dataset (Franjic et al.)"),
         Line2D([], [], color="black", marker="D", ls="", mfc="grey", label="Hartung\u2013Knapp pooled estimate"),
         Line2D([], [], color="black", ls="--", label="OR = 1")]
    axk.legend(handles=h, loc="upper left", frameon=False, fontsize=8, labelspacing=0.5)
    print(guardar(fig, "Figure1", dpi=600, tight=False))


# ------------------------------------------------------------------ heatmaps
EXCL = ["Dentate granule cells", "CA1-3 pyramidal neurons", "CA4 (CA3-like) neurons", "Deep-layer excitatory (CT/6b)", "Deep-layer excitatory (IT)",
        "Upper-layer excitatory (IT)", "Amygdala excitatory"]
NOTINT = {"Amygdala excitatory", "Deep-layer excitatory (CT/6b)", "Deep-layer excitatory (IT)", "Other", "Splatter neurons (diverse subcortical)", "Midbrain-derived inhibitory"}


def clase(c):
    if c in EXCL: return 0
    if "interneuron" in c.lower(): return 1
    return 2


SHORT = {"LAMP5-LHX6 / chandelier interneurons": "LAMP5-LHX6 interneurons", "Oligodendrocyte precursors (OPC)": "OPC"}


def heat(specs, name, width_mm, rowh=3.6, gap=11.0, labw=0.50):
    T = pd.read_csv(R / "TableS_cell_table_corr.csv")
    blocks = []
    for dis, th in specs:
        s = T[(T.Dissection == dis) & (T.n >= th)].copy(); s["cl"] = s["Cell type"].map(clase)
        s = s.sort_values(["cl", "n"], ascending=[True, False]); blocks.append((dis, s))
    tot = sum(rowh * len(s) + gap for _, s in blocks) + 30
    fig = plt.figure(figsize=(width_mm * MM, tot * MM)); ytop = tot - 4
    for dis, s in blocks:
        h = rowh * len(s); ytop -= gap + h
        ax = fig.add_axes([labw, ytop / tot, 0.40, h / tot])
        im = ax.imshow(s[GEN].values, aspect="auto", cmap="magma_r", vmin=0, vmax=100)
        labs = [f"{SHORT.get(c, c)} ({n:,})" + (" \u2020" if c in NOTINT else "") for c, n in zip(s["Cell type"], s.n)]
        ax.set_yticks(range(len(s))); ax.set_yticklabels(labs); ax.tick_params(length=2)
        for lab, c in zip(ax.get_yticklabels(), s["Cell type"]):
            if c in NOTINT:
                lab.set_color("#777777"); lab.set_style("italic")
        cls = s.cl.values
        for k in range(1, len(s)):
            if cls[k] != cls[k - 1]:
                ax.axhline(k - 0.5, color="white", lw=2.2)
        fk = GEN.index("FKBP5")
        ax.add_patch(plt.Rectangle((fk - 0.5, -0.5), 1, len(s), fill=False, ec="#0072B2", lw=1.3))
        ax.set_xticks(range(len(GEN))); ax.set_xticklabels(GEN, rotation=60, ha="right", style="italic") if blocks[-1][0] == dis else ax.set_xticks([])
        ax.set_title(dis, fontsize=8, weight="bold", loc="left", pad=2)
    cax = fig.add_axes([labw, 9.0 / tot, 0.40, 2.6 / tot])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_label("% of nuclei with \u2265 1 read (pooled across donors)")
    print(guardar(fig, name, dpi=600, tight=True))


def figs_heat():
    heat([("Hippocampus DG-CA4", 100), ("Hippocampus CA1", 100)], "Figure2", 150)
    heat([("DLPFC (A46)", 500), ("Amygdala BL", 500), ("Hypothalamus PVN/preoptic", 500), ("Parabrachial / LC region", 500)], "FigureS1", 200)


# ------------------------------------------------------------------ MR/GR
def fig3():
    t3 = pd.read_csv(AP / "Table3_corr_mrgr_cp10k.csv")
    regs = ["Hippocampus", "Prefrontal cortex", "Amygdala", "Hypothalamus", "Brainstem"]; short = ["HIP", "PFC", "AMY", "HTH", "BS"]
    mk = {"H18.30.002": ("^", "#0072B2", "Donor 3 (50 y)"), "H19.30.001": ("o", "#D55E00", "Donor 1 (42 y)"), "H19.30.002": ("s", "#009E73", "Donor 2 (29 y)")}
    fig = plt.figure(figsize=(190 * MM, 74 * MM))
    for xx, col, L, lab in ((0.07, "MR_GR_detection", "A", "MR/GR detection ratio"), (0.57, "MR_GR_cp10k", "B", "MR/GR pseudobulk count ratio")):
        ax = fig.add_axes([xx, 0.20, 0.40, 0.72])
        for j, (don, (m, c, nm)) in enumerate(mk.items()):
            ys = [float(t3[(t3.region == rg) & (t3.donor == don)][col].iloc[0]) for rg in regs]
            ax.plot(range(len(regs)), ys, color=c, lw=0.8, alpha=0.5, zorder=2)
            ax.scatter(range(len(regs)), ys, marker=m, color=c, s=30, zorder=3, label=nm)
        ax.axhline(1, color="0.5", lw=0.8, ls="--"); ax.set_yscale("log"); ax.set_xticks(range(len(regs))); ax.set_xticklabels(short)
        ticks = [0.8, 1, 1.5, 2, 3, 4, 6]; lo, hi = ax.get_ylim()
        ax.yaxis.set_major_locator(mt.FixedLocator([t for t in ticks if lo <= t <= hi] or ticks)); ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_formatter(mt.NullFormatter())
        ax.set_ylabel(lab + " (log scale)"); ax.spines[["top", "right"]].set_visible(False)
        fig.text(xx - 0.06, 0.97, L, fontsize=10, fontweight="bold", va="top")
        if L == "A":
            ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.45, 1.0), fontsize=8, handletextpad=0.3, labelspacing=0.3)
    print(guardar(fig, "Figure3", dpi=600, tight=False))


# ------------------------------------------------------------------ regional index
def pc1(Mx):
    Z = (Mx - Mx.mean(0)) / Mx.std(0)
    u, s, vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False)
    ind = u[:, 0] * s[0]
    return -ind if np.corrcoef(ind, Z[:, 0])[0, 1] < 0 else ind


def rres(y, x):
    ry, rx = rankdata(y), rankdata(x); X = np.c_[np.ones_like(rx), rx]
    return ry - X @ np.linalg.lstsq(X, ry, rcond=None)[0]


def fig4_s3():
    E2 = json.loads((H / "salidas" / "e2_parcial_SA.json").read_text(encoding="utf-8"))["MDD_GROSOR"]
    E6 = json.loads((H / "salidas" / "e6_indice_vs_pvalb.json").read_text(encoding="utf-8"))
    genes, M, _, _ = A.ahba()
    VIA = ["NR3C1", "FKBP5", "SGK1", "TSC22D3", "HSD11B1"]
    ind = pc1(M[:, [genes.index(g) for g in VIA]]); z = (ind - ind.mean()) / ind.std()
    E = A.enigma()["MDD_GROSOR"]; pv = M[:, genes.index("PVALB")]
    from scipy.stats import spearmanr
    assert abs(spearmanr(E, z)[0] - 0.60) < 0.01 and abs(spearmanr(z, pv)[0] - E6["PVALB"]["rho"]) < 1e-6
    vl = float(np.max(np.abs(z)))
    isL = np.array([r.endswith("_L") for r in A.REGIONES])
    fig = plt.figure(figsize=(190 * MM, 140 * MM))
    brain_row(fig, 0.03, 0.62, 0.96, 0.36, z, "RdBu_r", -vl, vl, cbar=("Cortisol-sensitivity index (z)", [-2, -1, 0, 1, 2], "Higher", "Lower"))
    fig.text(0.0, 0.995, "A", fontsize=10, fontweight="bold", va="top")
    from statsmodels.nonparametric.smoothers_lowess import lowess
    def sc(ax, x, y, xl, yl):
        for m, mk_, lb in ((isL, "o", "Left"), (~isL, "^", "Right")):
            ax.scatter(x[m], y[m], s=22, marker=mk_, c=BLUE, edgecolor="white", linewidth=0.4, label=lb, zorder=3)
        lo = lowess(y, x, frac=0.8); ax.plot(lo[:, 0], lo[:, 1], color=GREY, lw=1.2, ls="--", label="LOWESS (display only)", zorder=2)
        ax.set_xlabel(xl); ax.set_ylabel(yl); ax.spines[["top", "right"]].set_visible(False)
    axb = fig.add_axes([0.09, 0.09, 0.38, 0.40]); axc = fig.add_axes([0.60, 0.09, 0.38, 0.40])
    sc(axb, E, z, "Cortical thickness, adult MDD (Cohen's d)", "Cortisol-sensitivity index (z)")
    axb.text(0.98, 0.03, "\u03c1 = 0.60 (n = 68)\nSpin-test p = .003 (q = .009)\nVariogram-test p = .034 (q = .134)\nRandom gene sets p = .051",
             transform=axb.transAxes, va="bottom", ha="right", fontsize=8, linespacing=1.3, zorder=6)
    axb.set_ylim(-4.3, 3.0); axb.set_yticks([-2, -1, 0, 1, 2])
    axb.legend(loc="upper left", frameon=False, fontsize=8, handletextpad=0.3, borderaxespad=0.1, ncol=3, columnspacing=1.0)
    sc(axc, pv, z, "PVALB expression (AHBA, 0\u20131)", "Cortisol-sensitivity index (z)")
    axc.text(0.98, 0.03, f"\u03c1 = {E6['PVALB']['rho']:.2f} (n = 68)\nSpin-test p = .003", transform=axc.transAxes, va="bottom", ha="right", fontsize=8, linespacing=1.3,
             bbox=dict(facecolor="white", edgecolor="none", alpha=0.92, pad=1.5), zorder=6)
    fig.text(0.0, 0.54, "B", fontsize=10, fontweight="bold", va="top"); fig.text(0.51, 0.54, "C", fontsize=10, fontweight="bold", va="top")
    print(guardar(fig, "Figure4", dpi=600, tight=False))
    # S3: partial correlation
    SA = A.vector(A.tabla(Path(_os.path.join(DATA_DIR, "resultados/10_codigo/salidas/10_saaxis_dk.csv")))["SA_AXIS"])
    if A.spearman(SA, A.estado()["MIELINA"])[0] > 0:
        SA = -SA
    rm, ri = rres(E, SA), rres(ind, SA)
    fig = plt.figure(figsize=(90 * MM, 82 * MM)); ax = fig.add_axes([0.17, 0.16, 0.80, 0.80])
    for m, mk_, lb in ((isL, "o", "Left"), (~isL, "^", "Right")):
        ax.scatter(rm[m], ri[m], s=22, marker=mk_, c=BLUE, edgecolor="white", linewidth=0.4, label=lb, zorder=3)
    mm, bb = np.polyfit(rm, ri, 1); xs = np.linspace(rm.min(), rm.max(), 10); ax.plot(xs, mm * xs + bb, color=GREY, lw=1.2, ls="--", zorder=2)
    fp = lambda p: "< .001" if p < .001 else "= " + f"{p:.3f}".lstrip("0")
    ax.text(0.03, 0.97, f"partial \u03c1 = {E2['partial_rho']:.2f}\nSpin-test p {fp(E2['p_spin_indexresid'])} (q = {E2['q_spin_indexresid']:.3f})\nVariogram-test p {fp(E2['p_variogram_MDDresid'])} (q = {E2['q_variogram_MDDresid']:.3f})",
            transform=ax.transAxes, va="top", ha="left", fontsize=8, linespacing=1.3, bbox=dict(facecolor="white", edgecolor="none", alpha=0.92, pad=1.5), zorder=6)
    ax.set_xlabel("MDD thickness rank, S-A axis removed (residual)"); ax.set_ylabel("Index rank, S-A axis removed (residual)")
    ax.set_ylim(ax.get_ylim()[0], ax.get_ylim()[1] + 0.28 * (ax.get_ylim()[1] - ax.get_ylim()[0])); ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="lower right", frameon=False, fontsize=8)
    print(guardar(fig, "FigureS3", dpi=600, tight=False))


# ------------------------------------------------------------------ S2 slopegraph with Wilson CIs
def wilson(p, n, z=1.96):
    p = p / 100; d = 1 + z * z / n; c = p + z * z / (2 * n); w = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return 100 * (c - w) / d, 100 * (c + w) / d


def s2():
    t2 = pd.read_csv(AP / "Table2_corr.csv"); t2 = t2[t2.gene.isin(["NR3C1", "FKBP5"])]
    EN = {"Dentate granule cells vs CA1-3": ("Granule", "CA1-3"), "CA4/hilar neurons vs CA1-3": ("CA4 (CA3-like)", "CA1-3")}
    fig = plt.figure(figsize=(165 * MM, 100 * MM)); ax = fig.add_axes([0.08, 0.30, 0.90, 0.66])
    x = 0; ticks, labs = [], []
    for _, r in t2.iterrows():
        for k, don in enumerate(["H19.30.001", "H19.30.002"]):
            off = -0.11 + 0.22 * k
            for kind, (ya, yr, na, nr, col, mkr, dx) in {"crude": (r[f"{don}_a"], r[f"{don}_ref"], r[f"{don}_n_a"], r[f"{don}_n_ref"], GREY, "o", -0.03),
                                                           "matched": (r[f"{don}_matched_a"], r[f"{don}_matched_ref"], r[f"{don}_n_matched"], r[f"{don}_n_matched"], VERM, "s", 0.03)}.items():
                for xe, yv, nn in ((x + off + dx, ya, na), (x + 0.7 + off + dx, yr, nr)):
                    lo, hi = wilson(yv, nn); ax.plot([xe, xe], [lo, hi], color=col, lw=0.9, zorder=1)
                ax.plot([x + off + dx, x + 0.7 + off + dx], [ya, yr], "-", color=col, lw=0.9, zorder=2)
                ax.plot([x + off + dx, x + 0.7 + off + dx], [ya, yr], mkr, color=col, ms=4.5, mfc="white" if k else col, zorder=3)
        a, b = EN[r.contrast]
        ticks += [x, x + 0.7]; labs += [f"{a}\n{r.gene}", f"{b}\n{r.gene}"]; x += 1.8
    ax.set_xticks(ticks); ax.set_xticklabels(labs); ax.set_ylabel("% of nuclei with \u2265 1 read"); ax.set_ylim(0, 100); ax.spines[["top", "right"]].set_visible(False)
    h = [Line2D([], [], color=GREY, marker="o", label="Crude"), Line2D([], [], color=VERM, marker="s", label="Depth-matched within donor"),
         Line2D([], [], color="black", marker="o", mfc="black", ls="", label="Donor 1 (filled)"), Line2D([], [], color="black", marker="o", mfc="white", ls="", label="Donor 2 (open)")]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=4, frameon=False, fontsize=8, columnspacing=1.0)
    fig.text(0.08, 0.005, "Vertical lines: Wilson 95% intervals. CA4 (CA3-like), donor 1: n = 28 nuclei; crude and matched values coincide (the crude marker lies under the matched one).",
             fontsize=8, va="bottom", wrap=True)
    print(guardar(fig, "FigureS2", dpi=600, tight=False))


if __name__ == "__main__":
    fig1(); figs_heat(); fig3(); fig4_s3(); s2()
    (H / "salidas" / "f8_log.json").write_text(json.dumps(LOG, indent=1, default=float), encoding="utf-8")
