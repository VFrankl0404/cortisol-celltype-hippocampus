"""FINAL 15-dic, project 03 - Figures 1 and 2 redrawn for Biological Psychiatry (fonts 8 pt at 190 mm double-column width,
Okabe-Ito colours, no titles inside figure files). Same data and selection logic as the 21-Nov script
(<DATA_DIR>\\revision_franjic_2026-11-21\\03\\code\\f5_figuras_relabel.py, read only): cell table with
>= 30 nuclei per type x dissection (TableS_cell_table_corr.csv), Table2_corr.csv and Table3_corr_mrgr_cp10k.csv.
Change in Figure 1: two panels (A hippocampal dissections, types >= 100 nuclei; B four other dissections, types >= 300 nuclei) so
that labels are legible; every group remains in Supplementary Table S2. Output: ../figuras/Figure1|2.(tif|pdf|png)"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parents[1] / "figuras"
R = Path(_os.path.join(DATA_DIR, "revision_franjic_2026-11-21/03/outputs/figuras_relabel"))
S = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/03/estadistica/outputs"))
GEN = ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "HSD11B1", "CRHR1", "CRH"]
plt.rcParams.update({"font.family": "Arial", "font.size": 8})
T = pd.read_csv(R / "TableS_cell_table_corr.csv")


import figsave  # FASE 3: TIFF RGB without alpha, width check


def save(fig, name):
    figsave.save(fig, OUT, name)
    plt.close(fig)


# ---------------- Figure 1
pa = [("Hippocampus DG-CA4", 100), ("Hippocampus CA1", 100)]
pb = [("DLPFC (A46)", 500), ("Amygdala BL", 500), ("Hypothalamus PVN/preoptic", 500), ("Parabrachial / LC region", 500)]
# FASE 3: shorter labels so that panel B labels do not overlap panel A (abbreviations defined in the legend)
SHORT = {"LAMP5-LHX6 / chandelier interneurons": "LAMP5-LHX6 interneurons", "Oligodendrocyte precursors (OPC)": "OPC",
         "Splatter neurons (diverse subcortical)": "Splatter neurons", "Upper-layer excitatory (IT)": "Upper-layer IT excitatory",
         "Deep-layer excitatory (IT)": "Deep-layer IT excitatory", "Deep-layer excitatory (CT/6b)": "Deep-layer CT/6b excitatory",
         "Midbrain-derived inhibitory": "Midbrain-derived inhib."}
RH, GAP, TOP, BOT, FH = 0.15, 0.32, 0.35, 0.85, 7.6
fig = plt.figure(figsize=(7.0, FH))  # FASE 3: 7.0 in so that the cropped figure stays <= 190 mm
for spec, x0, L in ((pa, 0.28, "A"), (pb, 0.80, "B")):
    y = FH - TOP
    for j, (dis, th) in enumerate(spec):
        s = T[(T.Dissection == dis) & (T.n >= th)].sort_values("n", ascending=False)
        h = RH * len(s); y -= GAP + h
        ax = fig.add_axes([x0, y / FH, 0.18, h / FH])
        im = ax.imshow(s[GEN].values, aspect="auto", cmap="magma_r", vmin=0, vmax=100)
        ax.set_yticks(range(len(s))); ax.set_yticklabels([f"{SHORT.get(c, c)} ({n:,})" for c, n in zip(s["Cell type"], s.n)])
        ax.tick_params(length=2)
        if j == len(spec) - 1:
            ax.set_xticks(range(len(GEN))); ax.set_xticklabels(GEN, rotation=60, ha="right", style="italic")
        else:
            ax.set_xticks([])
        if j == 0:
            fig.text(0.0 if L == "A" else 0.53, (y + h + 0.45) / FH, L, weight="bold", fontsize=11)
        ax.set_title(dis, fontsize=8, weight="bold", loc="right", pad=2)
cax = fig.add_axes([0.30, 0.05 / FH, 0.4, 0.1 / FH])
cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_label("% of nuclei with ≥ 1 read")
save(fig, "Figure1")

# ---------------- Figure 2
VERM, GREY = "#D55E00", "#7f7f7f"
t2 = pd.read_csv(S / "Table2_corr.csv"); t2 = t2[t2.gene.isin(["NR3C1", "FKBP5"])]
t3 = pd.read_csv(S / "Table3_corr_mrgr_cp10k.csv")
EN = {"Dentate granule cells vs CA1-3": ("Granule", "CA1-3"), "CA4/hilar neurons vs CA1-3": ("CA4\n(CA3-like)", "CA1-3")}
fig = plt.figure(figsize=(7.0, 5.6))  # FASE 3: <= 190 mm
a1 = fig.add_axes([0.08, 0.56, 0.9, 0.40])
x = 0; ticks, labs = [], []
for _, r in t2.iterrows():
    for k, don in enumerate(["H19.30.001", "H19.30.002"]):
        off = -0.08 + 0.16 * k
        a1.plot([x + off, x + 0.6 + off], [r[f"{don}_a"], r[f"{don}_ref"]], "-o", color=GREY, ms=4, lw=1, mfc="white" if k else GREY)
        a1.plot([x + off, x + 0.6 + off], [r[f"{don}_matched_a"], r[f"{don}_matched_ref"]], "-s", color=VERM, ms=4, lw=1.4,
                mfc="white" if k else VERM)
    a, b = EN[r.contrast]
    ticks += [x, x + 0.6]; labs += [f"{a}\n{r.gene}", f"{b}\n{r.gene}"]; x += 1.6
a1.set_xticks(ticks); a1.set_xticklabels(labs); a1.set_ylabel("% of nuclei with ≥ 1 read"); a1.set_ylim(0, 100)
a1.spines[["top", "right"]].set_visible(False)
a1.legend(handles=[Line2D([], [], color=GREY, marker="o", label="Crude: donor 1 (filled), donor 2 (open)"),
                   Line2D([], [], color=VERM, marker="s", label="Depth-matched within donor")], frameon=False, loc="lower left")
a1.text(-0.07, 1.02, "A", transform=a1.transAxes, weight="bold", fontsize=11)
regs = ["Hippocampus", "Prefrontal cortex", "Amygdala", "Hypothalamus", "Brainstem"]; short = ["HIP", "PFC", "AMY", "HTH", "BS"]
mk = {"H18.30.002": "^", "H19.30.001": "o", "H19.30.002": "s"}
for ax, col, L, lab, xx in ((None, "MR_GR_detection", "B", "MR/GR detection ratio", 0.08),
                            (None, "MR_GR_cp10k", "C", "MR/GR pseudobulk count ratio", 0.58)):
    ax = fig.add_axes([xx, 0.07, 0.4, 0.36])
    for i, rg in enumerate(regs):
        for j, (don, m) in enumerate(mk.items()):
            v = t3[(t3.region == rg) & (t3.donor == don)][col]
            if len(v):
                ax.scatter(i - 0.12 + 0.12 * j, float(v.iloc[0]), marker=m, color="k", s=20, zorder=3)
    ax.axhline(1, color="0.6", lw=0.8, ls="--"); ax.set_xticks(range(len(regs))); ax.set_xticklabels(short)
    ax.set_ylabel(lab); ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.17, 1.03, L, transform=ax.transAxes, weight="bold", fontsize=11)
    if L == "B":
        ax.legend(handles=[Line2D([], [], ls="", marker=m, color="k", label=lbl) for m, lbl in
                           zip(mk.values(), ["Donor aged 50 y", "Donor aged 42 y", "Donor aged 29 y"])], frameon=False, loc="upper center", bbox_to_anchor=(0.55, 1.02))
save(fig, "Figure2")
print("ok")
