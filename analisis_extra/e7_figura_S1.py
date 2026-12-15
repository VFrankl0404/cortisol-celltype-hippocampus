"""FASE 3 (15-dic) copy of revision_franjic_2026-11-21/03/code/f3_figura_S1.py (read only). Changes: 2 x 2 panels at 174 mm,
all text >= 8 pt, Okabe-Ito colours, panel C title states the pre-specified mapping, output to ../figuras/FigureS1 (RGB TIFF
600 dpi, PDF, PNG). Data and selection unchanged.
Project 03 - Supplementary Figure S1: donor-level depth-adjusted odds ratios for the main hippocampal contrasts in the three datasets
(Human Brain Cell Atlas, Ayhan 2021, Franjic 2022). Points: one donor/subject (atlas interneuron panel: one donor x hippocampal
dissection; no CI stored); bars: Wald 95% CI; diamonds: Hartung-Knapp random-effects pooled OR (Franjic and Ayhan; the atlas has 2
donors, so its pooled interval is not shown). Output: ../outputs/FigureS1_forest.png (300 dpi) and .pdf"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), ".."))
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd

O = Path(_os.path.join(DATA_DIR, "revision_franjic_2026-11-21/03/outputs"))  # inputs, read only
OUT = Path(__file__).resolve().parents[1] / "figuras"
import figsave
A = Path(_os.path.join(DATA_DIR, "revision_profunda_2026-11-17/03/estadistica/outputs"))
at = pd.read_csv(A / "TableS_hippocampal_models_corr.csv"); at = at[at.threshold_umis == 1]
ai = pd.read_csv(A / "TableS_interneuron_fkbp5_by_donor.csv"); ai = ai[ai.dissection.str.startswith("hip")]
ay = pd.read_csv(A / "TableS_ayhan_donor_level.csv"); ayj = json.load(open(A / "s6_ayhan.json"))
fr = pd.read_csv(O / "TableS_franjic_donor_level.csv"); fr = fr[(fr.design == "all hippocampal dissections") & (fr.threshold_umis == 1)]
fj = json.load(open(O / "f2_franjic.json"))["contrasts"]
DN = {"H19.30.001": 1, "H19.30.002": 2, "H18.30.002": 3}  # numbering as in the manuscript
COL = {"Atlas": "#0072B2", "Ayhan": "#E69F00", "Franjic": "#009E73"}
plt.rcParams.update({"font.family": "Arial", "font.size": 8})
PAN = [("A  FKBP5: granule vs CA1-3", "FKBP5", "granule vs CA1-3", "granule vs CA/hilar", "granule vs CA1-3"),
       ("B  NR3C1: granule vs CA1-3", "NR3C1", "granule vs CA1-3", "granule vs CA/hilar", "granule vs CA1-3"),
       ("C  FKBP5: CA4 (atlas) or mossy\ncells (post-mortem) vs CA1-3", "FKBP5", "CA4 vs CA1-3", None, "mossy (CA4/hilar) vs CA1-3"),
       ("D  FKBP5: interneurons vs\nexcitatory neurons", "FKBP5", None, "interneurons vs excitatory", "interneurons vs excitatory")]
fig, axs = plt.subplots(2, 2, figsize=(6.6, 8.2), sharey=False)
for ax, (tit, g, ca, cy, cf) in zip(axs.ravel(), PAN):
    rows = []
    if ca:
        s = at[(at.gene == g) & (at.contrast.str.startswith(ca.split(" vs")[0]))]
        for i, r in enumerate(s.itertuples(), 1):
            rows.append(("Atlas", f"Atlas donor {i}", r.adj_OR, r.adj_OR_lo, r.adj_OR_hi))
    else:
        for r in ai.itertuples():
            rows.append(("Atlas", f"Atlas donor {DN[r.donor]}, {r.dissection.replace('hip_', '').replace('_', '-')}", r.adj_OR, np.nan, np.nan))
    if cy:
        s = ay[(ay.gene == g) & (ay.contrast == cy)]
        for r in s.itertuples():
            rows.append(("Ayhan", f"Surgical subject {r.donor}", r.adj_OR, r.adj_OR_lo, r.adj_OR_hi))
        p = ayj["contrasts"][f"{cy} | {g}"]["depth_adjusted"]
        rows.append(("Ayhan", "Surgical pooled (HK)", p["RE_HK_OR"], *p["RE_HK_CI"]))
    s = fr[(fr.gene == g) & (fr.contrast == cf)]
    for r in s.itertuples():
        rows.append(("Franjic", f"Post-mortem {r.donor}", r.adj_OR, r.adj_OR_lo, r.adj_OR_hi))
    p = fj[f"all hippocampal dissections | thr1 | {cf} | {g}"]
    rows.append(("Franjic", "Post-mortem pooled (HK)", p["RE_HK_OR"], *p["RE_HK_CI"]))
    y = np.arange(len(rows))[::-1]
    for yy, (ds, lab, orr, lo, hi) in zip(y, rows):
        pooled = "pooled" in lab
        if np.isfinite(lo):
            ax.plot([lo, hi], [yy, yy], color=COL[ds], lw=2.2 if pooled else 1.2)
        ax.plot(orr, yy, marker="D" if pooled else "o", ms=8 if pooled else 5, color=COL[ds], mec="black" if pooled else COL[ds])
    ax.axvline(1, color="black", lw=0.8, ls="--")
    ax.set_xscale("log"); ax.set_yticks(y); ax.set_yticklabels([r[1] for r in rows], fontsize=8)
    ax.set_title(tit, fontsize=8.5, loc="left", weight="bold"); ax.set_xlabel("Depth-adjusted odds ratio (log scale)", fontsize=8)
    ax.tick_params(axis="x", labelsize=8)
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.03, 0.1, 0.3, 1, 3, 10, 30]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
LBL = {"Atlas": "Human Brain Cell Atlas", "Ayhan": "Surgical (Ayhan et al. 2021)", "Franjic": "Post-mortem (Franjic et al. 2022)"}
handles = [plt.Line2D([], [], color=c, marker="o", ls="", label=LBL[k]) for k, c in COL.items()]
fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=8)
fig.tight_layout(rect=(0, 0.04, 1, 1))
figsave.save(fig, OUT, "FigureS1")
print("ok")
