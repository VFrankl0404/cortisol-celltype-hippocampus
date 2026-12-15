"""Project 03 — Figure 2 after peer review: donor-level hippocampal contrasts (raw per donor and UMI-matched) and neuronal MR/GR
ratio per donor and region. Input: salidas/siletti_donor_level.json (revision_donantes.py)."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

AQUI = Path(__file__).parent
FIG = AQUI.parent / "03_figuras"
D = json.loads((AQUI / "salidas" / "siletti_donor_level.json").read_text(encoding="utf-8"))
EN = {"Granular del giro dentado": "Granule", "Piramidal CA1-3": "CA1-3", "Neurona de CA4 (hilio)": "CA4/hilar"}

fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.6), gridspec_kw={"width_ratios": [1.4, 1]})
x = 0; ticks, labs = [], []
for c in D["contrasts"]:
    if c["set"] != "hip":
        continue
    for i, d in enumerate(c["donors"]):
        a1.plot([x, x + 0.6], [d["pct_a"], d["pct_b"]], "-o", color="0.55", ms=4, lw=1)
    a1.plot([x, x + 0.6], [c["pct_a_matched"], c["pct_b_matched"]], "-s", color="#c0392b", ms=5, lw=1.6)
    ticks += [x, x + 0.6]; labs += [f"{EN[c['a']]}\n{c['gene']}", f"{EN[c['b']]}\n{c['gene']}"]
    x += 1.6
a1.set_xticks(ticks); a1.set_xticklabels(labs, fontsize=6.5); a1.set_ylabel("% nuclei with ≥ 1 read")
a1.set_title("A  Hippocampal contrasts: per donor (grey) and UMI-matched (red)", fontsize=8.5, loc="left")
a1.spines[["top", "right"]].set_visible(False)
regs = ["Hippocampus", "Prefrontal cortex", "Amygdala", "Hypothalamus", "Brainstem"]
for i, r in enumerate(regs):
    v = [m["mr_gr"] for m in D["mr_gr_donor"] if m["region"] == r]
    a2.scatter([i] * len(v), v, color="k", s=18, zorder=3)
a2.axhline(1, color="0.7", lw=0.8, ls="--")
a2.set_xticks(range(len(regs))); a2.set_xticklabels(regs, rotation=25, fontsize=7); a2.set_ylabel("Neuronal MR/GR ratio")
a2.set_title("B  MR/GR ratio per donor", fontsize=8.5, loc="left"); a2.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(FIG / "fig2_donantes.png", dpi=300, bbox_inches="tight"); fig.savefig(FIG / "fig2_donantes.svg", bbox_inches="tight")
print("ok")
