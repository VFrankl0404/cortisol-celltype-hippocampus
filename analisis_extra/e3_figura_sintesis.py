"""FINAL 15-dic, project 03 - Figure 4 (synthesis schematic for the Discussion). Okabe-Ito colour-blind-safe palette; all numbers
are copied from the manuscript results (atlas, post-mortem and surgical datasets; pseudobulk from e1).
FASE 3: no title inside the file (Biol Psychiatry: titles in the legend), all text >= 8 pt at 178 mm, rho -> ρ, NR3C1 wording
(deficit reversed after depth adjustment), CA3 labelled exploratory, a testable prediction in the 'use' box, RGB TIFF without alpha.
Output: ../figuras/Figure4.(tif|pdf|png)"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import figsave

OUT = Path(__file__).resolve().parents[1] / "figuras"; OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "Arial", "font.size": 8})
BLUE, ORANGE, GREEN, SKY, VERM = "#0072B2", "#E69F00", "#009E73", "#56B4E9", "#D55E00"
fig, ax = plt.subplots(figsize=(7.0, 4.5)); ax.set_xlim(0, 100); ax.set_ylim(0, 70); ax.axis("off")
fig.subplots_adjust(0, 0, 1, 1)


def box(x, y, w, h, title, lines, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=col + "22", ec=col, lw=1.2))
    ax.text(x + 1.0, y + h - 1.2, title, weight="bold", va="top", fontsize=8.5)
    ax.text(x + 1.0, y + h - 4.6, "\n".join(lines), va="top", fontsize=8, linespacing=1.25)


def arrow(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=9, lw=1.0, color="black"))


box(0.8, 36, 31, 33, "1  Reference atlas",
    ["Human Brain Cell Atlas", "3 men, 29–50 years", "16 dissections, 305 groups", "Within-donor, depth-adjusted",
     "Granule > CA1-3 FKBP5:", "  OR 5.7 and 11.5 (2/2)", "CA4 (CA3-like) > CA1-3:", "  OR 4.3 and 2.9 (2/2)",
     "Interneurons < excitatory:", "  27/27 strata (3 donors)", "MR/GR: HIP > PFC (3/3)"], BLUE)
box(34.5, 36, 31, 33, "2  Post-mortem replication",
    ["Franjic et al.: 6 donors", "Granule > CA1-3 FKBP5:", "  OR 2.49 (6/6)", "  pseudobulk 1.7-fold (6/6)",
     "Granule NR3C1 (depth-adj.):", "  OR 2.65 (6/6)", "Interneurons < excitatory:", "  OR 0.10 (6/6)",
     "  pseudobulk 4.8-fold lower", "Exploratory: CA3 > CA1 (4/4)", "Mossy cells: low FKBP5"], GREEN)
box(68.2, 36, 31, 33, "3  Surgical replication",
    ["Ayhan et al.: 5 people", "  with epilepsy (3 women)", "Granule > CA/hilar FKBP5:", "  detection OR 1.21 (5/5)",
     "  pseudobulk: none (2/5)", "Interneuron deficit:", "  small by detection,", "  absent in pseudobulk",
     "Lower depth, coarser", "  cell classes"], ORANGE)
arrow(32.2, 52, 34.1, 52); arrow(65.9, 52, 67.8, 52)
box(0.8, 1, 48.5, 25, "Consistent cellular result",
    ["FKBP5, the GR-induced brake on GR sensitivity,", "is detected in most hippocampal excitatory",
     "neurons, more often in dentate granule cells", "(and, exploratory, CA3-like neurons) than in",
     "CA1-3 neurons, and rarely in interneurons.", "Granule NR3C1 is equal or higher after depth",
     "adjustment. Transcripts in donors without", "depression, not protein or disease."], VERM)
box(51.2, 1, 48, 25, "Secondary regional analysis and use",
    ["Allen index vs ENIGMA adult MDD thinning:", "ρ = 0.60 (spin); not robust to variogram",
     "nulls; collinear with PVALB (ρ = 0.95).", "Testable prediction: in snRNA-seq after",
     "glucocorticoid exposure or in patients,", "FKBP5 induction should be greatest in", "granule and CA3 neurons, not interneurons."], SKY)
arrow(16, 35.4, 16, 26.6); arrow(50, 35.4, 34, 26.6)
figsave.save(fig, OUT, "Figure4")
print("ok")
