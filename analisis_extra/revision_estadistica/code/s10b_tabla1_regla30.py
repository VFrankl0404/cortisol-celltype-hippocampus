"""Table 1 with corrected labels, reproducing the published pooling rule (analisis_03.py: a type enters the hippocampal pool
from a dissection only if it has >= 30 nuclei there). Also VIP/PV FKBP5 per donor x dissection. Output: outputs/Table1_corr_rule30.csv"""
from pathlib import Path
import numpy as np, pandas as pd
O = Path(__file__).resolve().parents[1] / "outputs"
d = pd.read_csv(O / "nucleos_siletti_corr.csv.gz", usecols=["dissection", "donor", "label", "label_orig", "umis", "NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "CRHR1"])
H = d[d.dissection.isin(["hip_DG_CA4", "hip_CA1"])]
def wilson(k, n, z=1.96):
    p = k/n; dd = 1+z*z/n; c = (p+z*z/(2*n))/dd; h = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/dd; return 100*(c-h), 100*(c+h)
EN = {"Granular del giro dentado": "Dentate granule cells", "Piramidal CA1-3": "CA1-3 pyramidal neurons", "Neurona de CA4 (hilio)": "CA4/hilar neurons",
      "Interneurona SST+": "SST interneurons", "Interneurona PV (PVALB+)": "PV interneurons", "Interneurona MGE": "MGE interneurons",
      "Interneurona VIP+": "VIP interneurons", "Interneurona CGE": "CGE interneurons", "Interneurona LAMP5+": "LAMP5 interneurons",
      "Interneurona LAMP5-LHX6 / candelabro": "LAMP5-LHX6 / chandelier interneurons"}
rows = []
for col, tag in (("label", "corrected"), ("label_orig", "original")):
    for l, en in EN.items():
        parts = [s for _, s in H[H[col] == l].groupby("dissection") if len(s) >= 30]
        s = pd.concat(parts); r = {"labels": tag, "cell_type": en, "nuclei": len(s)}
        for g in ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "CRHR1"]:
            k = int((s[g] > 0).sum()); lo, hi = wilson(k, len(s)); r[g] = f"{100*k/len(s):.1f} ({lo:.1f}-{hi:.1f})"
        rows.append(r)
t = pd.DataFrame(rows); t.to_csv(O / "Table1_corr_rule30.csv", index=False); print(t.to_string())
for l in ("Interneurona VIP+", "Interneurona PV (PVALB+)"):
    for (di, do), s in H[H.label == l].groupby(["dissection", "donor"]):
        print(l, di, do, len(s), round(100*(s.FKBP5 > 0).mean(), 1), round(100*(s.NR3C1 > 0).mean(), 1))
