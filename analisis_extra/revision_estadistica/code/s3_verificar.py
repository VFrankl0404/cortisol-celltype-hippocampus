"""Check that the re-extracted per-nucleus table reproduces the published numbers (Table 1, Table 2 within-donor, MR/GR)."""
import pandas as pd, numpy as np
from pathlib import Path
O = Path(__file__).resolve().parents[1] / "outputs"
d = pd.read_csv(O / "nucleos_siletti.csv.gz")
print(d.shape, d.memory_usage(deep=True).sum()/1e6, "MB")
h = d[d.dissection.isin(["hip_DG_CA4", "hip_CA1"])]
for lab in ["Granular del giro dentado", "Piramidal CA1-3", "Neurona de CA4 (hilio)", "Interneurona PV (PVALB+)", "Interneurona VIP+"]:
    s = h[h.label == lab]
    print(lab, len(s), {g: round(100*(s[g] > 0).mean(), 1) for g in ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3"]},
          s.groupby(["dissection", "donor"]).size().to_dict(), "medUMI", s.umis.median())
    for (di, do), ss in s.groupby(["dissection", "donor"]):
        print("   ", di, do, len(ss), {g: round(100*(ss[g] > 0).mean(), 1) for g in ["NR3C1", "FKBP5"]}, "samples", ss["sample"].nunique())
print(d.groupby("dissection").donor.unique())
