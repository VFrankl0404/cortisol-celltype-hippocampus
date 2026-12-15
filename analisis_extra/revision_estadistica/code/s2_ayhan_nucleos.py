"""Statistics review, project 03. Streams the Ayhan et al. 2021 count matrix (GSE160189, genes x cells CSV, already cached
locally by replicacion_ayhan.py) one gene row at a time, accumulating total UMIs and detected genes per nucleus and keeping
counts of the marker and cortisol genes. Donor = barcode prefix. Output: outputs/nucleos_ayhan.csv.gz"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))
import gzip, time
from pathlib import Path
import numpy as np, pandas as pd
F = Path(_os.path.join(DATA_DIR, "datos_proyectos/03_cortisol/ayhan2021/GSE160189_Hippo_Counts.csv.gz"))
OUT = Path(__file__).resolve().parents[1] / "outputs"
KEEP = ["PROX1", "SLC17A7", "SLC17A6", "GAD1", "GAD2", "AQP4", "GFAP", "MBP", "MOBP", "P2RY12", "CSF1R", "PDGFRA", "VCAN",
        "NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "HSD11B1", "CRHR1", "SNAP25", "PLP1", "MALAT1"]
t0 = time.time(); X = {}
with gzip.open(F, "rt") as f:
    cells = f.readline().rstrip("\n").split(",")[1:]
    n = len(cells); tot = np.zeros(n, np.int64); ng = np.zeros(n, np.int32); k = 0
    for line in f:
        g, rest = line.split(",", 1)
        v = np.fromstring(rest, sep=",", dtype=np.int32)
        tot += v; ng += v > 0; k += 1
        if g in KEEP: X[g] = v
        if k % 5000 == 0: print(k, f"{time.time()-t0:.0f}s", flush=True)
df = pd.DataFrame({"cell": cells, "donor": [c.split("_")[0] for c in cells], "umis": tot, "ngenes": ng})
for g in KEEP: df[g] = X.get(g, np.full(n, -1))
df.to_csv(OUT / "nucleos_ayhan.csv.gz", index=False, compression="gzip")
print("genes", k, "cells", n, "missing", [g for g in KEEP if g not in X], f"{time.time()-t0:.0f}s")
