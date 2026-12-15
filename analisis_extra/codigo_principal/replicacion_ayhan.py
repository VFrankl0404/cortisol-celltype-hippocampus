"""Independent replication of the hippocampal cell-type profile with Ayhan et al. 2021 (GEO GSE160189, 131k nuclei).
Streams the gene × cell count matrix, keeps marker and cortisol-pathway genes, assigns nuclei to classes with marker rules and
computes the percentage of nuclei expressing each gene (≥1 UMI). Output: salidas/03_ayhan_replication.json"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../.."))

import gzip
import json
from pathlib import Path

import numpy as np

AQUI = Path(__file__).parent
F = Path(DATA_DIR) / "datos_proyectos" / "03_cortisol" / "ayhan2021" / "GSE160189_Hippo_Counts.csv.gz"
MARCADORES = ["PROX1", "SLC17A7", "SLC17A6", "GAD1", "GAD2", "AQP4", "GFAP", "MBP", "PLP1", "MOBP", "P2RY12", "CSF1R", "PDGFRA", "VCAN",
              "CALB2", "CNR1"]
CORTISOL = ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "HSD11B1", "CRHR1", "CRHR2", "CRHBP"]


def main():
    keep = set(MARCADORES + CORTISOL)
    X = {}
    with gzip.open(F, "rt") as f:
        celdas = f.readline().rstrip("\n").split(",")[1:]
        for linea in f:
            g, resto = linea.split(",", 1)
            if g in keep:
                X[g] = np.fromstring(resto, sep=",", dtype=np.int32)
    n = len(celdas)
    from collections import defaultdict
    pos = defaultdict(lambda: np.zeros(len(celdas), bool), {g: X[g] > 0 for g in X})
    print("missing genes:", sorted(keep - set(X)))
    neur = pos["GAD1"] | pos["GAD2"] | pos["SLC17A7"] | pos["SLC17A6"]
    clase = np.full(n, "Other", dtype=object)
    clase[(pos["MBP"] | pos["MOBP"]) & ~neur] = "Oligodendrocytes"  # PLP1 absent from this matrix
    clase[(pos["AQP4"] | pos["GFAP"]) & ~neur] = "Astrocytes"
    clase[(pos["P2RY12"] | pos["CSF1R"]) & ~neur] = "Microglia"
    clase[pos["PDGFRA"] & pos["VCAN"] & ~neur] = "OPC"
    clase[(pos["GAD1"] | pos["GAD2"])] = "Interneurons"
    exc = (pos["SLC17A7"] | pos["SLC17A6"]) & ~(pos["GAD1"] | pos["GAD2"])
    clase[exc & pos["PROX1"]] = "Dentate granule cells"
    clase[exc & ~pos["PROX1"]] = "CA/hilar excitatory neurons"
    res = {"n_nuclei": n, "classes": {}, "missing_genes": sorted(keep - set(X))}
    for c in np.unique(clase):
        m = clase == c
        res["classes"][c] = {"n": int(m.sum()), **{g: float(100 * pos[g][m].mean()) for g in CORTISOL if g in pos}}
    from scipy.stats import norm
    a, b = clase == "Dentate granule cells", clase == "CA/hilar excitatory neurons"
    comp = {}
    for g in ("NR3C1", "FKBP5", "NR3C2"):
        k1, n1, k2, n2 = pos[g][a].sum(), a.sum(), pos[g][b].sum(), b.sum()
        p = (k1 + k2) / (n1 + n2); se = np.sqrt(p * (1 - p) * (1 / n1 + 1 / n2)); z = (k1 / n1 - k2 / n2) / se
        comp[g] = {"pct_granule": float(100 * k1 / n1), "pct_CA": float(100 * k2 / n2), "z": float(z), "p": float(2 * norm.sf(abs(z)))}
    res["granule_vs_CA"] = comp
    (AQUI / "salidas" / "03_ayhan_replication.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1)[:2500])


if __name__ == "__main__":
    main()
