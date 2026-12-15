"""Statistics review, project 03. Extracts a per-nucleus table (dissection, donor, sample/library, supercluster, cell type
label exactly as in web_build/procesar_siletti.py, total UMIs, total genes, % mito, and raw counts of the cortisol genes and
ambient-RNA marker genes) from the cached Human Brain Cell Atlas h5ad files. Reads the sparse matrix in 2,000-row chunks
(read-only, low RAM). Output: outputs/nucleos_siletti.csv.gz"""
import os as _os  # repository configuration: DATA_DIR = folder with the downloaded inputs (see README, "Configuration")
DATA_DIR = _os.environ.get("DATA_DIR", _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../..", "data_external")))
REPO_DIR = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "../../.."))
import sys, time
from pathlib import Path
import numpy as np, pandas as pd, h5py, anndata as ad
RAIZ = Path(DATA_DIR)
sys.path.insert(0, str(RAIZ / "web_build"))
import procesar_siletti as PS  # labels and marker lists of the original pipeline (read-only import)
OUT = Path(__file__).resolve().parents[1] / "outputs"
CORT = ["NR3C1", "NR3C2", "FKBP5", "SGK1", "TSC22D3", "HSD11B1", "CRHR1"]
AMB = ["SNAP25", "PLP1", "MBP", "PROX1", "MALAT1"]
LAB = ["PVALB", "SST", "VIP", "LAMP5", "TAC1", "PENK", "TPH2", "DBH", "TH", "SLC6A3", "CHAT", "CRH"]
GENES = list(dict.fromkeys(CORT + AMB + LAB))
DIS = ["hip_DG_CA4", "hip_CA1", "pfc_A46", "pfc_A25", "acc_A24", "amy_BL", "amy_CEN", "amy_CMN", "hth_PVN_MPN", "hth_tuberal",
       "pons_DTg_LC", "pons_PB", "pag_DR", "bnst", "nac", "th_MD"]
partes = []
for clave in DIS:
    t0 = time.time(); ruta = RAIZ / "atlas" / "siletti2023" / f"{clave}.h5ad"
    a = ad.read_h5ad(ruta, backed="r")
    nombres = a.var["feature_name"].astype(str).tolist()
    obs = a.obs[["donor_id", "sample_id", "supercluster_term", "total_UMIs", "total_genes", "fraction_mitochondrial"]].copy()
    a.file.close()
    col = {g: i for i, g in enumerate(nombres)}
    genes = [g for g in GENES if g in col]; idx = np.array([col[g] for g in genes]); pos = {c: k for k, c in enumerate(idx)}
    n = len(obs); M = np.zeros((n, len(genes)), np.int32)
    with h5py.File(ruta, "r") as f:
        X = f["X"]; indptr = X["indptr"][()]
        for s in range(0, n, 2000):
            e = min(n, s + 2000); p0, p1 = indptr[s], indptr[e]
            ind = X["indices"][p0:p1]; dat = X["data"][p0:p1]
            keep = np.isin(ind, idx)
            if keep.any():
                rows = np.searchsorted(indptr[s:e + 1] - p0, np.nonzero(keep)[0], side="right") - 1 + s
                cols = np.array([pos[c] for c in ind[keep]])
                M[rows, cols] = np.rint(dat[keep]).astype(np.int32)
    import scipy.sparse as sp
    lab = PS.tipos_celulares(obs["supercluster_term"].astype(str).to_numpy(), sp.csr_matrix(M), genes)
    df = pd.DataFrame(M, columns=genes)
    for g in GENES:
        if g not in df: df[g] = -1
    df.insert(0, "dissection", clave); df.insert(1, "donor", obs["donor_id"].astype(str).to_numpy())
    df.insert(2, "sample", obs["sample_id"].astype(str).to_numpy()); df.insert(3, "supercluster", obs["supercluster_term"].astype(str).to_numpy())
    df.insert(4, "label", lab); df.insert(5, "umis", obs["total_UMIs"].to_numpy()); df.insert(6, "ngenes", obs["total_genes"].to_numpy())
    df.insert(7, "mito", obs["fraction_mitochondrial"].to_numpy().astype(np.float32))
    partes.append(df[["dissection", "donor", "sample", "supercluster", "label", "umis", "ngenes", "mito"] + GENES])
    print(clave, n, "nuclei", f"{time.time()-t0:.0f}s", flush=True)
pd.concat(partes, ignore_index=True).to_csv(OUT / "nucleos_siletti.csv.gz", index=False, compression="gzip")
print("done")
