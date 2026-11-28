import os
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

try:
    from anndata.io import read_elem, sparse_dataset
except ImportError:
    from anndata.experimental import read_elem, sparse_dataset

SRC = "/Users/mac/Downloads/SEAAD_HIP_RNAseq_final-nuclei.2026-06-22 (1).h5ad"
OUTDIR = "/Users/mac/Downloads/seaad_pseudobulk"

# EDIT THIS after you see the printed Subclass list
CELL_TYPES = ["Astrocyte", "Sub-CA1", "Oligodendrocyte"]

SUBCLASS_COL = "Subclass"
DONOR_COL = "Donor ID"
META_COLS = ["Donor ID", "Overall AD neuropathological Change", "Braak", "Thal",
             "Cognitive Status", "APOE Genotype", "Sex", "Age at Death"]

os.makedirs(OUTDIR, exist_ok=True)
f = h5py.File(SRC, "r")

print("top-level keys:", list(f.keys()))
print("layers:", list(f["layers"].keys()) if "layers" in f else "NONE")

obs = read_elem(f["obs"])
var = read_elem(f["var"])
print("obs:", obs.shape, " var:", var.shape)
print("var columns:", list(var.columns))
print()
print("=== Subclass values ===")
print(obs[SUBCLASS_COL].value_counts().to_string())
print()

gene_names = pd.Index(var.index.astype(str))
for cand in ["gene_symbol", "gene_name", "feature_name", "Gene", "symbol"]:
    if cand in var.columns:
        gene_names = pd.Index(var[cand].astype(str).values)
        print("gene symbols taken from var column:", cand)
        break
print("gene name head:", list(gene_names[:5]))

source = f["layers"]["UMIs"] if ("layers" in f and "UMIs" in f["layers"]) else f["X"]
print("counts source:", source.name)
ds = sparse_dataset(source)

available = set(obs[SUBCLASS_COL].astype(str).unique())
for ct in CELL_TYPES:
    if ct not in available:
        near = [a for a in available if ct.lower() in a.lower() or a.lower() in ct.lower()]
        print(f"\n!! '{ct}' NOT FOUND. Close matches: {near if near else 'none'}")
        continue

    idx = np.where((obs[SUBCLASS_COL].astype(str) == ct).values)[0]
    donors = obs[DONOR_COL].astype(str).values[idx]
    uniq = np.sort(pd.unique(donors))
    codes = pd.Categorical(donors, categories=uniq).codes
    print(f"\n--- {ct}: {idx.size} nuclei, {len(uniq)} donors ---")

    qc = pd.Series(donors).value_counts().rename_axis("Donor ID").reset_index(name="n_nuclei")
    qc.to_csv(os.path.join(OUTDIR, f"nuclei_per_donor_{ct.replace('/', '_').replace(' ', '_')}.csv"), index=False)
    pb = np.zeros((len(uniq), len(gene_names)), dtype=np.float64)
    step = 5000
    for s in range(0, idx.size, step):
        block = ds[idx[s:s + step]]
        cb = codes[s:s + step]
        for c in np.unique(cb):
            pb[c] += np.asarray(block[cb == c].sum(axis=0)).ravel()
        print("   ", min(s + step, idx.size), "/", idx.size)

    mat = pd.DataFrame(np.rint(pb.T).astype(np.int64), index=gene_names, columns=uniq)
    mat = mat.groupby(level=0).sum()
    safe = ct.replace("/", "_").replace(" ", "_")
    path = os.path.join(OUTDIR, f"pseudobulk_{safe}.csv")
    mat.to_csv(path)
    print("   wrote", path, mat.shape, "max count:", int(mat.values.max()))

cols = [c for c in META_COLS if c in obs.columns]
meta = obs[cols].copy()
meta[DONOR_COL] = meta[DONOR_COL].astype(str)
meta = meta.drop_duplicates(subset=[DONOR_COL]).sort_values(DONOR_COL)
meta.to_csv(os.path.join(OUTDIR, "donor_metadata.csv"), index=False)
print("\nwrote donor_metadata.csv", meta.shape)

f.close()
print("DONE")