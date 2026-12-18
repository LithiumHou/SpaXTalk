"""Export one MOSTA Stereo-seq bin50 section to the SpaXtalk export layout.
Counts: layers['count'] (raw). Coordinates: obsm['spatial'] in bin50 units (1 unit = 25 um) -> um.
Annotation: obs['annotation'] (tissue/organ domains, as published)."""
import sys, os, json, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, scipy.io
H5, OUT, NAME = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
a = ad.read_h5ad(H5)
X = sp.csr_matrix(a.layers["count"]); d = X.data
assert np.allclose(d, np.round(d)), "count layer is not integer"
X.data = np.round(d).astype(np.int64)
xy = np.asarray(a.obsm["spatial"], dtype=float) * 25.0
genes = a.var_names.astype(str); assert not genes.duplicated().any()
cells = [f"{NAME}_{c}" for c in a.obs_names.astype(str)]
ann = a.obs["annotation"].astype(str).values
scipy.io.mmwrite(os.path.join(OUT, "exp_data.mtx"), X.T.tocoo(), field="integer")
open(os.path.join(OUT, "genes.txt"), "w").write("\n".join(genes) + "\n")
open(os.path.join(OUT, "cells.txt"), "w").write("\n".join(cells) + "\n")
pd.DataFrame({"cell": cells, "x": xy[:, 0], "y": xy[:, 1]}).to_csv(os.path.join(OUT, "meta.csv"), index=False)
pd.DataFrame({"cell": cells, "celltype0": ann}).to_csv(os.path.join(OUT, "celltypes.csv"), index=False)
json.dump({"sample": NAME, "disease": NAME.split("_")[0], "units": int(X.shape[0]), "genes": int(X.shape[1]), "bin_um": 25,
           "celltype0": pd.Series(ann).value_counts().to_dict()}, open(os.path.join(OUT, "qc.json"), "w"), indent=1)
print(NAME, X.shape, pd.Series(ann).value_counts().to_dict())
