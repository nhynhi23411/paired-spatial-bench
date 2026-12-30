"""Buoc 3: dem cap adnexa-omentum, kiem thieu, trung, don vi. Chay: .venv/Scripts/python -I scripts/audit_yeh.py"""
import pathlib
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

root = pathlib.Path(__file__).resolve().parents[1]
files = sorted((root / "data" / "processed").glob("ST_*.csv.gz"))
df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
df["immune"] = df["cell.types"].eq("TNK.cell")
df["tumour"] = df["cell.types"].eq("Malignant")
res = root / "results"

# don vi toa do: khoang cach toi lang gieng gan nhat, theo tung anh
rows = []
for (ds, s), g in df.groupby(["dataset", "samples"]):
    xy = g[["x", "y"]].to_numpy()
    nn = np.median(cKDTree(xy).query(xy, 2)[0][:, 1]) if len(g) > 1 else np.nan
    rows.append((ds, s, g.patients.iloc[0], g.sites.iloc[0], g.patients.nunique(dropna=False), g.sites.nunique(dropna=False),
                 len(g), int(g.tumour.sum()), int(g.immune.sum()), nn, np.ptp(xy[:, 0]), np.ptp(xy[:, 1])))
fov = pd.DataFrame(rows, columns="dataset sample patient site n_pat n_site n_cells n_tumour n_tnk nn_median x_span y_span".split())
fov["usable"] = (fov.n_tumour >= 100) & (fov.n_tnk >= 20)
fov.to_csv(res / "yeh_fov_qc.csv", index=False)
print(fov.groupby("dataset")[["nn_median", "x_span", "y_span", "n_cells"]].median().round(2))
print("anh co >1 benh nhan hoac >1 vi tri:", int(((fov.n_pat > 1) | (fov.n_site > 1)).sum()))
print("cell_id trung trong cung bo:", int(df.duplicated(["dataset", "cell_id"]).sum()))
print("thieu:", df[["patients", "sites", "x", "y", "cell.types"]].isna().sum().to_dict())

def pairs(f):
    t = f.dropna(subset=["patient", "site"]).groupby(["patient", "site"]).size().unstack(fill_value=0)
    if not {"Adnexa", "Omentum"} <= set(t.columns):
        return []
    return sorted(t.index[(t.Adnexa > 0) & (t.Omentum > 0)])

out = []
for ds, f in fov.groupby("dataset"):
    out.append((ds, f.patient.nunique(), len(pairs(f)), len(pairs(f[f.usable])), int(f.usable.sum()), len(f)))
summary = pd.DataFrame(out, columns="dataset patients pairs_any pairs_usable fov_usable fov_total".split())
summary.to_csv(res / "yeh_pairs_by_dataset.csv", index=False)
print(summary.to_string(index=False))
sets = {ds: set(pairs(f[f.usable])) for ds, f in fov.groupby("dataset")}
union = set().union(*sets.values())
print("benh nhan co cap dung duoc (trong cung mot bo), hop:", len(union))
print("cap dung duoc Discovery va Test1:", sorted(sets.get("ST_Discovery", set()) & sets.get("ST_Test1", set())))
print("cap bat ky (gop moi bo):", len(pairs(fov)))
p = df.dropna(subset=["patients"]).groupby("patients").dataset.nunique()
print("benh nhan xuat hien o >1 bo:", int((p > 1).sum()), "/", len(p))
