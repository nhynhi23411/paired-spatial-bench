"""Buoc 3: kiem bo Van Kleunen. Chay: .venv/Scripts/python -I scripts/audit_vankleunen.py"""
import hashlib, json, pathlib
import pandas as pd

root = pathlib.Path(__file__).resolve().parents[1]
d = root / "data" / "raw" / "vankleunen"
cells = pd.read_csv(d / "cell_table.csv")
tma = pd.read_csv(d / "tma_info.csv")
out = {}
out["sha256"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(d.iterdir())}
out["n_cells"], out["n_columns"] = cells.shape
out["n_fov"] = int(cells.fov_int.nunique())
out["n_tma_id_cells"] = int(cells.TMA_ID.nunique())
out["tma_rows"], out["tma_ids_unique"] = len(tma), int(tma["TMA ID"].nunique())
out["fov_per_tma_max"] = int(cells.groupby("TMA_ID").fov_int.nunique().max())
out["tma_per_fov_max"] = int(cells.groupby("fov_int").TMA_ID.nunique().max())
out["ids_cells_not_in_info"] = sorted(map(int, set(cells.TMA_ID) - set(tma["TMA ID"])))
out["ids_info_not_in_cells"] = sorted(map(int, set(tma["TMA ID"]) - set(cells.TMA_ID)))
out["included_counts"] = tma["Included"].value_counts().to_dict()
out["primary_recurrent"] = {f"{a}/{b}": int(n) for (a, b), n in tma.groupby(["Primary", "Recurrent"]).size().items()}
out["missing_cells"] = int(cells[["centroid-0", "centroid-1", "CellType", "TMA_ID"]].isna().sum().sum())
out["missing_info"] = tma.isna().sum()[lambda s: s > 0].to_dict()
out["duplicated_rows"] = int(cells.duplicated().sum())
out["duplicated_fov_label"] = int(cells.duplicated(["fov_int", "label"]).sum())
out["x_range"] = [float(cells["centroid-1"].min()), float(cells["centroid-1"].max())]
out["y_range"] = [float(cells["centroid-0"].min()), float(cells["centroid-0"].max())]
out["cell_types"] = cells.CellType.value_counts().to_dict()
(root / "results").mkdir(exist_ok=True)
txt = json.dumps(out, indent=1, default=int)
(root / "results" / "audit_vankleunen.json").write_text(txt, encoding="utf-8")
print(txt)
