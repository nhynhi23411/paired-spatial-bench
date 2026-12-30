"""Chay benchmark. Thu:  .venv/Scripts/python scripts/bench_run.py --reps 1 --seed 999 --tag dev
Lan chinh (chi sau khi PI duyet): --reps 200 --seed 20270101 --tag main"""
import argparse
import os
import pathlib
import subprocess
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon

import cad
from bench_sim import H, N_PAIRS, SCENARIOS, W, make_image, new_patient

ROOT = pathlib.Path(__file__).resolve().parents[1]
RSCRIPT = pathlib.Path(os.environ["LOCALAPPDATA"]) / "Programs/R/R-4.6.2/bin/Rscript.exe"
TOOLS = "spicyR,panoramic,spatialFDA,SpaceANOVA:homogeneous"  # inhomogeneous: ~420 s/bo, xem 06_Design.md


def simple_metrics(images, rng):
    """Cac tom tat tu cai: hieu theo cap, Wilcoxon."""
    diffs = []
    for pair in images:
        vals = []
        for xy, target, tumour in pair:
            window = (np.zeros(2), np.array([W, H]))
            prof = cad.image_profile(xy, target, tumour, rng, window=window)
            strom = cad.stroma_profile(xy, target, tumour, window=window)
            v = {}
            if prof is not None:
                v.update({k: prof[k] for k in ("mean_raw", "mean_adj", "rel_mean")})
            if strom is not None:
                v["inf_ratio"] = strom["inf_ratio"]
            if target.any() and tumour.any():
                v["min_dist"] = float(cKDTree(xy[target]).query(xy[tumour])[0].mean())
            vals.append(v)
        diffs.append({k: vals[1][k] - vals[0][k] for k in vals[0].keys() & vals[1].keys()})
    df = pd.DataFrame(diffs)
    rows = []
    for metric in df.columns:
        x = df[metric].dropna().to_numpy()
        p = wilcoxon(x).pvalue if len(x) and np.any(x != 0) else 1.0
        rows.append(dict(tool="simple", mode=metric, p=p, error="", n_pairs=len(x)))
    return rows


def run_one(job):
    scen, rep, seed, out, tools = job
    done = out / f"{scen}_{rep:04d}.res.csv"
    if done.exists():
        return
    rng = np.random.default_rng([seed, list(SCENARIOS).index(scen), rep])
    images, frames = [], []
    for p in range(N_PAIRS):
        patient = new_patient(rng)
        pair = [make_image(rng, SCENARIOS[scen], om, patient) for om in (False, True)]
        images.append(pair)
        for (xy, target, tumour), site in zip(pair, ("Adnexa", "Omentum")):
            frames.append(pd.DataFrame(dict(
                Group=site, ID=f"P{p:02d}", imageID=f"P{p:02d}_{site}",
                cellType=np.where(tumour, "Tumor", np.where(target, "T", "Other")),
                x=xy[:, 0].round(3), y=xy[:, 1].round(3))))
    # simple_metrics dung rng sau khi sinh du lieu, bo qua khong doi du lieu
    rows = [] if os.environ.get("BENCH_NO_SIMPLE") else simple_metrics(images, rng)
    csv = out / f"{scen}_{rep:04d}.csv"
    pd.concat(frames).to_csv(csv, index=False)
    r_out = csv.with_suffix("").with_suffix(".out.csv")
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    limit = float(os.environ.get("BENCH_TIMEOUT") or 0) or None
    text = run_r(tools, csv, env, limit)
    if text is None:
        # treo: chay rieng tung che do de chi mat che do bi treo (06_Design.md muc 8.3)
        for spec in tools.split(","):
            r_out.unlink(missing_ok=True)
            text = run_r(spec, csv, env, limit)
            if r_out.exists():
                rows += pd.read_csv(r_out, keep_default_na=False, na_values=["NA"]).to_dict("records")
            else:
                tool, mode = spec.split(":")
                err = f"qua gio {limit:.0f}s" if text is None else "R loi"
                print(err, scen, rep, spec)
                rows.append(dict(tool=tool, mode=mode, p=np.nan, error=err))
    elif not r_out.exists():
        (out / f"{scen}_{rep:04d}.log").write_text(text, encoding="utf-8")
        print("R loi:", scen, rep)
        return
    else:
        rows += pd.read_csv(r_out, keep_default_na=False, na_values=["NA"]).to_dict("records")
    pd.DataFrame(rows).assign(scenario=scen, rep=rep, seed=seed).to_csv(done, index=False)
    csv.unlink()
    r_out.unlink(missing_ok=True)


def run_r(tools, csv, env, limit):
    """Chay bench_tools.R. Tra ve None neu qua gio (da diet ca cay tien trinh)."""
    proc = subprocess.Popen([str(RSCRIPT), str(ROOT / "scripts" / "bench_tools.R"), tools, csv.as_posix()],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, errors="replace", env=env)
    try:
        stdout, stderr = proc.communicate(timeout=limit)
    except subprocess.TimeoutExpired:
        subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)], capture_output=True)
        proc.communicate()
        return None
    return stdout + stderr


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=1)
    ap.add_argument("--seed", type=int, default=999)
    ap.add_argument("--tag", default="dev")
    ap.add_argument("--tools", default=TOOLS)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--scenarios", nargs="*", default=list(SCENARIOS))
    a = ap.parse_args()
    out = ROOT / "data" / "bench" / a.tag
    out.mkdir(parents=True, exist_ok=True)
    jobs = [(s, r, a.seed, out, a.tools) for r in range(a.reps) for s in a.scenarios]
    with ThreadPoolExecutor(a.workers) as ex:
        list(ex.map(run_one, jobs))
    res = pd.concat([pd.read_csv(f) for f in sorted(out.glob("*.res.csv"))], ignore_index=True)
    res.to_csv(ROOT / "results" / f"bench_{a.tag}_raw.csv.gz", index=False)
    summ = res.assign(reject=(res.p < 0.05).where(res.p.notna())).groupby(["tool", "mode", "scenario"]).agg(
        reject=("reject", "mean"), n=("p", "count"), runs=("p", "size"), seconds=("seconds", "mean")).reset_index()
    summ.to_csv(ROOT / "results" / f"bench_{a.tag}_summary.csv", index=False)
    print(summ.pivot_table(index=["tool", "mode"], columns="scenario", values="reject").round(2).T.to_string())
    bad = res[res.p.isna()]
    print("so lan khong ra p:", len(bad))
    if len(bad):
        print(bad.groupby(["tool", "mode"]).error.first().to_string())
