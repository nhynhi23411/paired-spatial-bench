"""Tong hop lan chinh theo quy tac da khoa trong 06_Design.md muc 4.
Dung:  .venv/Scripts/python scripts/bench_report.py main"""
import pathlib
import sys

import pandas as pd
from wilson import wilson

ROOT = pathlib.Path(__file__).resolve().parents[1]
ALPHA, CONTROL, POWER, FAIL = 0.05, 0.08, 0.80, 0.05


def main(tag):
    from bench_sim import ALT, NULL
    res = pd.read_csv(ROOT / "results" / f"bench_{tag}_raw.csv.gz")
    rows = []
    for (tool, mode, scen), g in res.groupby(["tool", "mode", "scenario"]):
        n = int(g.p.notna().sum())
        k = int((g.p < ALPHA).sum())
        lo, hi = wilson(k, n)
        rows.append(dict(tool=tool, mode=mode, scenario=scen, kind="null" if scen in NULL else "effect",
                         rejected=k, n=n, no_p=len(g) - n, rate=k / n if n else float("nan"),
                         ci_low=lo, ci_high=hi, not_runnable=(len(g) - n) / len(g) > FAIL))
    t = pd.DataFrame(rows)
    t.to_csv(ROOT / "results" / f"bench_{tag}_cells.csv", index=False, float_format="%.4f")

    wide = t.pivot(index=["tool", "mode"], columns="scenario", values="rate")
    summary = []
    for key, r in wide.iterrows():
        controlled = [s for s in NULL if r[s] <= CONTROL]
        base_ok = r["base"] <= CONTROL
        summary.append(dict(
            tool=key[0], mode=key[1], base=r["base"], controlled_null=f"{len(controlled)}/{len(NULL)}",
            failed_null=" ".join(s for s in NULL if r[s] > CONTROL),
            excl_08=r["excl_08"], excl_06=r["excl_06"], excl_04=r["excl_04"],
            positive_control=r["excl_08"] < r["excl_06"] < r["excl_04"],
            sensitive=("khong xet" if not base_ok else "dat" if r["excl_04"] >= POWER else "khong dat")))
    s = pd.DataFrame(summary)
    s.to_csv(ROOT / "results" / f"bench_{tag}_verdict.csv", index=False, float_format="%.3f")

    order = list(NULL) + list(ALT)
    pd.set_option("display.width", 250)
    print(s.drop(columns="failed_null").to_string(index=False))
    for _, x in s.iterrows():
        print(f"{x['tool']}:{x['mode']} vuot 0.08: {x['failed_null'] or '-'}")
    print((wide[order].T * 100).round(1).to_string())
    print("o khong chay duoc:", int(t.not_runnable.sum()), "| tong luot khong ra p:", int(t.no_p.sum()))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "main")
