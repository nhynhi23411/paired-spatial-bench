# paired-spatial-bench

Simulation benchmark of tumour-immune exposure metrics and published tools in paired tissue designs.
Work in progress. Simulation outputs are in `results/` (see `results/README.md`).

## Contents
- `scripts/bench_sim.py`: scenario generator
- `scripts/bench_run.py`: runner (resumable, one file per dataset)
- `scripts/bench_tools.R`: tool configurations (spicyR, PANORAMIC, spatialFDA, SpaceANOVA)
- `scripts/bench_report.py`: rejection rates with Wilson intervals
- `tests/`: unit tests

## Run
    pip install -r requirements.txt
    Rscript scripts/install_tools.R
    python scripts/bench_run.py --reps 1 --seed 999 --tag dev

`bench_run.py` looks for R 4.6.2 under `%LOCALAPPDATA%\Programs\R` (Windows).
No patient data are included.
