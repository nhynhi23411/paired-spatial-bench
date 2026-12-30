Simulation outputs only (no patient data). Tags: `main`, `fdascat` (spatialFDA with the scat family, added after design lock), `sa` (SpaceANOVA rerun), `repro`.

The SpaceANOVA rows in `bench_main_*` are **invalid**: the wrapper passed only tumour and T cells to the package. Use `bench_sa_*` for SpaceANOVA.
