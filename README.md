# Fractional cable equation: reproduction of Ghoreyshi, Abbaszadeh & Dehghan

Python implementation of the BDF2–WSGD Legendre finite block method from:

> A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, "A BDF–WSGD Legendre finite block method for time-fractional cable equations on rectangular and nonrectangular domains", *Engineering Analysis with Boundary Elements*, vol. 194, 107117 (2027). DOI: 10.1016/j.enganabound.2026.107117

The code solves the 2D and 3D linear and nonlinear time-fractional cable equation, tries to reproduce Tables 3–14 and the figures of the paper, and records where the paper is unclear or wrong.

## What to read

1. [`reports/01_main_technical_report.md`](reports/01_main_technical_report.md): the main report (method, validation, comparison with the paper's tables).
2. [`reports/paper_errata_and_reproducibility_findings.md`](reports/paper_errata_and_reproducibility_findings.md): problems found in the paper (entries ERR-A01 to ERR-E04).
3. [`reports/figure_provenance_and_verification.md`](reports/figure_provenance_and_verification.md): where each of the 21 figures comes from.

[`reports/deviations.md`](reports/deviations.md) and [`reports/geometry_status.md`](reports/geometry_status.md) list the places where I had to deviate from the paper and how the curved domains were reconstructed.

## Results in short

| Part | Outcome |
| :-- | :-- |
| Tables 3, 4, 7 (2D rectangular) | Reproduced. All 36 rows agree with the paper (relative difference at most 3.3e-5). This needs the two fixes described in the errata (ERR-A01, ERR-B01). |
| Temporal and spatial convergence | Second order in time (observed order about 1.97–2.04) and spectral convergence in space. |
| Tables 5, 6, 8 (3D rectangular) | The expected order is reached, but the paper's error numbers cannot be matched because the paper does not say which discrete norm it uses (ERR-E01). |
| Tables 9–14 (curved domains Ω1–Ω6) | The expected order is reached on my reconstructed geometries. The paper does not give the block layout, so the exact numbers cannot be matched (ERR-D03). |
| 7-block Ω6 at M = 15 and 20 | Not run. The direct LU factorisation does not fit in memory on my machine. |

## Layout

```text
src/fractional_cable/   solver code (numpy, scipy, matplotlib only)
configs/                JSON definitions of every experiment
scripts/                run_experiments.py, generate_figures.py, run_all.py
tests/                  pytest suite
results/                CSV/JSON tables and .npz solution fields
figures/                the 21 figures (PNG and PDF)
reports/                reports listed above
research/               my planning notes written before coding (specification, equation audit, manifests)
```

`paper.pdf` is not in the repository because of copyright. Put it in the project root if you want the one test that reads it to run (otherwise that test is skipped).

## Running it

Python 3.11 or newer (developed on 3.14).

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements-dev.txt "setuptools>=68"
python -m pip install --no-build-isolation --no-deps -e .
```

On Linux or macOS use `python3 -m venv .venv` and `source .venv/bin/activate` instead.

Run the tests (about 1–2 minutes, 126 tests):

```powershell
python -m pytest tests/
```

Re-run everything: all experiments, then the figures, then the tests. The experiments take about 13 minutes on my machine, and the command overwrites `results/` and `figures/` with fresh output:

```powershell
python scripts/run_all.py
```

Run `python scripts/run_experiments.py --help` or `python scripts/generate_figures.py --help` to run only part of it. The CPU-time columns and two figures (Fig06, Fig08) differ slightly from run to run because they show measured timings.

## Where the numbers are

- `results/table_03.csv` to `results/table_14.csv`: one file per paper table, combined in `results/paper_tables_summary.csv`.
- `results/diagnostics_summary.csv`: extra runs I used to find out which conventions match the paper.
- `results/convergence_temporal.csv`, `results/convergence_spatial.csv`: the separate time and space convergence studies.
- `results/fields/`: raw solution snapshots (`.npz`).
