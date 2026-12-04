# Google Colab & Standalone Delivery Package (`colab_delivery`)

This folder provides a self-contained, portable workflow for reproducing and exporting **all 21 figures**, **all 16 CSV tables**, **1 unified Excel workbook**, and **validation manifests** for the Fractional Cable Equation reproduction study without modifying the verified solver or requiring `paper.pdf`.

---

## Contents

| File | Purpose |
| :--- | :--- |
| `Fractional_Cable_Figures_and_Tables_Colab.ipynb` | 8-section Google Colab notebook (upload ZIP -> run -> download `Fractional_Cable_Generated_Results.zip`). |
| `generate_all_figures_and_tables.py` | Shared Python pipeline and standalone CLI script called by both the notebook and command-line runs. |
| `README.md` | Setup, upload-ZIP preparation, execution instructions, artifact inventory, and reproducibility notes. |

---

## Step 1: Prepare the Source ZIP for Google Colab (No `paper.pdf`)

Run this command once from the repository root to build a clean, `paper.pdf`-free ZIP archive:

```bash
# Includes precomputed results/ (supports both FULL_REPRODUCTION and USE_EXISTING_RESULTS):
python colab_delivery/generate_all_figures_and_tables.py --create-source-zip Fractional_Cable_Research_Colab_Source.zip

# Or exclude results/ for a minimal source-only archive (FULL_REPRODUCTION only):
python colab_delivery/generate_all_figures_and_tables.py --create-source-zip Fractional_Cable_Research_SourceOnly.zip --exclude-results
```

Both archives automatically exclude `paper.pdf`, `.git/`, `__pycache__/`, `.pytest_cache/`, `.venv/`, and `logs/`.

---

## Step 2: Run in Google Colab (For the Professor)

1. Open [Google Colab](https://colab.research.google.com/) and upload `colab_delivery/Fractional_Cable_Figures_and_Tables_Colab.ipynb`.
2. Standard **CPU** runtime is sufficient (`Runtime -> Change runtime type -> CPU`).
3. Run **Section 2 (Environment Setup)** to install/verify `numpy`, `scipy`, `matplotlib`, and `openpyxl`.
4. Run **Section 3 (Upload Project Files)** and upload `Fractional_Cable_Research_Colab_Source.zip` when prompted.
5. In **Section 4 (Generate Numerical Results)**, select `EXECUTION_MODE`:
   - `FULL_REPRODUCTION` *(default)*: Runs all **305 configured solver records** (`120` primary + `133` diagnostics + `22` temporal convergence + `30` spatial convergence) from scratch. Observed wall time: **743.3 s (~12.4 min)** on a local workstation CPU; expect **~30–60 minutes** on a standard 2-vCPU Google Colab CPU runtime.
   - `USE_EXISTING_RESULTS`: Uses the validated numerical results already inside `results/` in the uploaded ZIP and regenerates all tables, the Excel workbook, all 21 figures, and the validation report (**~35–60 seconds**).
6. Run **Sections 5–8** (or `Runtime -> Run all`). Section 8 automatically downloads **`Fractional_Cable_Generated_Results.zip`**.

---

## Standalone CLI Usage

`generate_all_figures_and_tables.py` executes the exact same pipeline outside Colab:

```bash
# Full reproduction from scratch (default mode):
python colab_delivery/generate_all_figures_and_tables.py --mode FULL_REPRODUCTION --output-dir ./Fractional_Cable_Generated_Results

# Fast regeneration of all tables, Excel workbook, figures, and validation from existing results/:
python colab_delivery/generate_all_figures_and_tables.py --mode USE_EXISTING_RESULTS --output-dir ./Fractional_Cable_Generated_Results

# Run directly from a source ZIP archive:
python colab_delivery/generate_all_figures_and_tables.py --project-zip Fractional_Cable_Research_Colab_Source.zip --mode FULL_REPRODUCTION
```

---

## Generated Archive Inventory (`Fractional_Cable_Generated_Results.zip`)

### Figures (`Figures/PNG/` and `Figures/PDF/` — 21 figures, 42 image files)
- **Paper schematics (`Fig01`–`Fig04`):** Reference serendipity elements and Section 3.4 analytic domain geometries.
- **2D & 3D rectangular PDE plots (`Fig05`–`Fig10`):** Tables 3, 6, 7, 8 convergence and solution/error visualizations.
- **2D nonrectangular FBM plots (`Fig11`–`Fig14`):** Reconstructed $\Omega_1$–$\Omega_4$ multi-block solutions and errors.
- **3D nonrectangular FBM & companion plots (`Fig15`, `Fig15b_omega5_solid_stated`, `Fig16`, `Fig16b_omega6_7block_M10`):** Reconstructed $\Omega_5$ (hollow inferred vs. stated solid contradiction) and $\Omega_6$ (1-block inferred vs. 7-block cubed-sphere at $M=10$).
- **Supplementary verification plots (`FigS1_temporal_convergence`, `FigS2_spatial_convergence`, `FigS3_forcing_diagnostics`):** Decoupled temporal/spatial convergence and nonlinear forcing convention diagnostics.

### Tables (`Tables/CSV/` and `Tables/Fractional_Cable_All_Tables.xlsx`)
- **12 primary paper tables:** `table_03.csv` through `table_14.csv` (120 rows total across Tables 3–14).
- **4 summary & convergence tables:** `paper_tables_summary.csv` (120 rows), `diagnostics_summary.csv` (133 rows), `convergence_temporal.csv` (22 rows), `convergence_spatial.csv` (30 rows).
- **1 Excel workbook:** `Fractional_Cable_All_Tables.xlsx` with **17 worksheets** (`Table_Manifest` + all 16 tables).

### Numerical Results & Validation (`Numerical_Results/` and `Validation/`)
- `Numerical_Results/`: `experiment_manifest.csv`, `paper_tables_summary.json`, `diagnostics_summary.json`, `convergence_studies.json`, `reconstructed_geometries.json`, `run_metadata.json`, run log, and 27 compressed `.npz` solution field archives in `fields/`.
- `Validation/`: `validation_report.md`, `table_manifest.csv`, `figure_manifest.csv`, and `figures_manifest_report.json`.

---

## Scientific Reproducibility & Status Preservation

All generated outputs preserve the repository's original classifications without altering the numerical solver or inventing missing benchmark values:
- **Reproduced (Calibrated Inference):** Tables 3, 4, 7 (`Fig05`, `Fig06`, `Fig09`) match published values within relative difference $\le 3.31 \times 10^{-5}$ under `lhs_phi` and `linear_full_weight`.
- **Blocked (Unspecified 3D Discrete Norm):** Tables 5, 6, 8 (`Fig07`, `Fig08`, `Fig10`) use exact 3D rectangular operators and reach $\mathcal{O}(\tau^2)$, while exact benchmark parity is `blocked_unresolved` (`ERR-E01`).
- **Reconstructed & Blocked (Missing Geometry):** Tables 9–14 (`Fig11`–`Fig16`, `Fig15b`, `Fig16b`) are tagged `reconstructed_blocked` (`ERR-D03`, `ERR-D04`). Seven-block $\Omega_6$ is capped at $M=10$ because $M=15, 20$ exceed workstation/Colab RAM for direct LU.
- **Diagnostic Ablations:** `diagnostics_summary.csv` includes 6 expected `max_iter_reached` rows on anti-dissipative RHS $+\Phi(v)$ forcing tests (`ERR-A01`).
- **Hardware-Dependent Timings:** `cpu_seconds` columns and CPU panels in `Fig06` and `Fig08` measure live execution time on the runtime hardware.
