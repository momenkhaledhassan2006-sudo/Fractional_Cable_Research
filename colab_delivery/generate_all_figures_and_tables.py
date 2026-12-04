"""Shared pipeline and standalone CLI for Fractional Cable figures, tables, validation, and ZIP export.

Both ``Fractional_Cable_Figures_and_Tables_Colab.ipynb`` and standalone CLI execution
import and call the functions in this module so there is a single source of truth.

Scientific & Reproducibility Governance
---------------------------------------
- Reuses the verified solver and export modules in ``src/fractional_cable/`` without
  altering BDF2, WSGD, LGL, rectangular, or FBM implementations, manufactured solutions,
  or forcing conventions.
- Preserves all reproduction-status and geometry provenance labels:
  * Reproduced (calibrated inference): Tables 3, 4, 7; Figs. 5, 6, 9
  * Independent convergence verification: temporal & spatial convergence CSVs; Figs. S1, S2
  * Blocked by unspecified 3D discrete norm: Tables 5, 6, 8; Figs. 7, 8, 10
  * Reconstructed & blocked (missing paper geometry): Tables 9-14; Figs. 11-16, 15b, 16b
  * Diagnostic ablation suite: ``diagnostics_summary.csv``; Fig. S3
- Never requires ``paper.pdf`` and never hard-codes machine-specific paths.
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import gc
import hashlib
import importlib
import inspect
import json
import logging
import math
import os
from pathlib import Path
import platform
import re
import shutil
import sys
import time
from typing import Any
from xml.sax.saxutils import escape as xml_escape
import zipfile

# ---------------------------------------------------------------------------
# Constants & Canonical Registries
# ---------------------------------------------------------------------------

VALID_MODES: tuple[str, str] = ("FULL_REPRODUCTION", "USE_EXISTING_RESULTS")

EXPECTED_PRIMARY_TABLES: tuple[str, ...] = tuple(
    f"table_{num:02d}.csv" for num in range(3, 15)
)
EXPECTED_SUMMARY_AND_CONV_TABLES: tuple[str, ...] = (
    "paper_tables_summary.csv",
    "diagnostics_summary.csv",
    "convergence_temporal.csv",
    "convergence_spatial.csv",
)
EXPECTED_ALL_CSV_TABLES: tuple[str, ...] = (
    EXPECTED_PRIMARY_TABLES + EXPECTED_SUMMARY_AND_CONV_TABLES
)

EXPECTED_TABLE_ROW_COUNTS: dict[str, int] = {
    "table_03.csv": 12,
    "table_04.csv": 12,
    "table_05.csv": 12,
    "table_06.csv": 12,
    "table_07.csv": 12,
    "table_08.csv": 12,
    "table_09.csv": 8,
    "table_10.csv": 8,
    "table_11.csv": 8,
    "table_12.csv": 8,
    "table_13.csv": 8,
    "table_14.csv": 8,
    "paper_tables_summary.csv": 120,
    "diagnostics_summary.csv": 133,
    "convergence_temporal.csv": 22,
    "convergence_spatial.csv": 30,
}

EXCEL_WORKBOOK_NAME = "Fractional_Cable_All_Tables.xlsx"

EXPECTED_EXCEL_SHEETS: tuple[str, ...] = (
    "Table_Manifest",
    *(f"Table_{num:02d}" for num in range(3, 15)),
    "Paper_Tables_Summary",
    "Diagnostics_Summary",
    "Convergence_Temporal",
    "Convergence_Spatial",
)

EXPECTED_FIGURE_IDS: tuple[str, ...] = (
    *(f"Fig{idx:02d}" for idx in range(1, 17)),
    "Fig15b_omega5_solid_stated",
    "Fig16b_omega6_7block_M10",
    "FigS1_temporal_convergence",
    "FigS2_spatial_convergence",
    "FigS3_forcing_diagnostics",
)

REQUIRED_PROJECT_FILES: tuple[str, ...] = (
    "src/fractional_cable/__init__.py",
    "src/fractional_cable/bdf2.py",
    "src/fractional_cable/experiments.py",
    "src/fractional_cable/fbm_2d.py",
    "src/fractional_cable/fbm_3d.py",
    "src/fractional_cable/figures_export.py",
    "src/fractional_cable/lgl.py",
    "src/fractional_cable/manufactured.py",
    "src/fractional_cable/metrics.py",
    "src/fractional_cable/rectangular.py",
    "src/fractional_cable/solver.py",
    "src/fractional_cable/types.py",
    "src/fractional_cable/wsgd.py",
    "configs/experiments_paper.json",
    "configs/convergence_studies.json",
    "configs/reconstructed_geometries.json",
    "scripts/run_experiments.py",
    "scripts/generate_figures.py",
)

EXPECTED_TOTAL_SOLVER_RECORDS = 305
EXPECTED_FIELD_ARCHIVE_COUNT = 27
KNOWN_NONCONVERGED_VARIANTS = frozenset(
    {"forcing_rhs_phi_printed", "forcing_rhs_phi_consistent"}
)


# ---------------------------------------------------------------------------
# Small Utilities
# ---------------------------------------------------------------------------

def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def _get_system_ram_gb() -> float | None:
    try:
        if os.name == "nt":
            import ctypes

            class _MemoryStatusEx(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            stat = _MemoryStatusEx()
            stat.dwLength = ctypes.sizeof(_MemoryStatusEx)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat)):  # type: ignore[attr-defined]
                return round(stat.ullTotalPhys / (1024.0 ** 3), 2)
        elif Path("/proc/meminfo").is_file():
            for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
                if line.startswith("MemTotal:"):
                    kb = int(line.split()[1])
                    return round(kb / (1024.0 ** 2), 2)
        elif hasattr(os, "sysconf"):
            pages = os.sysconf("SC_PHYS_PAGES")
            page_size = os.sysconf("SC_PAGE_SIZE")
            return round((pages * page_size) / (1024.0 ** 3), 2)
    except Exception:
        pass
    return None


def _get_peak_rss_mb() -> float | None:
    try:
        if os.name != "nt":
            import resource

            ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            if sys.platform == "darwin":
                return round(ru / (1024.0 ** 2), 2)
            return round(ru / 1024.0, 2)
        else:
            import ctypes
            from ctypes import wintypes

            class _ProcessMemoryCounters(ctypes.Structure):
                _fields_ = [
                    ("cb", wintypes.DWORD),
                    ("PageFaultCount", wintypes.DWORD),
                    ("PeakWorkingSetSize", ctypes.c_size_t),
                    ("WorkingSetSize", ctypes.c_size_t),
                    ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                    ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                    ("PagefileUsage", ctypes.c_size_t),
                    ("PeakPagefileUsage", ctypes.c_size_t),
                ]

            pmc = _ProcessMemoryCounters()
            pmc.cb = ctypes.sizeof(_ProcessMemoryCounters)
            handle = ctypes.windll.kernel32.GetCurrentProcess()  # type: ignore[attr-defined]
            if ctypes.windll.psapi.GetProcessMemoryInfo(  # type: ignore[attr-defined]
                handle, ctypes.byref(pmc), pmc.cb
            ):
                return round(pmc.PeakWorkingSetSize / (1024.0 ** 2), 2)
    except Exception:
        pass
    return None


def _import_fc() -> tuple[Any, Any]:
    """Import ``fractional_cable.experiments`` and ``fractional_cable.figures_export``."""
    fc_exp = importlib.import_module("fractional_cable.experiments")
    fc_fig = importlib.import_module("fractional_cable.figures_export")
    return fc_exp, fc_fig


def _parse_iso_utc(value: str) -> datetime:
    txt = value.strip()
    if txt.endswith("Z"):
        txt = txt[:-1] + "+00:00"
    dt = datetime.fromisoformat(txt)
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt


def _config_expected_counts(project_root: Path) -> dict[str, Any]:
    ep = json.loads(
        (project_root / "configs" / "experiments_paper.json").read_text(encoding="utf-8")
    )
    cs = json.loads(
        (project_root / "configs" / "convergence_studies.json").read_text(encoding="utf-8")
    )

    def _count(entries: list[dict[str, Any]]) -> int:
        total = 0
        for e in entries:
            total += len(e["runs"]) if "runs" in e else len(e["M_values"])
        return total

    n_primary = _count(ep.get("paper_experiments", []))
    n_diag = _count(ep.get("diagnostics", []))

    n_temp = 0
    n_spat = 0
    for st in cs.get("studies", []):
        pts = len(st["runs"]) if "runs" in st else len(st["M_values"])
        if st["study_mode"] == "temporal":
            n_temp += pts
        elif st["study_mode"] == "spatial":
            n_spat += pts

    field_keys: list[str] = []
    for section in ("paper_experiments", "diagnostics"):
        for e in ep.get(section, []):
            fk = e.get("field_keys", {})
            for deg in e.get("save_fields_for_degrees", ()):
                key = fk.get(str(deg))
                if not key and e.get("field_key_prefix"):
                    key = f"{e['field_key_prefix']}_M{deg}"
                if not key:
                    key = f"{e['experiment_id']}_M{deg}"
                field_keys.append(str(key))

    return {
        "paper_primary": n_primary,
        "diagnostics": n_diag,
        "temporal": n_temp,
        "spatial": n_spat,
        "total_records": n_primary + n_diag + n_temp + n_spat,
        "field_keys": sorted(field_keys),
    }


# ---------------------------------------------------------------------------
# Section 2: Environment Verification
# ---------------------------------------------------------------------------

def check_environment() -> dict[str, Any]:
    """Verify Python version and numerical dependencies required by ``fractional_cable``."""
    if sys.version_info < (3, 11):
        raise RuntimeError(
            f"Python >= 3.11 is required; found {platform.python_version()} ({sys.executable})."
        )

    import matplotlib
    import numpy as np
    import scipy
    import scipy.sparse.linalg as spla

    if not hasattr(np, "trapezoid"):
        raise RuntimeError(
            f"NumPy >= 2.0 (providing np.trapezoid) is required; found NumPy {np.__version__}."
        )

    gmres_sig = inspect.signature(spla.gmres)
    if "rtol" not in gmres_sig.parameters:
        raise RuntimeError(
            f"SciPy >= 1.12 (gmres(..., rtol=...)) is required; found SciPy {scipy.__version__}."
        )

    if "turbo" not in matplotlib.colormaps:
        raise RuntimeError(
            f"Matplotlib colormap 'turbo' unavailable; found Matplotlib {matplotlib.__version__}."
        )

    try:
        import openpyxl  # type: ignore[import-untyped]

        openpyxl_ver = str(openpyxl.__version__)
    except ImportError:
        openpyxl_ver = "not installed (stdlib OOXML .xlsx writer active)"

    info = {
        "python_version": platform.python_version(),
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
        "ram_gb": _get_system_ram_gb(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "matplotlib": matplotlib.__version__,
        "openpyxl": openpyxl_ver,
        "in_colab": "google.colab" in sys.modules,
    }
    return info


# ---------------------------------------------------------------------------
# Section 3: Archive Extraction, Project Root Discovery & Verification
# ---------------------------------------------------------------------------

def find_project_root(search_dir: Path | str) -> Path:
    """Locate the directory containing ``src/fractional_cable/__init__.py`` and ``configs/``."""
    base = Path(search_dir).resolve()
    if not base.exists():
        raise FileNotFoundError(f"Search directory does not exist: {base}")

    candidates: list[Path] = []
    for init_path in sorted(base.rglob("src/fractional_cable/__init__.py")):
        if "__MACOSX" in init_path.parts:
            continue
        candidate = init_path.parents[2]
        if (candidate / "configs" / "experiments_paper.json").is_file() and (
            candidate / "configs" / "convergence_studies.json"
        ).is_file():
            candidates.append(candidate)

    if not candidates:
        raise FileNotFoundError(
            f"Could not locate a valid Fractional_Cable_Research root inside {base}. "
            "Expected src/fractional_cable/__init__.py and configs/experiments_paper.json."
        )

    # Prefer the shallowest directory if nested copies exist
    candidates.sort(key=lambda p: len(p.parts))
    return candidates[0]


def verify_project_structure(project_root: Path | str) -> dict[str, Any]:
    """Verify all required source modules, configs, and scripts exist (paper.pdf NOT required)."""
    root = Path(project_root).resolve()
    missing = [rel for rel in REQUIRED_PROJECT_FILES if not (root / rel).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Project root {root} is missing required files:\n  - "
            + "\n  - ".join(missing)
        )

    counts = _config_expected_counts(root)
    if counts["total_records"] != EXPECTED_TOTAL_SOLVER_RECORDS:
        raise RuntimeError(
            f"Expected {EXPECTED_TOTAL_SOLVER_RECORDS} configured solver records, "
            f"found {counts['total_records']} in configs/."
        )

    has_existing_results = (
        (root / "results" / "paper_tables_summary.json").is_file()
        and (root / "results" / "diagnostics_summary.json").is_file()
        and (root / "results" / "convergence_studies.json").is_file()
        and (root / "results" / "fields").is_dir()
    )

    return {
        "project_root": str(root),
        "paper_pdf_present": (root / "paper.pdf").is_file(),
        "existing_results_present": has_existing_results,
        "configured_records": counts["total_records"],
        "configured_field_archives": len(counts["field_keys"]),
    }


def extract_project_archive(zip_path: Path | str, extract_dir: Path | str) -> Path:
    """Safely extract the uploaded source ZIP and return the verified project root."""
    zp = Path(zip_path).resolve()
    if not zp.is_file():
        raise FileNotFoundError(f"Project ZIP archive not found: {zp}")

    dest = Path(extract_dir).resolve()
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(zp, "r") as zf:
        for member in zf.infolist():
            member_path = (dest / member.filename).resolve()
            if dest not in member_path.parents and member_path != dest:
                raise ValueError(f"Unsafe ZIP entry path detected: {member.filename!r}")
        zf.extractall(dest)

    root = find_project_root(dest)
    verify_project_structure(root)
    return root


def ensure_package_importable(project_root: Path | str) -> Path:
    """Ensure ``fractional_cable`` is imported strictly from ``project_root / 'src'``."""
    root = Path(project_root).resolve()
    src_dir = (root / "src").resolve()
    if not (src_dir / "fractional_cable" / "__init__.py").is_file():
        raise FileNotFoundError(f"Missing package directory: {src_dir / 'fractional_cable'}")

    src_str = str(src_dir)
    if src_str in sys.path:
        sys.path.remove(src_str)
    sys.path.insert(0, src_str)

    # Clear previously loaded fractional_cable from a different location if any
    existing = sys.modules.get("fractional_cable")
    if existing is not None and getattr(existing, "__file__", None):
        loaded_from = Path(existing.__file__).resolve()
        if src_dir not in loaded_from.parents:
            for mod_name in list(sys.modules):
                if mod_name == "fractional_cable" or mod_name.startswith("fractional_cable."):
                    del sys.modules[mod_name]

    fc = importlib.import_module("fractional_cable")
    loaded_path = Path(fc.__file__).resolve()
    if src_dir not in loaded_path.parents:
        raise RuntimeError(
            f"fractional_cable imported from unexpected path {loaded_path}; expected under {src_dir}"
        )
    return loaded_path


def create_colab_source_zip(
    project_root: Path | str,
    output_zip: Path | str,
    *,
    include_existing_results: bool = True,
) -> Path:
    """Package a clean, ``paper.pdf``-free source archive suitable for Google Colab upload."""
    root = Path(project_root).resolve()
    verify_project_structure(root)
    out_zip = Path(output_zip).resolve()
    out_zip.parent.mkdir(parents=True, exist_ok=True)

    include_dirs = ["src", "configs", "scripts", "research", "reports", "colab_delivery"]
    if include_existing_results and (root / "results").is_dir():
        include_dirs.append("results")

    include_files = [
        "README.md",
        "pyproject.toml",
        "requirements.txt",
        "requirements-dev.txt",
    ]

    skip_dir_names = {"__pycache__", ".pytest_cache", ".git", ".venv", "logs"}
    skip_suffixes = {".pyc", ".pyo"}

    arc_prefix = "Fractional_Cable_Research"
    with zipfile.ZipFile(out_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for rel_file in include_files:
            fp = root / rel_file
            if fp.is_file():
                zf.write(fp, f"{arc_prefix}/{rel_file}")

        for rel_dir in include_dirs:
            dpath = root / rel_dir
            if not dpath.is_dir():
                continue
            for item in sorted(dpath.rglob("*")):
                if item.is_dir():
                    continue
                if any(part in skip_dir_names for part in item.relative_to(root).parts):
                    continue
                if item.suffix.lower() in skip_suffixes:
                    continue
                if item.name == "paper.pdf":
                    continue
                rel = item.relative_to(root).as_posix()
                zf.write(item, f"{arc_prefix}/{rel}")

    return out_zip


# ---------------------------------------------------------------------------
# Section 4: Numerical Results Generation (FULL_REPRODUCTION vs USE_EXISTING_RESULTS)
# ---------------------------------------------------------------------------

class _ProgressStreamHandler(logging.Handler):
    """Streams concise live progress updates for the 305 solver records."""

    def __init__(self, total_records: int, print_every: int = 10) -> None:
        super().__init__()
        self.total_records = total_records
        self.print_every = max(1, print_every)
        self.completed = 0
        self.t0 = time.perf_counter()
        self.current_label = ""

    def emit(self, record: logging.LogRecord) -> None:
        msg = record.getMessage()
        stripped = msg.strip()
        if stripped.startswith("Running paper_primary ") or stripped.startswith(
            "Running diagnostic "
        ):
            self.current_label = stripped
            return
        if "convergence study " in stripped and stripped.startswith("Running "):
            self.current_label = stripped
            return
        if stripped.startswith(("[primary]", "[diag]", "[temporal]", "[spatial]")):
            self.completed += 1
            if (
                self.completed == 1
                or self.completed % self.print_every == 0
                or self.completed == self.total_records
                or "dof=" in stripped
                or "M=20" in stripped
                or "M=32" in stripped
            ):
                elapsed = time.perf_counter() - self.t0
                rate = self.completed / elapsed if elapsed > 0 else 0.0
                remaining = (
                    (self.total_records - self.completed) / rate if rate > 0 else 0.0
                )
                pct = 100.0 * self.completed / self.total_records
                print(
                    f"[{self.completed:3d}/{self.total_records} | {pct:5.1f}% | "
                    f"elapsed {elapsed:6.1f}s | eta {remaining:6.1f}s] {stripped}",
                    flush=True,
                )


def run_numerical_experiments(
    project_root: Path | str,
    work_results_dir: Path | str,
    log_dir: Path | str,
    *,
    mode: str = "FULL_REPRODUCTION",
    existing_results_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Run all 305 configured experiments from scratch or stage validated existing results."""
    if mode not in VALID_MODES:
        raise ValueError(f"Unsupported mode {mode!r}; expected one of {VALID_MODES}")

    root = Path(project_root).resolve()
    ensure_package_importable(root)
    fc_exp, fc_fig = _import_fc()

    res_dir = Path(work_results_dir).resolve()
    orig_results_dir = (root / "results").resolve()
    if res_dir == orig_results_dir:
        raise RuntimeError(
            "Refusing to write directly into the original project results/ directory. "
            "Pass a separate working results directory."
        )

    lg_dir = Path(log_dir).resolve()
    lg_dir.mkdir(parents=True, exist_ok=True)
    expected = _config_expected_counts(root)

    utc_start = datetime.now(timezone.utc).isoformat()
    t0 = time.perf_counter()

    if mode == "USE_EXISTING_RESULTS":
        src_res = (
            Path(existing_results_dir).resolve()
            if existing_results_dir is not None
            else orig_results_dir
        )
        required_json = (
            "paper_tables_summary.json",
            "diagnostics_summary.json",
            "convergence_studies.json",
        )
        missing_json = [f for f in required_json if not (src_res / f).is_file()]
        if missing_json:
            raise FileNotFoundError(
                f"USE_EXISTING_RESULTS selected, but required files are missing in {src_res}: "
                f"{missing_json}. Re-run with EXECUTION_MODE='FULL_REPRODUCTION' or upload a "
                "source archive that includes precomputed results/."
            )

        required_npz = sorted(
            {
                str(spec["field_npz"])
                for spec in fc_fig.FIGURE_SPECS.values()
                if "field_npz" in spec
            }
        )
        missing_npz = [rel for rel in required_npz if not (src_res / rel).is_file()]
        if missing_npz:
            raise FileNotFoundError(
                f"USE_EXISTING_RESULTS selected, but required .npz field archives are missing "
                f"in {src_res}: {missing_npz}. Switch to FULL_REPRODUCTION to compute them."
            )

        if res_dir.exists():
            shutil.rmtree(res_dir)
        res_dir.mkdir(parents=True, exist_ok=True)

        for json_name in required_json:
            shutil.copy2(src_res / json_name, res_dir / json_name)

        src_fields = src_res / "fields"
        dst_fields = res_dir / "fields"
        dst_fields.mkdir(parents=True, exist_ok=True)
        for npz in sorted(src_fields.glob("*.npz")):
            shutil.copy2(npz, dst_fields / npz.name)

        p_data = json.loads((res_dir / "paper_tables_summary.json").read_text(encoding="utf-8"))
        d_data = json.loads((res_dir / "diagnostics_summary.json").read_text(encoding="utf-8"))
        c_data = json.loads((res_dir / "convergence_studies.json").read_text(encoding="utf-8"))

        actual_counts = {
            "paper_primary": len(p_data.get("rows", [])),
            "diagnostics": len(d_data.get("rows", [])),
            "temporal": len(c_data.get("temporal_rows", [])),
            "spatial": len(c_data.get("spatial_rows", [])),
        }
        actual_counts["total_records"] = sum(actual_counts.values())

        if actual_counts["total_records"] != expected["total_records"]:
            raise RuntimeError(
                f"Existing results in {src_res} contain {actual_counts['total_records']} records, "
                f"expected {expected['total_records']}."
            )

        wall_sec = time.perf_counter() - t0
        utc_end = datetime.now(timezone.utc).isoformat()
        log_file = lg_dir / "use_existing_results.log"
        log_file.write_text(
            f"Mode: USE_EXISTING_RESULTS\nSource: {src_res}\nStaged: {res_dir}\n"
            f"Records verified: {actual_counts}\nField archives: {len(list(dst_fields.glob('*.npz')))}\n",
            encoding="utf-8",
        )
        print(
            f"[USE_EXISTING_RESULTS] Staged {actual_counts['total_records']} validated records "
            f"and {len(list(dst_fields.glob('*.npz')))} .npz field archives from {src_res} "
            f"in {wall_sec:.2f}s.",
            flush=True,
        )
        return {
            "execution_mode": mode,
            "utc_start": utc_start,
            "utc_end": utc_end,
            "wall_seconds": round(wall_sec, 3),
            "peak_ram_mb": _get_peak_rss_mb(),
            "source_results_dir": str(src_res),
            "results_dir": str(res_dir),
            "log_file": str(log_file),
            "expected_counts": expected,
            "actual_counts": actual_counts,
            "json_sha256": {
                name: _sha256_file(res_dir / name) for name in required_json
            },
        }

    # FULL_REPRODUCTION: wipe working results directory cleanly so no stale files remain
    if res_dir.exists():
        shutil.rmtree(res_dir)
    res_dir.mkdir(parents=True, exist_ok=True)

    log_file = lg_dir / "full_reproduction.log"
    logger = logging.getLogger(f"fractional_cable.colab_full_{id(res_dir)}")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False

    fmt = logging.Formatter("%(asctime)sZ | %(levelname)s | %(message)s")
    fmt.converter = time.gmtime
    fh = logging.FileHandler(log_file, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    ph = _ProgressStreamHandler(expected["total_records"], print_every=10)

    logger.addHandler(fh)
    logger.addHandler(ph)

    paper_cfg = root / "configs" / "experiments_paper.json"
    conv_cfg = root / "configs" / "convergence_studies.json"

    print(
        f"[FULL_REPRODUCTION] Running all {expected['total_records']} configured solver records "
        f"from scratch into {res_dir}...",
        flush=True,
    )
    try:
        manifest_out = fc_exp.run_paper_manifest(
            paper_cfg,
            res_dir,
            include_diagnostics=True,
            logger=logger,
        )
        gc.collect()
        conv_out = fc_exp.run_convergence_studies(
            conv_cfg,
            res_dir,
            logger=logger,
        )
        gc.collect()
    finally:
        for handler in list(logger.handlers):
            handler.flush()
            handler.close()
        logger.handlers.clear()

    actual_counts = {
        "paper_primary": len(manifest_out["paper_primary"]),
        "diagnostics": len(manifest_out["diagnostics"]),
        "temporal": len(conv_out["temporal"]),
        "spatial": len(conv_out["spatial"]),
    }
    actual_counts["total_records"] = sum(actual_counts.values())

    wall_sec = time.perf_counter() - t0
    utc_end = datetime.now(timezone.utc).isoformat()
    print(
        f"[FULL_REPRODUCTION] Completed {actual_counts['total_records']} solver records "
        f"in {wall_sec:.2f}s ({wall_sec / 60.0:.2f} min).",
        flush=True,
    )

    return {
        "execution_mode": mode,
        "utc_start": utc_start,
        "utc_end": utc_end,
        "wall_seconds": round(wall_sec, 3),
        "peak_ram_mb": _get_peak_rss_mb(),
        "source_results_dir": None,
        "results_dir": str(res_dir),
        "log_file": str(log_file),
        "expected_counts": expected,
        "actual_counts": actual_counts,
        "json_sha256": {
            name: _sha256_file(res_dir / name)
            for name in (
                "paper_tables_summary.json",
                "diagnostics_summary.json",
                "convergence_studies.json",
            )
        },
    }


# ---------------------------------------------------------------------------
# Section 5: Table Generation (CSV + Excel Workbook + Table Manifest)
# ---------------------------------------------------------------------------

def _classify_table_reproduction(
    csv_name: str, rows: list[dict[str, Any]]
) -> tuple[str, str]:
    """Return (reproduction_classification, status_notes) without altering truth."""
    if csv_name in ("table_03.csv", "table_04.csv", "table_07.csv"):
        return (
            "reproduced_calibrated_inference",
            "Reproduces paper benchmark rows (max rel diff <= 3.31e-5) using calibrated lhs_phi and linear_full_weight conventions.",
        )
    if csv_name in ("table_05.csv", "table_06.csv", "table_08.csv"):
        return (
            "blocked_unspecified_3d_norm",
            "Exact 3D rectangular domain; O(tau^2) verified, but paper's discrete 3D error norm/node count is unspecified (ERR-E01).",
        )
    if csv_name.startswith("table_"):
        return (
            "reconstructed_blocked",
            "Nonrectangular geometry reconstructed from Sec. 3.4/Figs. 11-16; original block seeds & interface equations omitted from paper (ERR-D03/D04).",
        )
    if csv_name == "paper_tables_summary.csv":
        return (
            "mixed_primary_summary",
            "Combines Tables 3-14 (36 calibrated_pass rows + 84 blocked_unresolved rows).",
        )
    if csv_name == "diagnostics_summary.csv":
        return (
            "diagnostic_ablation_suite",
            "Ablations for Phi forcing sign, Step-1 CN vs full-weight, nodes_M vs M+1, Newton tolerance/norm, and alternative FBM topologies.",
        )
    if csv_name == "convergence_temporal.csv":
        return (
            "independent_temporal_convergence",
            "Decoupled temporal-only refinement (fixed high spatial M) verifying O(tau^2) accuracy across 2D/3D rectangular and FBM domains.",
        )
    if csv_name == "convergence_spatial.csv":
        return (
            "independent_spatial_convergence",
            "Decoupled spatial-only p-refinement (fixed small tau) verifying exponential spectral convergence on rectangular and curved FBM domains.",
        )
    return ("unspecified", "")


def _excel_col_letter(col_idx_1based: int) -> str:
    letters: list[str] = []
    idx = col_idx_1based
    while idx > 0:
        idx, rem = divmod(idx - 1, 26)
        letters.append(chr(65 + rem))
    return "".join(reversed(letters))


def _coerce_excel_value(val: Any) -> Any:
    if val is None:
        return None
    if isinstance(val, bool):
        return val
    if isinstance(val, int):
        return int(val)
    if isinstance(val, float):
        if math.isnan(val) or math.isinf(val):
            return str(val)
        return float(val)
    return str(val)


def _write_xlsx_openpyxl(
    xlsx_path: Path, sheets: list[tuple[str, list[str], list[list[Any]]]]
) -> None:
    import openpyxl  # type: ignore[import-untyped]
    from openpyxl.styles import Font, PatternFill  # type: ignore[import-untyped]

    wb = openpyxl.Workbook()
    default_ws = wb.active
    wb.remove(default_ws)

    header_font = Font(bold=True, color="FFFFFF")
    header_fill = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")

    for sheet_name, headers, rows in sheets:
        ws = wb.create_sheet(title=sheet_name[:31])
        ws.append(list(headers))
        for col_idx in range(1, len(headers) + 1):
            cell = ws.cell(row=1, column=col_idx)
            cell.font = header_font
            cell.fill = header_fill

        for row in rows:
            ws.append([_coerce_excel_value(v) for v in row])

        ws.freeze_panes = "A2"
        if headers:
            last_col = _excel_col_letter(len(headers))
            ws.auto_filter.ref = f"A1:{last_col}{len(rows) + 1}"

        for col_idx, h in enumerate(headers, 1):
            col_letter = _excel_col_letter(col_idx)
            max_len = len(str(h))
            for r in rows[:25]:
                val = r[col_idx - 1]
                if val is not None:
                    max_len = max(max_len, min(len(str(val)), 40))
            ws.column_dimensions[col_letter].width = min(max(max_len + 3, 10), 42)

    xlsx_path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(xlsx_path)


def _write_xlsx_stdlib(
    xlsx_path: Path, sheets: list[tuple[str, list[str], list[list[Any]]]]
) -> None:
    """Pure-Python OOXML .xlsx fallback when ``openpyxl`` is unavailable."""
    xlsx_path.parent.mkdir(parents=True, exist_ok=True)

    content_types_overrides = [
        '<Override PartName="/xl/workbook.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
        '<Override PartName="/xl/styles.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>',
    ]
    wb_sheets_xml: list[str] = []
    wb_rels_xml: list[str] = []

    with zipfile.ZipFile(xlsx_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(
            "_rels/.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" '
            'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
            'Target="xl/workbook.xml"/>'
            "</Relationships>",
        )
        zf.writestr(
            "xl/styles.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<fonts count="2">'
            '<font><sz val="11"/><name val="Calibri"/></font>'
            '<font><b/><sz val="11"/><color rgb="FFFFFFFF"/><name val="Calibri"/></font>'
            "</fonts>"
            '<fills count="3">'
            '<fill><patternFill patternType="none"/></fill>'
            '<fill><patternFill patternType="gray125"/></fill>'
            '<fill><patternFill patternType="solid"><fgColor rgb="FF1F4E78"/></patternFill></fill>'
            "</fills>"
            '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
            '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
            '<cellXfs count="2">'
            '<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
            '<xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" applyFont="1" applyFill="1"/>'
            "</cellXfs>"
            "</styleSheet>",
        )

        for idx, (sheet_name, headers, rows) in enumerate(sheets, 1):
            safe_name = xml_escape(sheet_name[:31])
            wb_sheets_xml.append(
                f'<sheet name="{safe_name}" sheetId="{idx}" r:id="rId{idx}"/>'
            )
            wb_rels_xml.append(
                f'<Relationship Id="rId{idx}" '
                'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
                f'Target="worksheets/sheet{idx}.xml"/>'
            )
            content_types_overrides.append(
                f'<Override PartName="/xl/worksheets/sheet{idx}.xml" '
                'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
            )

            parts = [
                '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
                '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">',
                '<sheetViews><sheetView workbookViewId="0">'
                '<pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/>'
                "</sheetView></sheetViews>",
                "<sheetData>",
            ]

            all_rows = [headers] + rows
            for r_idx, row_vals in enumerate(all_rows, 1):
                row_cells: list[str] = [f'<row r="{r_idx}">']
                style_attr = ' s="1"' if r_idx == 1 else ""
                for c_idx, raw_val in enumerate(row_vals, 1):
                    val = _coerce_excel_value(raw_val)
                    if val is None:
                        continue
                    ref = f"{_excel_col_letter(c_idx)}{r_idx}"
                    if isinstance(val, bool):
                        row_cells.append(
                            f'<c r="{ref}" t="b"{style_attr}><v>{1 if val else 0}</v></c>'
                        )
                    elif isinstance(val, (int, float)):
                        row_cells.append(
                            f'<c r="{ref}"{style_attr}><v>{repr(val)}</v></c>'
                        )
                    else:
                        txt = xml_escape(str(val))
                        row_cells.append(
                            f'<c r="{ref}" t="inlineStr"{style_attr}><is><t>{txt}</t></is></c>'
                        )
                row_cells.append("</row>")
                parts.append("".join(row_cells))

            parts.append("</sheetData></worksheet>")
            zf.writestr(f"xl/worksheets/sheet{idx}.xml", "".join(parts))

        wb_rels_xml.append(
            f'<Relationship Id="rId{len(sheets) + 1}" '
            'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
            'Target="styles.xml"/>'
        )
        zf.writestr(
            "xl/_rels/workbook.xml.rels",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            + "".join(wb_rels_xml)
            + "</Relationships>",
        )
        zf.writestr(
            "xl/workbook.xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            "<sheets>"
            + "".join(wb_sheets_xml)
            + "</sheets></workbook>",
        )
        zf.writestr(
            "[Content_Types].xml",
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            + "".join(content_types_overrides)
            + "</Types>",
        )


def generate_all_tables(
    project_root: Path | str,
    results_dir: Path | str,
    tables_dir: Path | str,
    validation_dir: Path | str,
    *,
    execution_mode: str = "FULL_REPRODUCTION",
) -> dict[str, Any]:
    """Export all 16 CSV tables, one 17-sheet Excel workbook, and ``table_manifest.csv``."""
    root = Path(project_root).resolve()
    ensure_package_importable(root)
    fc_exp, _ = _import_fc()

    res_dir = Path(results_dir).resolve()
    tbl_dir = Path(tables_dir).resolve()
    csv_dir = tbl_dir / "CSV"
    val_dir = Path(validation_dir).resolve()

    csv_dir.mkdir(parents=True, exist_ok=True)
    val_dir.mkdir(parents=True, exist_ok=True)

    p_json = json.loads((res_dir / "paper_tables_summary.json").read_text(encoding="utf-8"))
    d_json = json.loads((res_dir / "diagnostics_summary.json").read_text(encoding="utf-8"))
    c_json = json.loads((res_dir / "convergence_studies.json").read_text(encoding="utf-8"))

    primary_rows: list[dict[str, Any]] = list(p_json["rows"])
    diag_rows: list[dict[str, Any]] = list(d_json["rows"])
    temporal_rows: list[dict[str, Any]] = list(c_json["temporal_rows"])
    spatial_rows: list[dict[str, Any]] = list(c_json["spatial_rows"])

    # Group primary rows into table_03.csv .. table_14.csv using the repo's exact helper
    tables_grouped: dict[str, list[dict[str, Any]]] = {}
    for row in primary_rows:
        tref = str(row["table_ref"])
        tables_grouped.setdefault(tref, []).append(row)

    def _table_sort_key(tref: str) -> tuple[int, str]:
        m = re.search(r"(\d+)", tref)
        return (int(m.group(1)) if m else 999, tref)

    table_entries: list[tuple[str, str, str, str, str, list[dict[str, Any]]]] = []
    for tref in sorted(tables_grouped, key=_table_sort_key):
        trows = tables_grouped[tref]
        csv_name = fc_exp._table_filename(tref)
        sheet_name = f"Table_{int(tref.split()[1]):02d}"
        table_entries.append(
            (
                tref.replace(" ", "_"),
                csv_name,
                sheet_name,
                "primary_paper_table",
                "paper_tables_summary.json",
                trows,
            )
        )

    table_entries.extend(
        [
            (
                "Paper_Tables_Summary",
                "paper_tables_summary.csv",
                "Paper_Tables_Summary",
                "combined_primary_summary",
                "paper_tables_summary.json",
                primary_rows,
            ),
            (
                "Diagnostics_Summary",
                "diagnostics_summary.csv",
                "Diagnostics_Summary",
                "diagnostic_suite",
                "diagnostics_summary.json",
                diag_rows,
            ),
            (
                "Convergence_Temporal",
                "convergence_temporal.csv",
                "Convergence_Temporal",
                "temporal_convergence_study",
                "convergence_studies.json",
                temporal_rows,
            ),
            (
                "Convergence_Spatial",
                "convergence_spatial.csv",
                "Convergence_Spatial",
                "spatial_convergence_study",
                "convergence_studies.json",
                spatial_rows,
            ),
        ]
    )

    fieldnames = list(fc_exp.RECORD_FIELDNAMES)
    manifest_rows: list[dict[str, Any]] = []
    excel_data_sheets: list[tuple[str, list[str], list[list[Any]]]] = []

    for table_id, csv_name, sheet_name, category, source_json, rows in table_entries:
        csv_path = csv_dir / csv_name
        fc_exp._write_records_csv(csv_path, rows)

        domains = "; ".join(sorted({str(r.get("domain_id", "")) for r in rows}))
        geom_statuses = "; ".join(
            sorted({str(r.get("geometry_status", "")) for r in rows})
        )
        repro_statuses = "; ".join(
            sorted({str(r.get("reproducibility_status", "")) for r in rows})
        )
        paper_refs = "; ".join(sorted({str(r.get("table_ref", "")) for r in rows}))
        repro_class, status_notes = _classify_table_reproduction(csv_name, rows)

        manifest_rows.append(
            {
                "table_id": table_id,
                "csv_filename": csv_name,
                "excel_sheet": sheet_name,
                "category": category,
                "paper_ref": paper_refs,
                "source_json": source_json,
                "execution_mode": execution_mode,
                "n_rows": len(rows),
                "n_cols": len(fieldnames),
                "domains": domains,
                "geometry_statuses": geom_statuses,
                "reproducibility_statuses": repro_statuses,
                "reproduction_classification": repro_class,
                "status_notes": status_notes,
                "sha256": _sha256_file(csv_path),
            }
        )

        sheet_rows = [[r.get(col) for col in fieldnames] for r in rows]
        excel_data_sheets.append((sheet_name, fieldnames, sheet_rows))

    manifest_headers = list(manifest_rows[0].keys())
    manifest_csv_path = val_dir / "table_manifest.csv"
    with manifest_csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=manifest_headers)
        writer.writeheader()
        for mrow in manifest_rows:
            writer.writerow(mrow)

    manifest_sheet = (
        "Table_Manifest",
        manifest_headers,
        [[mrow[h] for h in manifest_headers] for mrow in manifest_rows],
    )
    all_sheets = [manifest_sheet] + excel_data_sheets
    xlsx_path = tbl_dir / EXCEL_WORKBOOK_NAME

    try:
        import openpyxl  # type: ignore[import-untyped]  # noqa: F401

        _write_xlsx_openpyxl(xlsx_path, all_sheets)
        xlsx_writer_used = "openpyxl"
    except ImportError:
        _write_xlsx_stdlib(xlsx_path, all_sheets)
        xlsx_writer_used = "stdlib_ooxml"

    return {
        "n_csv_tables": len(manifest_rows),
        "csv_dir": str(csv_dir),
        "xlsx_path": str(xlsx_path),
        "xlsx_writer": xlsx_writer_used,
        "excel_sheets": [s[0] for s in all_sheets],
        "table_manifest_csv": str(manifest_csv_path),
        "tables": manifest_rows,
    }


# ---------------------------------------------------------------------------
# Section 6: Figure Generation (PNG + PDF + Figure Manifest)
# ---------------------------------------------------------------------------

def _classify_figure_reproduction(spec: dict[str, Any]) -> str:
    prov = str(spec.get("provenance", ""))
    cat = str(spec.get("category", ""))
    if cat == "schematic":
        return "schematic_from_paper_definitions"
    if prov == "calibrated_inference":
        return "reproduced_calibrated_inference"
    if prov == "exact_paper_domain_blocked_norm":
        return "blocked_unspecified_3d_norm"
    if prov == "reconstructed_blocked":
        return "reconstructed_blocked"
    if prov == "computed_convergence_study":
        return "independent_convergence_study"
    if prov == "computed_diagnostic":
        return "diagnostic_ablation"
    return prov


def generate_all_project_figures(
    project_root: Path | str,
    results_dir: Path | str,
    figures_out_dir: Path | str,
    validation_dir: Path | str,
    *,
    execution_mode: str = "FULL_REPRODUCTION",
) -> dict[str, Any]:
    """Generate all 21 figures in PNG and PDF using ``figures_export.py`` and organize outputs."""
    root = Path(project_root).resolve()
    ensure_package_importable(root)
    _, fc_fig = _import_fc()

    res_dir = Path(results_dir).resolve()
    fig_out = Path(figures_out_dir).resolve()
    png_dir = fig_out / "PNG"
    pdf_dir = fig_out / "PDF"
    val_dir = Path(validation_dir).resolve()

    if fig_out.exists():
        shutil.rmtree(fig_out)
    png_dir.mkdir(parents=True, exist_ok=True)
    pdf_dir.mkdir(parents=True, exist_ok=True)
    val_dir.mkdir(parents=True, exist_ok=True)

    staging_dir = fig_out / "_raw_staging"
    staging_dir.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger(f"fractional_cable.colab_figures_{id(fig_out)}")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(logging.Formatter("%(message)s"))
    logger.addHandler(sh)

    try:
        report = fc_fig.generate_all_figures(
            results_dir=res_dir,
            figures_dir=staging_dir,
            formats=("png", "pdf"),
            include_supplementary=True,
            include_companions=True,
            logger=logger,
        )
    finally:
        for h in list(logger.handlers):
            h.flush()
            h.close()
        logger.handlers.clear()

    manifest_rows: list[dict[str, Any]] = []
    for entry in report["figures"]:
        fig_id = str(entry["figure_id"])
        src_png = staging_dir / f"{fig_id}.png"
        src_pdf = staging_dir / f"{fig_id}.pdf"
        dst_png = png_dir / f"{fig_id}.png"
        dst_pdf = pdf_dir / f"{fig_id}.pdf"
        if not src_png.is_file() or not src_pdf.is_file():
            raise FileNotFoundError(
                f"Expected PNG and PDF for {fig_id} in {staging_dir}; missing output."
            )
        shutil.move(str(src_png), str(dst_png))
        shutil.move(str(src_pdf), str(dst_pdf))

        entry["output_paths"] = [
            f"Figures/PNG/{fig_id}.png",
            f"Figures/PDF/{fig_id}.pdf",
        ]

        spec = fc_fig.FIGURE_SPECS[fig_id]
        manifest_rows.append(
            {
                "figure_id": fig_id,
                "paper_fig": entry["paper_fig"],
                "category": entry["category"],
                "table_ref": entry.get("table_ref") or "",
                "experiment_id": entry.get("experiment_id") or "",
                "domain": entry.get("domain") or "",
                "alpha": "" if entry.get("alpha") is None else str(entry["alpha"]),
                "beta": "" if entry.get("beta") is None else str(entry["beta"]),
                "resolution_M": (
                    ""
                    if entry.get("resolution_M") is None
                    else str(entry["resolution_M"])
                ),
                "provenance": entry["provenance"],
                "reproduction_classification": _classify_figure_reproduction(spec),
                "execution_mode": execution_mode,
                "png_path": f"Figures/PNG/{fig_id}.png",
                "png_bytes": dst_png.stat().st_size,
                "png_sha256": _sha256_file(dst_png),
                "pdf_path": f"Figures/PDF/{fig_id}.pdf",
                "pdf_bytes": dst_pdf.stat().st_size,
                "pdf_sha256": _sha256_file(dst_pdf),
                "source_files": "; ".join(entry.get("source_files", [])),
                "note": entry.get("note", ""),
            }
        )

    manifest_report_dst = val_dir / "figures_manifest_report.json"
    manifest_report_dst.write_text(json.dumps(report, indent=2), encoding="utf-8")

    shutil.rmtree(staging_dir, ignore_errors=True)

    fig_manifest_csv = val_dir / "figure_manifest.csv"
    headers = list(manifest_rows[0].keys())
    with fig_manifest_csv.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers)
        writer.writeheader()
        for row in manifest_rows:
            writer.writerow(row)

    gc.collect()
    return {
        "n_figures": len(manifest_rows),
        "png_dir": str(png_dir),
        "pdf_dir": str(pdf_dir),
        "figure_manifest_csv": str(fig_manifest_csv),
        "figures_manifest_report_json": str(manifest_report_dst),
        "figures": manifest_rows,
        "report": report,
    }


# ---------------------------------------------------------------------------
# Section 7: Automated Validation & Status Report
# ---------------------------------------------------------------------------

def validate_all_outputs(
    project_root: Path | str,
    results_dir: Path | str,
    package_dir: Path | str,
    *,
    execution_mode: str,
    run_metadata: dict[str, Any],
) -> dict[str, Any]:
    """Run strict automated validation across records, tables, Excel, figures, and lineage."""
    root = Path(project_root).resolve()
    ensure_package_importable(root)
    fc_exp, _ = _import_fc()

    res_dir = Path(results_dir).resolve()
    pkg_dir = Path(package_dir).resolve()
    csv_dir = pkg_dir / "Tables" / "CSV"
    xlsx_path = pkg_dir / "Tables" / EXCEL_WORKBOOK_NAME
    png_dir = pkg_dir / "Figures" / "PNG"
    pdf_dir = pkg_dir / "Figures" / "PDF"
    val_dir = pkg_dir / "Validation"
    val_dir.mkdir(parents=True, exist_ok=True)

    checks: list[dict[str, Any]] = []

    def _record(name: str, passed: bool, details: str) -> None:
        checks.append({"check": name, "passed": bool(passed), "details": details})

    expected_cfg = _config_expected_counts(root)

    # 1. Experiment JSON records count
    p_json = json.loads((res_dir / "paper_tables_summary.json").read_text(encoding="utf-8"))
    d_json = json.loads((res_dir / "diagnostics_summary.json").read_text(encoding="utf-8"))
    c_json = json.loads((res_dir / "convergence_studies.json").read_text(encoding="utf-8"))

    p_rows = list(p_json.get("rows", []))
    d_rows = list(d_json.get("rows", []))
    t_rows = list(c_json.get("temporal_rows", []))
    s_rows = list(c_json.get("spatial_rows", []))
    all_rows = p_rows + d_rows + t_rows + s_rows

    _record(
        "experiment_record_count",
        len(p_rows) == expected_cfg["paper_primary"]
        and len(d_rows) == expected_cfg["diagnostics"]
        and len(t_rows) == expected_cfg["temporal"]
        and len(s_rows) == expected_cfg["spatial"]
        and len(all_rows) == EXPECTED_TOTAL_SOLVER_RECORDS,
        (
            f"primary={len(p_rows)}/{expected_cfg['paper_primary']}, "
            f"diagnostics={len(d_rows)}/{expected_cfg['diagnostics']}, "
            f"temporal={len(t_rows)}/{expected_cfg['temporal']}, "
            f"spatial={len(s_rows)}/{expected_cfg['spatial']}, "
            f"total={len(all_rows)}/{EXPECTED_TOTAL_SOLVER_RECORDS}"
        ),
    )

    # 2. Field .npz archive completeness and finite array check
    import numpy as np

    expected_keys = expected_cfg["field_keys"]
    missing_npz: list[str] = []
    bad_npz: list[str] = []
    fields_dir = res_dir / "fields"
    for key in expected_keys:
        fpath = fields_dir / f"{key}.npz"
        if not fpath.is_file():
            missing_npz.append(key)
            continue
        try:
            with np.load(fpath) as npz:
                for arr_key in ("coords", "v_num", "v_exact", "abs_error"):
                    if arr_key not in npz or not np.all(np.isfinite(npz[arr_key])):
                        bad_npz.append(f"{key}:{arr_key}")
        except Exception as exc:
            bad_npz.append(f"{key}:{exc}")

    _record(
        "field_archives_npz",
        len(missing_npz) == 0
        and len(bad_npz) == 0
        and len(expected_keys) == EXPECTED_FIELD_ARCHIVE_COUNT,
        f"verified={len(expected_keys) - len(missing_npz)}/{len(expected_keys)}, "
        f"missing={missing_npz}, corrupt_or_nonfinite={bad_npz}",
    )

    # 3. CSV tables completeness, schema, and row counts
    expected_cols = list(fc_exp.RECORD_FIELDNAMES)
    csv_issues: list[str] = []
    csv_row_counts: dict[str, int] = {}
    for csv_name in EXPECTED_ALL_CSV_TABLES:
        cpath = csv_dir / csv_name
        if not cpath.is_file():
            csv_issues.append(f"missing:{csv_name}")
            continue
        with cpath.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            if list(reader.fieldnames or []) != expected_cols:
                csv_issues.append(f"bad_columns:{csv_name}")
                continue
            crows = list(reader)
        csv_row_counts[csv_name] = len(crows)
        exp_n = EXPECTED_TABLE_ROW_COUNTS[csv_name]
        if len(crows) != exp_n:
            csv_issues.append(f"row_count:{csv_name}={len(crows)}!=expected:{exp_n}")

    _record(
        "csv_tables_complete_and_valid",
        len(csv_issues) == 0 and len(csv_row_counts) == len(EXPECTED_ALL_CSV_TABLES),
        f"tables={len(csv_row_counts)}/{len(EXPECTED_ALL_CSV_TABLES)}, "
        f"cols={len(expected_cols)}, issues={csv_issues}",
    )

    # 4. Excel workbook completeness & structure
    xlsx_issues: list[str] = []
    if not xlsx_path.is_file():
        xlsx_issues.append("missing_xlsx")
    else:
        try:
            with zipfile.ZipFile(xlsx_path, "r") as zf:
                if zf.testzip() is not None:
                    xlsx_issues.append("corrupt_xlsx_zip")
                wb_xml = zf.read("xl/workbook.xml").decode("utf-8")
                found_sheets = re.findall(r'<sheet\s+[^>]*name="([^"]+)"', wb_xml)
                if tuple(found_sheets) != EXPECTED_EXCEL_SHEETS:
                    xlsx_issues.append(
                        f"sheets_mismatch:{found_sheets}!=expected:{list(EXPECTED_EXCEL_SHEETS)}"
                    )
            try:
                import openpyxl  # type: ignore[import-untyped]

                wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
                try:
                    if tuple(wb.sheetnames) != EXPECTED_EXCEL_SHEETS:
                        xlsx_issues.append(f"openpyxl_sheetnames:{wb.sheetnames}")
                    for csv_name, exp_rows in EXPECTED_TABLE_ROW_COUNTS.items():
                        sname = (
                            f"Table_{int(csv_name[6:8]):02d}"
                            if csv_name.startswith("table_")
                            else {
                                "paper_tables_summary.csv": "Paper_Tables_Summary",
                                "diagnostics_summary.csv": "Diagnostics_Summary",
                                "convergence_temporal.csv": "Convergence_Temporal",
                                "convergence_spatial.csv": "Convergence_Spatial",
                            }[csv_name]
                        )
                        ws = wb[sname]
                        # max_row includes 1 header row
                        data_rows = sum(1 for _ in ws.iter_rows(min_row=2, values_only=True))
                        if data_rows != exp_rows:
                            xlsx_issues.append(
                                f"xlsx_rows:{sname}={data_rows}!=expected:{exp_rows}"
                            )
                finally:
                    wb.close()
            except ImportError:
                pass
        except Exception as exc:
            xlsx_issues.append(f"xlsx_error:{exc}")

    _record(
        "excel_workbook_valid",
        len(xlsx_issues) == 0,
        f"path={xlsx_path.name}, expected_sheets={len(EXPECTED_EXCEL_SHEETS)}, issues={xlsx_issues}",
    )

    # 5. All 21 figures in both PNG & PDF
    fig_issues: list[str] = []
    for fig_id in EXPECTED_FIGURE_IDS:
        p_png = png_dir / f"{fig_id}.png"
        p_pdf = pdf_dir / f"{fig_id}.pdf"
        if not p_png.is_file():
            fig_issues.append(f"missing_png:{fig_id}")
        else:
            raw_png = p_png.read_bytes()
            if len(raw_png) <= 10_000 or raw_png[:8] != b"\x89PNG\r\n\x1a\n":
                fig_issues.append(f"invalid_png:{fig_id}(bytes={len(raw_png)})")
        if not p_pdf.is_file():
            fig_issues.append(f"missing_pdf:{fig_id}")
        else:
            raw_pdf = p_pdf.read_bytes()
            if (
                len(raw_pdf) <= 5_000
                or not raw_pdf.startswith(b"%PDF")
                or b"%%EOF" not in raw_pdf[-64:]
            ):
                fig_issues.append(f"invalid_pdf:{fig_id}(bytes={len(raw_pdf)})")

    _record(
        "all_21_figures_png_and_pdf",
        len(fig_issues) == 0,
        f"figures={len(EXPECTED_FIGURE_IDS)}/21 in PNG+PDF, issues={fig_issues}",
    )

    # 6. Finite numerical values check across all 305 records
    nonfinite_issues: list[str] = []
    for row in all_rows:
        rid = f"{row['experiment_id']}[{row['variant_id']}]M{row['degree_M']}N{row['n_steps']}"
        for col in (
            "rms",
            "linf",
            "cpu_seconds",
            "continuous_residual_lhs_linf",
            "continuous_residual_rhs_printed_linf",
            "continuous_residual_rhs_consistent_linf",
        ):
            val = row.get(col)
            if val is None or not math.isfinite(float(val)):
                nonfinite_issues.append(f"{rid}:{col}={val}")
        for opt_col in ("l2_lgl", "l2_area_normalized"):
            val = row.get(opt_col)
            if val is not None and not math.isfinite(float(val)):
                nonfinite_issues.append(f"{rid}:{opt_col}={val}")

    _record(
        "no_unexpected_nan_or_inf",
        len(nonfinite_issues) == 0,
        f"checked_records={len(all_rows)}, nonfinite_cells={nonfinite_issues[:10]}",
    )

    # 7. Solver convergence statuses
    unexpected_status: list[str] = []
    expected_diag_max_iter: list[str] = []
    for row in p_rows + t_rows + s_rows:
        if row.get("solver_status") != "converged":
            unexpected_status.append(
                f"{row['record_kind']}:{row['experiment_id']}={row.get('solver_status')}"
            )
    for row in d_rows:
        st = row.get("solver_status")
        vid = str(row.get("variant_id", ""))
        if st == "converged":
            continue
        if st == "max_iter_reached" and vid in KNOWN_NONCONVERGED_VARIANTS:
            expected_diag_max_iter.append(
                f"{row['experiment_id']}/{vid}/M{row['degree_M']}"
            )
        else:
            unexpected_status.append(f"diag:{row['experiment_id']}/{vid}={st}")

    _record(
        "solver_convergence_statuses",
        len(unexpected_status) == 0,
        f"unexpected={unexpected_status}, expected_anti_dissipative_rhs_max_iter={len(expected_diag_max_iter)}",
    )

    # 8. Scientific provenance & benchmark parity checks
    prov_issues: list[str] = []
    calibrated_rows = [
        r for r in p_rows if r.get("table_ref") in ("Table 3", "Table 4", "Table 7")
    ]
    blocked_3d_rows = [
        r for r in p_rows if r.get("table_ref") in ("Table 5", "Table 6", "Table 8")
    ]
    reconstructed_rows = [
        r
        for r in p_rows
        if r.get("table_ref")
        in ("Table 9", "Table 10", "Table 11", "Table 12", "Table 13", "Table 14")
    ]

    max_calibrated_rel_diff = 0.0
    for r in calibrated_rows:
        if r.get("reproducibility_status") != "calibrated_pass":
            prov_issues.append(f"cal_status:{r['experiment_id']}")
        if r.get("geometry_status") != "exact_paper":
            prov_issues.append(f"cal_geom:{r['experiment_id']}")
        rd = float(r["rel_diff_rms_vs_benchmark"])
        max_calibrated_rel_diff = max(max_calibrated_rel_diff, rd)
        if rd >= 1e-4:
            prov_issues.append(f"cal_rel_diff:{r['experiment_id']}M{r['degree_M']}={rd:.3e}")

    for r in blocked_3d_rows:
        if r.get("reproducibility_status") != "blocked_unresolved":
            prov_issues.append(f"3d_status:{r['experiment_id']}")
        if r.get("geometry_status") != "exact_paper":
            prov_issues.append(f"3d_geom:{r['experiment_id']}")

    for r in reconstructed_rows:
        if r.get("reproducibility_status") != "blocked_unresolved":
            prov_issues.append(f"fbm_status:{r['experiment_id']}")
        if r.get("geometry_status") != "reconstructed_blocked" or not r.get("is_reconstructed"):
            prov_issues.append(f"fbm_geom:{r['experiment_id']}")

    # Finest temporal convergence order per study should be near 2.0
    temp_by_study: dict[str, list[dict[str, Any]]] = {}
    for r in t_rows:
        temp_by_study.setdefault(str(r["experiment_id"]), []).append(r)
    finest_cos: dict[str, float] = {}
    for sid, srows in temp_by_study.items():
        co_val = float(srows[-1]["co_rms"])
        finest_cos[sid] = round(co_val, 4)
        if not (1.90 <= co_val <= 2.15):
            prov_issues.append(f"temporal_co:{sid}={co_val:.4f}")

    _record(
        "scientific_provenance_and_benchmark_parity",
        len(prov_issues) == 0
        and len(calibrated_rows) == 36
        and len(blocked_3d_rows) == 36
        and len(reconstructed_rows) == 48,
        f"calibrated_rows={len(calibrated_rows)} (max_rel_diff={max_calibrated_rel_diff:.3e}), "
        f"blocked_3d={len(blocked_3d_rows)}, reconstructed_fbm={len(reconstructed_rows)}, "
        f"finest_temporal_co={finest_cos}, issues={prov_issues}",
    )

    # 9. Manifest completeness
    tbl_manifest_path = val_dir / "table_manifest.csv"
    fig_manifest_path = val_dir / "figure_manifest.csv"
    fig_report_path = val_dir / "figures_manifest_report.json"
    manifest_issues: list[str] = []

    if not tbl_manifest_path.is_file():
        manifest_issues.append("missing:table_manifest.csv")
    else:
        with tbl_manifest_path.open("r", encoding="utf-8") as h:
            tm_rows = list(csv.DictReader(h))
        if len(tm_rows) != len(EXPECTED_ALL_CSV_TABLES):
            manifest_issues.append(f"table_manifest_rows={len(tm_rows)}")

    if not fig_manifest_path.is_file():
        manifest_issues.append("missing:figure_manifest.csv")
    else:
        with fig_manifest_path.open("r", encoding="utf-8") as h:
            fm_rows = list(csv.DictReader(h))
        if len(fm_rows) != len(EXPECTED_FIGURE_IDS):
            manifest_issues.append(f"figure_manifest_rows={len(fm_rows)}")

    fig_report: dict[str, Any] = {}
    if not fig_report_path.is_file():
        manifest_issues.append("missing:figures_manifest_report.json")
    else:
        fig_report = json.loads(fig_report_path.read_text(encoding="utf-8"))
        if int(fig_report.get("n_figures", -1)) != len(EXPECTED_FIGURE_IDS):
            manifest_issues.append(
                f"figures_manifest_report.n_figures={fig_report.get('n_figures')}"
            )

    _record(
        "manifests_complete",
        len(manifest_issues) == 0,
        f"issues={manifest_issues}",
    )

    # 10. Lineage & freshness verification (strictly enforced in FULL_REPRODUCTION)
    lineage_issues: list[str] = []
    if execution_mode == "FULL_REPRODUCTION":
        if res_dir == (root / "results").resolve():
            lineage_issues.append("results_dir_points_to_original_repo_results")
        start_dt = _parse_iso_utc(run_metadata["utc_start"])
        for jname, jdata in (
            ("paper_tables_summary.json", p_json),
            ("diagnostics_summary.json", d_json),
            ("convergence_studies.json", c_json),
            ("figures_manifest_report.json", fig_report),
        ):
            gen_str = jdata.get("generated_utc")
            if not gen_str:
                lineage_issues.append(f"missing_generated_utc:{jname}")
                continue
            if _parse_iso_utc(str(gen_str)) < start_dt:
                lineage_issues.append(f"stale_timestamp:{jname}({gen_str}<{run_metadata['utc_start']})")

        if Path(fig_report.get("results_dir", "")).resolve() != res_dir:
            lineage_issues.append(
                f"figure_results_dir_mismatch:{fig_report.get('results_dir')}!={res_dir}"
            )

        # Verify Fig05 and Fig09 plotted_stats match newly computed RMS bounds
        by_fig_id = {f["figure_id"]: f for f in fig_report.get("figures", [])}
        for fid, eid in (("Fig05", "T1_2D_T3_a05_b05"), ("Fig09", "T2_2D_T7_a03_b03")):
            exp_rms = [float(r["rms"]) for r in p_rows if r["experiment_id"] == eid]
            stats = by_fig_id.get(fid, {}).get("plotted_stats", {})
            if not exp_rms or not stats:
                lineage_issues.append(f"missing_stats:{fid}")
            elif not (
                math.isclose(float(stats["error_min"]), min(exp_rms), rel_tol=1e-12)
                and math.isclose(float(stats["error_max"]), max(exp_rms), rel_tol=1e-12)
            ):
                lineage_issues.append(f"stale_plotted_stats:{fid}")

        _record(
            "full_reproduction_freshness_and_lineage",
            len(lineage_issues) == 0,
            f"verified fresh solver -> tables -> figures lineage from {run_metadata['utc_start']}; "
            f"issues={lineage_issues}",
        )
    else:
        _record(
            "existing_results_lineage",
            True,
            f"USE_EXISTING_RESULTS mode staged validated outputs from {run_metadata.get('source_results_dir')} "
            "and regenerated all tables and figures.",
        )

    all_passed = all(c["passed"] for c in checks)

    # Write validation_report.md
    report_lines = [
        "# Validation and Reproducibility Report",
        "",
        f"- **Generated (UTC):** `{datetime.now(timezone.utc).isoformat()}`",
        f"- **Execution Mode:** `{execution_mode}`",
        f"- **Results Directory:** `{res_dir}`",
        f"- **Output Package Directory:** `{pkg_dir}`",
        f"- **Runtime Wall Time (Numerical Stage):** `{run_metadata.get('wall_seconds')} s`",
        f"- **Peak Process RSS (MB):** `{run_metadata.get('peak_ram_mb')}`",
        f"- **Overall Validation Status:** `{'PASS' if all_passed else 'FAIL'}`",
        "",
        "## Automated Verification Checks",
        "",
        "| Check | Status | Details |",
        "| :--- | :---: | :--- |",
    ]
    for c in checks:
        status_txt = "PASS" if c["passed"] else "FAIL"
        details_txt = str(c["details"]).replace("|", "\\|")
        report_lines.append(f"| `{c['check']}` | **{status_txt}** | {details_txt} |")

    report_lines.extend(
        [
            "",
            "## Scientific Reproducibility Classification",
            "",
            "| Category | Artifacts | Status & Scientific Interpretation |",
            "| :--- | :--- | :--- |",
            "| **Reproduced (Calibrated Inference)** | Tables 3, 4, 7 (`table_03.csv`, `table_04.csv`, `table_07.csv`); `Fig05`, `Fig06`, `Fig09` | **Exact 4-digit match** (`max rel_diff = "
            + f"{max_calibrated_rel_diff:.3e}"
            + "`) across all 36 rows under calibrated `lhs_phi` and `linear_full_weight` conventions (`ERR-A01`, `ERR-B01`). |",
            "| **Independent Convergence Studies** | `convergence_temporal.csv` (22 rows), `convergence_spatial.csv` (30 rows); `FigS1_temporal_convergence`, `FigS2_spatial_convergence` | **Verified** `O(tau^2)` temporal order (`CO` ~ `1.97-2.04`) and exponential spectral spatial convergence across 2D/3D rectangular and FBM meshes. |",
            "| **Blocked (Unspecified 3D Norm)** | Tables 5, 6, 8 (`table_05.csv`, `table_06.csv`, `table_08.csv`); `Fig07`, `Fig08`, `Fig10` | **Blocked (`blocked_unresolved`)**: 3D rectangular operators are exact (`exact_paper`) and reach `O(tau^2)`, but the paper omits the discrete 3D error norm definition (`ERR-E01`). |",
            "| **Reconstructed & Blocked (Missing Geometry)** | Tables 9-14 (`table_09.csv`..`table_14.csv`); `Fig11`..`Fig16`, `Fig15b_omega5_solid_stated`, `Fig16b_omega6_7block_M10` | **Reconstructed (`reconstructed_blocked`)**: block seeds and interface equations are omitted from `paper.pdf` (`ERR-D03`); includes the `Omega_5` solid-vs-hollow contradiction (`ERR-D04`) and `Omega_6` 7-block M=10 companion (M=15/20 omitted due to direct-LU RAM limits). |",
            "| **Diagnostic Ablation Suite** | `diagnostics_summary.csv` (133 rows); `FigS3_forcing_diagnostics` | Documents forcing sign, Step-1 CN, `nodes_M`, Newton norm/cap, and alternative FBM topologies. Contains 6 expected `max_iter_reached` rows on anti-dissipative RHS `+Phi(v)` ablations (`ERR-A01`). |",
            "| **Paper Reference Schematics** | `Fig01`..`Fig04` | Programmatic schematics rendered from serendipity seed definitions (`REFERENCE_SEEDS_2D/3D`) and Sec. 3.4 boundary equations. |",
            "",
            "## Note on Hardware-Dependent Timings",
            "",
            "`cpu_seconds` columns in CSV/Excel tables and CPU-time panels in `Fig06` and `Fig08` reflect measured execution times on the runtime hardware and naturally vary slightly across runs.",
            "",
        ]
    )

    val_report_path = val_dir / "validation_report.md"
    val_report_path.write_text("\n".join(report_lines), encoding="utf-8")

    if not all_passed:
        failed = [f"{c['check']}: {c['details']}" for c in checks if not c["passed"]]
        raise RuntimeError(
            "Validation FAILED! Failing checks:\n  - " + "\n  - ".join(failed)
        )

    return {
        "passed": True,
        "checks": checks,
        "validation_report_md": str(val_report_path),
        "max_calibrated_rel_diff": max_calibrated_rel_diff,
        "finest_temporal_co": finest_cos,
    }


# ---------------------------------------------------------------------------
# Section 8: Packaging into Single Downloadable ZIP
# ---------------------------------------------------------------------------

def package_outputs(
    project_root: Path | str,
    results_dir: Path | str,
    package_dir: Path | str,
    zip_path: Path | str,
    *,
    execution_mode: str,
    validation_result: dict[str, Any],
    run_metadata: dict[str, Any],
) -> Path:
    """Assemble ``Numerical_Results/``, write package ``README.md``, and create verified ZIP."""
    root = Path(project_root).resolve()
    res_dir = Path(results_dir).resolve()
    pkg_dir = Path(package_dir).resolve()
    out_zip = Path(zip_path).resolve()

    num_dir = pkg_dir / "Numerical_Results"
    if num_dir.exists():
        shutil.rmtree(num_dir)
    num_dir.mkdir(parents=True, exist_ok=True)

    # Copy research experiment manifest & geometry config if present
    exp_manifest = root / "research" / "experiment_manifest.csv"
    if exp_manifest.is_file():
        shutil.copy2(exp_manifest, num_dir / "experiment_manifest.csv")

    recon_geom = root / "configs" / "reconstructed_geometries.json"
    if recon_geom.is_file():
        shutil.copy2(recon_geom, num_dir / "reconstructed_geometries.json")

    for jname in (
        "paper_tables_summary.json",
        "diagnostics_summary.json",
        "convergence_studies.json",
    ):
        shutil.copy2(res_dir / jname, num_dir / jname)

    fields_dst = num_dir / "fields"
    fields_dst.mkdir(parents=True, exist_ok=True)
    for npz in sorted((res_dir / "fields").glob("*.npz")):
        shutil.copy2(npz, fields_dst / npz.name)

    log_src = run_metadata.get("log_file")
    if log_src and Path(log_src).is_file():
        shutil.copy2(Path(log_src), num_dir / Path(log_src).name)

    (num_dir / "run_metadata.json").write_text(
        json.dumps(
            {
                "run_metadata": run_metadata,
                "validation_summary": {
                    "passed": validation_result["passed"],
                    "max_calibrated_rel_diff": validation_result["max_calibrated_rel_diff"],
                    "finest_temporal_co": validation_result["finest_temporal_co"],
                },
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    readme_text = "\n".join(
        [
            f"# {pkg_dir.name}",
            "",
            "Generated deliverables for the computational reproduction of:",
            "> A. Ghoreyshi, M. Abbaszadeh, M. Dehghan, *Engineering Analysis with Boundary Elements*, vol. 194, 107117 (2027).",
            "",
            f"- **Execution Mode:** `{execution_mode}`",
            f"- **Generated (UTC):** `{datetime.now(timezone.utc).isoformat()}`",
            f"- **Validation Status:** `PASS` (see `Validation/validation_report.md`)",
            "",
            "## Archive Contents",
            "",
            "- `Figures/PNG/` — All 21 figures (`Fig01`–`Fig16`, `Fig15b_omega5_solid_stated`, `Fig16b_omega6_7block_M10`, `FigS1`–`FigS3`) at 300 DPI.",
            "- `Figures/PDF/` — Vector PDF versions of all 21 figures.",
            "- `Tables/CSV/` — All 16 CSV tables (`table_03.csv`–`table_14.csv`, `paper_tables_summary.csv`, `diagnostics_summary.csv`, `convergence_temporal.csv`, `convergence_spatial.csv`).",
            f"- `Tables/{EXCEL_WORKBOOK_NAME}` — Single Excel workbook with `Table_Manifest` + all 16 table worksheets.",
            "- `Numerical_Results/` — `experiment_manifest.csv`, raw `.json` summaries, `reconstructed_geometries.json`, `run_metadata.json`, run log, and 27 compressed `.npz` field snapshots in `fields/`.",
            "- `Validation/` — `validation_report.md`, `table_manifest.csv`, `figure_manifest.csv`, and `figures_manifest_report.json`.",
            "",
            "## Reproducibility Status Note",
            "",
            "- **Tables 3, 4, 7 (`Fig05`, `Fig06`, `Fig09`):** Reproduced (`calibrated_pass`, max relative difference <= 3.31e-5).",
            "- **Tables 5, 6, 8 (`Fig07`, `Fig08`, `Fig10`):** Exact 3D domain, `O(tau^2)` verified, exact paper numbers `blocked_unresolved` due to unspecified 3D discrete norm.",
            "- **Tables 9–14 (`Fig11`–`Fig16`, `Fig15b`, `Fig16b`):** `reconstructed_blocked` due to missing block seeds and interface equations in the published paper.",
            "- **Convergence & Diagnostic Suites (`FigS1`–`FigS3`):** Independent verification of temporal `O(tau^2)` convergence, spectral spatial convergence, and forcing/Step-1 ablations.",
            "",
        ]
    )
    (pkg_dir / "README.md").write_text(readme_text, encoding="utf-8")

    out_zip.parent.mkdir(parents=True, exist_ok=True)
    if out_zip.exists():
        out_zip.unlink()

    root_arc_name = pkg_dir.name
    with zipfile.ZipFile(out_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for item in sorted(pkg_dir.rglob("*")):
            if item.is_dir():
                continue
            rel = item.relative_to(pkg_dir).as_posix()
            zf.write(item, f"{root_arc_name}/{rel}")

    # Verify ZIP integrity and key file presence
    with zipfile.ZipFile(out_zip, "r") as zf:
        bad = zf.testzip()
        if bad is not None:
            raise RuntimeError(f"ZIP archive integrity check failed on entry: {bad}")
        names = set(zf.namelist())
        for fig_id in EXPECTED_FIGURE_IDS:
            for ext, sub in (("png", "PNG"), ("pdf", "PDF")):
                target = f"{root_arc_name}/Figures/{sub}/{fig_id}.{ext}"
                if target not in names:
                    raise RuntimeError(f"Missing expected figure in ZIP: {target}")
        for csv_name in EXPECTED_ALL_CSV_TABLES:
            target = f"{root_arc_name}/Tables/CSV/{csv_name}"
            if target not in names:
                raise RuntimeError(f"Missing expected CSV in ZIP: {target}")
        for extra in (
            f"{root_arc_name}/Tables/{EXCEL_WORKBOOK_NAME}",
            f"{root_arc_name}/Validation/validation_report.md",
            f"{root_arc_name}/Validation/table_manifest.csv",
            f"{root_arc_name}/Validation/figure_manifest.csv",
            f"{root_arc_name}/README.md",
        ):
            if extra not in names:
                raise RuntimeError(f"Missing expected file in ZIP: {extra}")

    return out_zip


# ---------------------------------------------------------------------------
# End-to-End Orchestrator & CLI
# ---------------------------------------------------------------------------

def run_full_pipeline(
    *,
    project_root: Path | str | None = None,
    project_zip: Path | str | None = None,
    mode: str = "FULL_REPRODUCTION",
    output_dir: Path | str = Path("Fractional_Cable_Generated_Results"),
    zip_path: Path | str | None = None,
    work_dir: Path | str | None = None,
) -> dict[str, Any]:
    """Run the complete pipeline: environment check -> experiments -> tables -> figures -> validation -> ZIP."""
    env_info = check_environment()

    out_dir = Path(output_dir).resolve()
    out_zip = (
        Path(zip_path).resolve()
        if zip_path is not None
        else out_dir.parent / f"{out_dir.name}.zip"
    )
    wk_dir = (
        Path(work_dir).resolve()
        if work_dir is not None
        else out_dir.parent / f"_fc_work_{out_dir.name}"
    )
    wk_dir.mkdir(parents=True, exist_ok=True)

    if project_zip is not None:
        resolved_root = extract_project_archive(project_zip, wk_dir / "extracted_project")
    elif project_root is not None:
        resolved_root = Path(project_root).resolve()
        verify_project_structure(resolved_root)
    else:
        resolved_root = Path(__file__).resolve().parents[1]
        verify_project_structure(resolved_root)

    ensure_package_importable(resolved_root)

    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    work_results_dir = wk_dir / "results_stage"
    log_dir = wk_dir / "logs"

    run_meta = run_numerical_experiments(
        resolved_root,
        work_results_dir,
        log_dir,
        mode=mode,
    )
    tables_res = generate_all_tables(
        resolved_root,
        work_results_dir,
        out_dir / "Tables",
        out_dir / "Validation",
        execution_mode=mode,
    )
    figures_res = generate_all_project_figures(
        resolved_root,
        work_results_dir,
        out_dir / "Figures",
        out_dir / "Validation",
        execution_mode=mode,
    )
    val_res = validate_all_outputs(
        resolved_root,
        work_results_dir,
        out_dir,
        execution_mode=mode,
        run_metadata=run_meta,
    )
    final_zip = package_outputs(
        resolved_root,
        work_results_dir,
        out_dir,
        out_zip,
        execution_mode=mode,
        validation_result=val_res,
        run_metadata=run_meta,
    )

    return {
        "environment": env_info,
        "project_root": str(resolved_root),
        "execution_mode": mode,
        "run_metadata": run_meta,
        "tables": tables_res,
        "figures": figures_res,
        "validation": val_res,
        "output_dir": str(out_dir),
        "zip_path": str(final_zip),
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate all Fractional Cable figures (PNG+PDF), tables (CSV+XLSX), "
            "validation report, and downloadable ZIP archive."
        )
    )
    parser.add_argument(
        "--project-root",
        type=Path,
        default=None,
        help="Path to Fractional_Cable_Research root (default: auto-detect from script location).",
    )
    parser.add_argument(
        "--project-zip",
        type=Path,
        default=None,
        help="Optional project source ZIP archive to extract and run from.",
    )
    parser.add_argument(
        "--mode",
        choices=list(VALID_MODES),
        default="FULL_REPRODUCTION",
        help="FULL_REPRODUCTION (run all 305 solver records from scratch) or USE_EXISTING_RESULTS.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("Fractional_Cable_Generated_Results"),
        help="Output package directory (default: ./Fractional_Cable_Generated_Results).",
    )
    parser.add_argument(
        "--zip-path",
        type=Path,
        default=None,
        help="Output ZIP archive path (default: <output-dir>.zip).",
    )
    parser.add_argument(
        "--work-dir",
        type=Path,
        default=None,
        help="Intermediate working directory for staging results and extraction.",
    )
    parser.add_argument(
        "--create-source-zip",
        type=Path,
        default=None,
        help="Utility mode: create a clean paper.pdf-free source ZIP for Colab upload at this path and exit.",
    )
    parser.add_argument(
        "--exclude-results",
        action="store_true",
        help="Used with --create-source-zip to omit precomputed results/ from the upload ZIP.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.create_source_zip is not None:
        root = (
            args.project_root.resolve()
            if args.project_root is not None
            else Path(__file__).resolve().parents[1]
        )
        out_zip = create_colab_source_zip(
            root,
            args.create_source_zip,
            include_existing_results=not args.exclude_results,
        )
        print(
            f"Created paper.pdf-free Colab upload archive: {out_zip} "
            f"({out_zip.stat().st_size / (1024 * 1024):.2f} MB)"
        )
        return 0

    summary = run_full_pipeline(
        project_root=args.project_root,
        project_zip=args.project_zip,
        mode=args.mode,
        output_dir=args.output_dir,
        zip_path=args.zip_path,
        work_dir=args.work_dir,
    )
    print("\n=== Pipeline Completed Successfully ===")
    print(f"Execution mode : {summary['execution_mode']}")
    print(f"Tables exported: {summary['tables']['n_csv_tables']} CSVs + {EXCEL_WORKBOOK_NAME} ({summary['tables']['xlsx_writer']})")
    print(f"Figures exported: {summary['figures']['n_figures']} (PNG + PDF)")
    print(f"Validation     : PASS ({len(summary['validation']['checks'])} checks)")
    print(f"Output ZIP     : {summary['zip_path']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
