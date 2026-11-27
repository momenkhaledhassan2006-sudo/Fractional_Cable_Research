"""CLI runner for Milestone 4 numerical experiments, diagnostics, and convergence studies."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import logging
import os
from pathlib import Path
import platform
import shutil
import sys
import time

# Allow running directly as `python scripts/run_experiments.py` without editable install
_REPO_ROOT = Path(__file__).resolve().parents[1]
_SRC_DIR = _REPO_ROOT / "src"
if str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

import numpy as np
import scipy

from fractional_cable.experiments import (
    run_convergence_studies,
    run_paper_manifest,
)


def _get_ram_gb() -> str:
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
                return f"{stat.ullTotalPhys / (1024 ** 3):.2f} GB"
        elif hasattr(os, "sysconf"):
            pages = os.sysconf("SC_PHYS_PAGES")
            page_size = os.sysconf("SC_PAGE_SIZE")
            return f"{(pages * page_size) / (1024 ** 3):.2f} GB"
    except Exception:
        pass
    return "unknown"


def _build_logger(log_file: Path) -> logging.Logger:
    log_file.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("fractional_cable.run_experiments")
    logger.setLevel(logging.INFO)
    logger.handlers.clear()
    logger.propagate = False

    fmt = logging.Formatter("%(asctime)sZ | %(levelname)s | %(message)s")
    fmt.converter = time.gmtime

    fh = logging.FileHandler(log_file, mode="w", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)

    logger.addHandler(fh)
    logger.addHandler(sh)
    return logger


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run paper manifest (Tables 3-14), diagnostics, and separate convergence studies."
    )
    parser.add_argument(
        "--paper-config",
        type=Path,
        default=Path("configs/experiments_paper.json"),
        help="Path to paper experiments JSON config.",
    )
    parser.add_argument(
        "--conv-config",
        type=Path,
        default=Path("configs/convergence_studies.json"),
        help="Path to convergence studies JSON config.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results"),
        help="Directory for CSV/JSON/.npz outputs.",
    )
    parser.add_argument(
        "--log-dir",
        type=Path,
        default=Path("logs"),
        help="Directory for timestamped run logs.",
    )
    parser.add_argument(
        "--only",
        type=str,
        default=None,
        help="Comma-separated experiment_id or variant_id filter.",
    )
    parser.add_argument(
        "--skip-diagnostics",
        action="store_true",
        help="Skip diagnostic suite in paper config.",
    )
    parser.add_argument(
        "--skip-convergence",
        action="store_true",
        help="Skip separate temporal-only and spatial-only convergence studies.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    utc_start = datetime.now(timezone.utc)
    ts_tag = utc_start.strftime("%Y%m%dT%H%M%SZ")
    log_file = args.log_dir / f"run_experiments_{ts_tag}.log"
    latest_log = args.log_dir / "latest_experiments.log"

    logger = _build_logger(log_file)
    t0 = time.perf_counter()

    only_ids = (
        [item.strip() for item in args.only.split(",") if item.strip()]
        if args.only
        else None
    )

    logger.info("=== Fractional Cable Experiment Suite Started ===")
    logger.info("UTC Start: %s", utc_start.isoformat())
    logger.info("Python: %s (%s)", platform.python_version(), sys.executable)
    logger.info("NumPy: %s | SciPy: %s", np.__version__, scipy.__version__)
    logger.info(
        "Platform: %s | Machine: %s | Processor: %s | Logical CPUs: %s | RAM: %s",
        platform.platform(),
        platform.machine(),
        platform.processor(),
        os.cpu_count(),
        _get_ram_gb(),
    )
    logger.info(
        "Args: paper_config=%s, conv_config=%s, output_dir=%s, only=%s, skip_diagnostics=%s, skip_convergence=%s",
        args.paper_config,
        args.conv_config,
        args.output_dir,
        only_ids,
        args.skip_diagnostics,
        args.skip_convergence,
    )

    try:
        manifest_out = run_paper_manifest(
            args.paper_config,
            args.output_dir,
            only_ids=only_ids,
            include_diagnostics=not args.skip_diagnostics,
            logger=logger,
        )
        logger.info(
            "Paper manifest complete: %d primary rows, %d diagnostic rows",
            len(manifest_out["paper_primary"]),
            len(manifest_out["diagnostics"]),
        )

        if not args.skip_convergence and args.conv_config.is_file():
            conv_out = run_convergence_studies(
                args.conv_config,
                args.output_dir,
                only_ids=only_ids,
                logger=logger,
            )
            logger.info(
                "Convergence studies complete: %d temporal rows, %d spatial rows",
                len(conv_out["temporal"]),
                len(conv_out["spatial"]),
            )
    except Exception:
        logger.exception("Experiment suite failed with an unhandled exception")
        for h in list(logger.handlers):
            h.flush()
            h.close()
        shutil.copy2(log_file, latest_log)
        return 1

    elapsed = time.perf_counter() - t0
    utc_end = datetime.now(timezone.utc)
    logger.info("UTC End: %s | Total wall time: %.2fs", utc_end.isoformat(), elapsed)
    logger.info("=== Fractional Cable Experiment Suite Finished ===")

    for h in list(logger.handlers):
        h.flush()
        h.close()
    shutil.copy2(log_file, latest_log)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
