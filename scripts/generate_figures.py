"""CLI runner for Milestone 5 publication-grade figure generation and manifest export."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import logging
from pathlib import Path
import platform
import shutil
import sys
import time

# Allow running directly as `python scripts/generate_figures.py` without editable install
_REPO_ROOT = Path(__file__).resolve().parents[1]
_SRC_DIR = _REPO_ROOT / "src"
if str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

import matplotlib
import numpy as np

from fractional_cable.figures_export import generate_all_figures


def _build_logger(log_file: Path) -> logging.Logger:
    log_file.parent.mkdir(parents=True, exist_ok=True)
    logger = logging.getLogger("fractional_cable.generate_figures")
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
        description="Generate all 16 paper figures plus companions and supplementary plots."
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=Path("results"),
        help="Directory containing computed experiment JSON/CSV/.npz outputs.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=Path("figures"),
        help="Output directory for generated PNG/PDF figures and figures_manifest_report.json.",
    )
    parser.add_argument(
        "--log-dir",
        type=Path,
        default=Path("logs"),
        help="Directory for timestamped figure-generation logs.",
    )
    parser.add_argument(
        "--only",
        type=str,
        default=None,
        help="Comma-separated list of figure IDs to generate (e.g. Fig01,Fig05,Fig15).",
    )
    parser.add_argument(
        "--formats",
        type=str,
        default="png,pdf",
        help="Comma-separated output formats (default: png,pdf).",
    )
    parser.add_argument(
        "--skip-supplementary",
        action="store_true",
        help="Skip supplementary convergence/diagnostic figures (FigS1..FigS3).",
    )
    parser.add_argument(
        "--skip-companions",
        action="store_true",
        help="Skip companion contradiction/comparison figures (Fig15b, Fig16b).",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    utc_start = datetime.now(timezone.utc)
    ts_tag = utc_start.strftime("%Y%m%dT%H%M%SZ")
    log_file = args.log_dir / f"generate_figures_{ts_tag}.log"
    latest_log = args.log_dir / "latest_figures.log"

    logger = _build_logger(log_file)
    t0 = time.perf_counter()

    only_ids = (
        [item.strip() for item in args.only.split(",") if item.strip()]
        if args.only
        else None
    )
    formats = [item.strip() for item in args.formats.split(",") if item.strip()]

    logger.info("=== Fractional Cable Figure Generation Started ===")
    logger.info("UTC Start: %s", utc_start.isoformat())
    logger.info("Python: %s (%s)", platform.python_version(), sys.executable)
    logger.info("NumPy: %s | Matplotlib: %s", np.__version__, matplotlib.__version__)
    logger.info(
        "Args: results_dir=%s, figures_dir=%s, only=%s, formats=%s",
        args.results_dir,
        args.figures_dir,
        only_ids,
        formats,
    )

    try:
        report = generate_all_figures(
            results_dir=args.results_dir,
            figures_dir=args.figures_dir,
            formats=formats,
            only=only_ids,
            include_supplementary=not args.skip_supplementary,
            include_companions=not args.skip_companions,
            logger=logger,
        )
        logger.info("Generated %d figure entries cleanly.", report["n_figures"])
    except Exception:
        logger.exception("Figure generation failed with an unhandled exception")
        for h in list(logger.handlers):
            h.flush()
            h.close()
        shutil.copy2(log_file, latest_log)
        return 1

    elapsed = time.perf_counter() - t0
    utc_end = datetime.now(timezone.utc)
    logger.info("UTC End: %s | Total wall time: %.2fs", utc_end.isoformat(), elapsed)
    logger.info("=== Fractional Cable Figure Generation Finished ===")

    for h in list(logger.handlers):
        h.flush()
        h.close()
    shutil.copy2(log_file, latest_log)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
