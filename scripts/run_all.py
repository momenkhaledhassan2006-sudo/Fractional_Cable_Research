"""Full clean-environment reproduction entry point (tests -> experiments -> figures)."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path
import subprocess
import sys
import time

_REPO_ROOT = Path(__file__).resolve().parents[1]


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="End-to-end clean reproduction: pytest, experiments, and figures."
    )
    parser.add_argument(
        "--skip-tests",
        action="store_true",
        help="Skip running the pytest suite.",
    )
    parser.add_argument(
        "--skip-experiments",
        action="store_true",
        help="Skip running scripts/run_experiments.py (use existing results/).",
    )
    parser.add_argument(
        "--skip-figures",
        action="store_true",
        help="Skip running scripts/generate_figures.py.",
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=Path("results"),
        help="Directory for experiment outputs.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=Path("figures"),
        help="Directory for generated figures.",
    )
    parser.add_argument(
        "--log-dir",
        type=Path,
        default=Path("logs"),
        help="Directory for timestamped run logs.",
    )
    parser.add_argument(
        "--only-experiments",
        type=str,
        default=None,
        help="Optional --only filter forwarded to run_experiments.py.",
    )
    parser.add_argument(
        "--only-figures",
        type=str,
        default=None,
        help="Optional --only filter forwarded to generate_figures.py.",
    )
    parser.add_argument(
        "--formats",
        type=str,
        default="png,pdf",
        help="Comma-separated figure formats forwarded to generate_figures.py.",
    )
    return parser.parse_args(argv)


def _run_step(name: str, cmd: list[str]) -> int:
    print(f"[{datetime.now(timezone.utc).isoformat()}] Running {name}: {' '.join(cmd)}")
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=str(_REPO_ROOT), check=False)
    elapsed = time.perf_counter() - t0
    print(f"[{name}] exited with code {proc.returncode} in {elapsed:.2f}s")
    return int(proc.returncode)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    py = sys.executable

    if not args.skip_tests:
        rc = _run_step(
            "pytest",
            [py, "-B", "-m", "pytest", "-p", "no:cacheprovider", "-v", "tests/"],
        )
        if rc != 0:
            return rc

    if not args.skip_experiments:
        exp_cmd = [
            py,
            "-B",
            str(_REPO_ROOT / "scripts" / "run_experiments.py"),
            "--output-dir",
            str(args.results_dir),
            "--log-dir",
            str(args.log_dir),
        ]
        if args.only_experiments:
            exp_cmd.extend(["--only", args.only_experiments])
        rc = _run_step("run_experiments", exp_cmd)
        if rc != 0:
            return rc

    if not args.skip_figures:
        fig_cmd = [
            py,
            "-B",
            str(_REPO_ROOT / "scripts" / "generate_figures.py"),
            "--results-dir",
            str(args.results_dir),
            "--figures-dir",
            str(args.figures_dir),
            "--log-dir",
            str(args.log_dir),
            "--formats",
            str(args.formats),
        ]
        if args.only_figures:
            fig_cmd.extend(["--only", args.only_figures])
        rc = _run_step("generate_figures", fig_cmd)
        if rc != 0:
            return rc

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
