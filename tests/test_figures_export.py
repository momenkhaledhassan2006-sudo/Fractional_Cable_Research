"""Unit, clean-room AST, anti-hardcoding, and artifact verification tests for Module 11."""

from __future__ import annotations

import ast
import json
from pathlib import Path
import sys

import numpy as np
import pytest

import fractional_cable as fc
from fractional_cable import (
    FIGURE_SPECS,
    generate_all_figures,
    generate_figure,
    marching_tetrahedra_isosurface,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"


def test_figures_export_clean_room_ast_and_no_hardcoded_benchmarks() -> None:
    fig_mod_path = REPO_ROOT / "src" / "fractional_cable" / "figures_export.py"
    src_text = fig_mod_path.read_text(encoding="utf-8")
    tree = ast.parse(src_text, filename=str(fig_mod_path))

    allowed_top = set(sys.stdlib_module_names) | {
        "__future__",
        "numpy",
        "scipy",
        "matplotlib",
        "fractional_cable",
    }
    prohibited_top = {
        "sympy",
        "mpmath",
        "skimage",
        "pyvista",
        "vtk",
        "pandas",
        "seaborn",
        "plotly",
    }

    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                top = alias.name.split(".")[0]
                assert top not in prohibited_top, f"Prohibited import {alias.name}"
                assert top in allowed_top, f"Disallowed import {alias.name}"
        elif isinstance(node, ast.ImportFrom):
            if node.level == 0 and node.module is not None:
                top = node.module.split(".")[0]
                assert top not in prohibited_top, f"Prohibited import {node.module}"
                assert top in allowed_top, f"Disallowed import {node.module}"

    # Verify zero hardcoded benchmark error/CO literals from paper Tables 3, 6, 7, 8..14
    paper_cfg = json.loads(
        (REPO_ROOT / "configs" / "experiments_paper.json").read_text(encoding="utf-8")
    )
    for exp in paper_cfg["paper_experiments"]:
        for val in exp.get("benchmark_l2_errors") or ():
            if val is not None:
                assert str(val) not in src_text, f"Benchmark literal {val} found in figures_export.py"
        for val in exp.get("benchmark_co_values") or ():
            if val is not None:
                assert str(val) not in src_text, f"Benchmark CO literal {val} found in figures_export.py"

    # Verify public exports in __init__.py
    for sym in ("FIGURE_SPECS", "generate_all_figures", "generate_figure", "marching_tetrahedra_isosurface"):
        assert sym in fc.__all__
        assert hasattr(fc, sym)


def test_marching_tetrahedra_isosurface_sphere_accuracy() -> None:
    # Exact unit-ish sphere scalar field f(x,y,z) = x^2 + y^2 + z^2 at level R^2 = 0.25 (R = 0.5)
    grid_1d = np.linspace(-0.8, 0.8, 17, dtype=np.float64)
    xg, yg, zg = np.meshgrid(grid_1d, grid_1d, grid_1d, indexing="ij")
    coords_grid = np.stack([xg, yg, zg], axis=-1)
    vals_grid = xg**2 + yg**2 + zg**2

    tris = marching_tetrahedra_isosurface(coords_grid, vals_grid, level=0.25)
    assert tris.ndim == 3 and tris.shape[1:] == (3, 3)
    assert tris.shape[0] > 100

    pts = tris.reshape(-1, 3)
    radii = np.linalg.norm(pts, axis=1)
    # Linear interpolation on spacing h=0.1 over quadratic r^2 matches R=0.5 within O(h^2)
    assert np.allclose(radii, 0.5, atol=0.015)

    # Empty when level is outside scalar range
    empty_tris = marching_tetrahedra_isosurface(coords_grid, vals_grid, level=10.0)
    assert empty_tris.shape == (0, 3, 3)


def test_generate_schematics_and_representative_computed_figures_to_tmp(tmp_path: Path) -> None:
    if not (RESULTS_DIR / "paper_tables_summary.json").is_file():
        pytest.skip("results/paper_tables_summary.json not present")

    selected = [
        "Fig01",
        "Fig02",
        "Fig03",
        "Fig04",
        "Fig05",
        "Fig07",
        "Fig11",
        "Fig15",
        "Fig16",
        "FigS1_temporal_convergence",
    ]
    report = generate_all_figures(
        results_dir=RESULTS_DIR,
        figures_dir=tmp_path,
        formats=("png", "pdf"),
        only=selected,
    )
    assert report["n_figures"] == len(selected)
    assert (tmp_path / "figures_manifest_report.json").is_file()

    for fig_id in selected:
        png_path = tmp_path / f"{fig_id}.png"
        pdf_path = tmp_path / f"{fig_id}.pdf"
        assert png_path.is_file() and png_path.stat().st_size > 10_000
        assert pdf_path.is_file() and pdf_path.stat().st_size > 5_000
        assert png_path.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
        assert pdf_path.read_bytes()[:4] == b"%PDF"

    # Unknown figure_id raises KeyError
    with pytest.raises(KeyError):
        generate_figure("Fig99_nonexistent", results_dir=RESULTS_DIR, figures_dir=tmp_path)


def test_all_16_generated_figures_and_manifest_present_on_disk() -> None:
    manifest_path = FIGURES_DIR / "figures_manifest_report.json"
    if not manifest_path.is_file():
        pytest.skip("figures/figures_manifest_report.json not present")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    by_id = {entry["figure_id"]: entry for entry in manifest["figures"]}
    for idx in range(1, 17):
        fig_id = f"Fig{idx:02d}"
        assert fig_id in FIGURE_SPECS
        assert fig_id in by_id, f"{fig_id} missing from figures_manifest_report.json"
        png_path = FIGURES_DIR / f"{fig_id}.png"
        pdf_path = FIGURES_DIR / f"{fig_id}.pdf"
        assert png_path.is_file(), f"Missing {png_path}"
        assert pdf_path.is_file(), f"Missing {pdf_path}"
        assert png_path.stat().st_size > 10_000, f"Trivial PNG size for {fig_id}"
        assert pdf_path.stat().st_size > 5_000, f"Trivial PDF size for {fig_id}"
        assert png_path.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
        assert pdf_path.read_bytes()[:4] == b"%PDF"

    # Verify companions & supplementary figures are also present
    for extra_id in (
        "Fig15b_omega5_solid_stated",
        "Fig16b_omega6_7block_M10",
        "FigS1_temporal_convergence",
        "FigS2_spatial_convergence",
        "FigS3_forcing_diagnostics",
    ):
        assert extra_id in by_id
        assert (FIGURES_DIR / f"{extra_id}.png").is_file()
        assert (FIGURES_DIR / f"{extra_id}.pdf").is_file()
