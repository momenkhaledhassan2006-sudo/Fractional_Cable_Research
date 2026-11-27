"""Milestone 3 integration, package export, and geometry config governance tests."""

from __future__ import annotations

import ast
import json
import pathlib
import sys

import numpy as np
import pytest

import fractional_cable
from fractional_cable import (
    REFERENCE_SEEDS_2D,
    REFERENCE_SEEDS_3D,
    build_fbm_2d_multiblock,
    build_fbm_2d_single_block,
    build_fbm_3d_multiblock,
    build_fbm_3d_single_block,
    fbm_2d,
    fbm_3d,
    get_domain_2d_presets,
    get_domain_3d_presets,
    shape_functions_2d,
    shape_functions_3d,
)

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
CONFIG_PATH = REPO_ROOT / "configs" / "reconstructed_geometries.json"
GEOMETRY_STATUS_PATH = REPO_ROOT / "reports" / "geometry_status.md"

EXPECTED_2D_EXPORTS = (
    "REFERENCE_SEEDS_2D",
    "shape_functions_2d",
    "build_fbm_2d_single_block",
    "build_fbm_2d_multiblock",
    "get_domain_2d_presets",
)
EXPECTED_3D_EXPORTS = (
    "REFERENCE_SEEDS_3D",
    "shape_functions_3d",
    "build_fbm_3d_single_block",
    "build_fbm_3d_multiblock",
    "get_domain_3d_presets",
)


def test_package_exports_fbm_2d_and_fbm_3d_public_apis() -> None:
    for sym in EXPECTED_2D_EXPORTS:
        assert sym in fractional_cable.__all__, f"{sym} missing from __all__"
        assert hasattr(fractional_cable, sym), f"{sym} missing from package namespace"
        assert getattr(fractional_cable, sym) is getattr(fbm_2d, sym)

    for sym in EXPECTED_3D_EXPORTS:
        assert sym in fractional_cable.__all__, f"{sym} missing from __all__"
        assert hasattr(fractional_cable, sym), f"{sym} missing from package namespace"
        assert getattr(fractional_cable, sym) is getattr(fbm_3d, sym)

    assert REFERENCE_SEEDS_2D is fbm_2d.REFERENCE_SEEDS_2D
    assert shape_functions_2d is fbm_2d.shape_functions_2d
    assert build_fbm_2d_single_block is fbm_2d.build_fbm_2d_single_block
    assert build_fbm_2d_multiblock is fbm_2d.build_fbm_2d_multiblock
    assert get_domain_2d_presets is fbm_2d.get_domain_2d_presets

    assert REFERENCE_SEEDS_3D is fbm_3d.REFERENCE_SEEDS_3D
    assert shape_functions_3d is fbm_3d.shape_functions_3d
    assert build_fbm_3d_single_block is fbm_3d.build_fbm_3d_single_block
    assert build_fbm_3d_multiblock is fbm_3d.build_fbm_3d_multiblock
    assert get_domain_3d_presets is fbm_3d.get_domain_3d_presets


def test_reconstructed_geometries_json_exists_and_matches_2d_presets() -> None:
    assert CONFIG_PATH.is_file(), f"Missing {CONFIG_PATH}"
    data = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))

    np.testing.assert_allclose(
        np.asarray(data["reference_seeds"]["2d"], dtype=np.float64),
        REFERENCE_SEEDS_2D,
        atol=0.0,
        rtol=0.0,
    )

    expected_2d = {
        "omega1": ("default_reconstructed", "single_block"),
        "omega2": ("default_reconstructed", "single_block"),
        "omega3": ("default_reconstructed",),
        "omega4": ("default_reconstructed", "8_block_octant", "4_block_quadrant"),
    }
    assert set(data["domains_2d"].keys()) == set(expected_2d.keys())

    ref_deg = int(data["reference_degrees"]["2d"])
    for dom_id, variants in expected_2d.items():
        assert set(data["domains_2d"][dom_id].keys()) == set(variants)
        for variant in variants:
            entry = data["domains_2d"][dom_id][variant]
            preset = get_domain_2d_presets(dom_id, variant=variant)  # type: ignore[arg-type]

            assert entry["domain_id"] == dom_id
            assert entry["variant"] == variant
            assert entry["dim"] == 2
            assert entry["geometry_status"] == "reconstructed_blocked"
            assert entry["is_reconstructed"] is True
            assert entry["exact_paper_reproduction"] == "BLOCKED"
            assert entry["n_blocks"] == len(preset["blocks_seeds"])
            assert entry["assumptions"] == list(preset["assumptions"])

            assert len(entry["blocks_seeds"]) == len(preset["blocks_seeds"])
            for json_seeds, preset_seeds in zip(
                entry["blocks_seeds"], preset["blocks_seeds"], strict=True
            ):
                np.testing.assert_allclose(
                    np.asarray(json_seeds, dtype=np.float64),
                    preset_seeds,
                    atol=0.0,
                    rtol=0.0,
                )

            op = build_fbm_2d_multiblock(preset["blocks_seeds"], degree=ref_deg)
            assert op.jacobian_det is not None
            metrics = entry["measured_metrics"]
            assert metrics["reference_degree"] == ref_deg
            assert metrics["n_nodes_per_axis"] == op.n_nodes_per_axis
            assert metrics["total_dof"] == op.coords.shape[0]
            assert metrics["exterior_boundary_nodes"] == int(np.sum(op.boundary_mask))
            assert metrics["all_jacobian_positive"] is True
            assert metrics["min_jacobian_det"] > 0.0
            assert metrics["min_jacobian_det"] == pytest.approx(
                float(np.min(op.jacobian_det)), rel=1e-13, abs=1e-15
            )
            measured_area = float(np.sum(op.lgl_weights_nd * op.jacobian_det))
            assert metrics["measured_area"] == pytest.approx(measured_area, rel=1e-13, abs=1e-15)


def test_reconstructed_geometries_json_matches_3d_presets() -> None:
    assert CONFIG_PATH.is_file(), f"Missing {CONFIG_PATH}"
    data = json.loads(CONFIG_PATH.read_text(encoding="utf-8"))

    np.testing.assert_allclose(
        np.asarray(data["reference_seeds"]["3d"], dtype=np.float64),
        REFERENCE_SEEDS_3D,
        atol=0.0,
        rtol=0.0,
    )

    expected_3d = (
        "omega5_solid_stated",
        "omega5_hollow_fig15_inferred",
        "omega6_single_block_inferred",
        "omega6_7block_cubed_sphere",
    )
    assert set(data["domains_3d"].keys()) == set(expected_3d)

    ref_deg = int(data["reference_degrees"]["3d"])
    for dom_id in expected_3d:
        entry = data["domains_3d"][dom_id]
        preset = get_domain_3d_presets(dom_id)  # type: ignore[arg-type]

        assert entry["domain_id"] == dom_id
        assert entry["dim"] == 3
        assert entry["geometry_status"] == "reconstructed_blocked"
        assert entry["is_reconstructed"] is True
        assert entry["exact_paper_reproduction"] == "BLOCKED"
        assert entry["n_blocks"] == preset["n_blocks"]
        assert entry["assumptions"] == list(preset["assumptions"])

        assert len(entry["blocks_seeds"]) == len(preset["blocks_seeds"])
        for json_seeds, preset_seeds in zip(
            entry["blocks_seeds"], preset["blocks_seeds"], strict=True
        ):
            np.testing.assert_allclose(
                np.asarray(json_seeds, dtype=np.float64),
                preset_seeds,
                atol=0.0,
                rtol=0.0,
            )

        op = build_fbm_3d_multiblock(preset["blocks_seeds"], degree=ref_deg, use_sparse=True)
        assert op.jacobian_det is not None
        metrics = entry["measured_metrics"]
        assert metrics["reference_degree"] == ref_deg
        assert metrics["n_nodes_per_axis"] == op.n_nodes_per_axis
        assert metrics["total_dof"] == op.coords.shape[0]
        assert metrics["exterior_boundary_nodes"] == int(np.sum(op.boundary_mask))
        assert metrics["all_jacobian_positive"] is True
        assert metrics["min_jacobian_det"] > 0.0
        assert metrics["min_jacobian_det"] == pytest.approx(
            float(np.min(op.jacobian_det)), rel=1e-13, abs=1e-15
        )
        measured_vol = float(np.sum(op.lgl_weights_nd * op.jacobian_det))
        assert metrics["measured_volume"] == pytest.approx(measured_vol, rel=1e-13, abs=1e-15)


def test_geometry_status_report_and_workspace_governance() -> None:
    assert GEOMETRY_STATUS_PATH.is_file()
    report_text = GEOMETRY_STATUS_PATH.read_text(encoding="utf-8")
    for token in (
        "exact_paper",
        "reconstructed_blocked",
        "BLOCKED",
        "configs/reconstructed_geometries.json",
        "c0_value_and_normal_flux",
        "omega5_solid_stated",
        "omega5_hollow_fig15_inferred",
        "omega6_single_block_inferred",
        "omega6_7block_cubed_sphere",
    ):
        assert token in report_text, f"Expected {token!r} in reports/geometry_status.md"

    assert not (REPO_ROOT / ".agents").exists()

    allowed_top = set(sys.stdlib_module_names) | {"__future__", "numpy", "scipy", "matplotlib", "fractional_cable"}
    for py_path in sorted((REPO_ROOT / "src" / "fractional_cable").rglob("*.py")):
        tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert alias.name.split(".")[0] in allowed_top
            elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
                assert node.module.split(".")[0] in allowed_top
