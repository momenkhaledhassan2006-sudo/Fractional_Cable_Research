"""Milestone 0 contract and governance smoke tests."""

from __future__ import annotations

import ast
import importlib
import importlib.metadata as md
import pathlib
import subprocess
import sys

import numpy as np
import pytest
import scipy.sparse as sp

from fractional_cable import (
    __version__,
    ErrorMetrics,
    InterfacePair,
    InterfaceSpec,
    MatrixLike,
    ProblemSpec,
    SolveResult,
    SolverConfig,
    SpatialOperator,
)

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]

REQUIRED_RESEARCH_FILES = (
    "equation_audit.md",
    "experiment_manifest.csv",
    "figure_manifest.csv",
    "reproduction_checklist.md",
    "reproduction_spec.md",
    "unresolved_questions.md",
)

MIN_VERSIONS = {
    "numpy": (2, 0),
    "scipy": (1, 12),
    "matplotlib": (3, 8),
    "pytest": (8, 0),
}


def _parse_version_tuple(ver_str: str) -> tuple[int, ...]:
    parts = []
    for token in ver_str.split("."):
        digits = "".join(ch for ch in token if ch.isdigit())
        if not digits:
            break
        parts.append(int(digits))
    return tuple(parts)


def test_reference_files_present() -> None:
    research_dir = REPO_ROOT / "research"
    assert research_dir.is_dir()
    for fname in REQUIRED_RESEARCH_FILES:
        assert (research_dir / fname).is_file(), f"Missing research/{fname}"
    paper_pdf = REPO_ROOT / "paper.pdf"
    if not paper_pdf.is_file():
        pytest.skip("paper.pdf intentionally excluded from source archive")
    assert paper_pdf.stat().st_size > 0


def test_governance_logs_and_packaging_files_present() -> None:
    for rel_path in (
        "pyproject.toml",
        "requirements.txt",
        "requirements-dev.txt",
        "README.md",
        "reports/deviations.md",
        "reports/geometry_status.md",
    ):
        assert (REPO_ROOT / rel_path).is_file(), f"Missing {rel_path}"


def test_clean_import_without_sympy_or_prohibited_packages() -> None:
    # Fresh check of package metadata & runtime imports
    pkg = importlib.import_module("fractional_cable")
    types_mod = importlib.import_module("fractional_cable.types")
    assert pkg.__version__ == __version__ == "0.1.0"
    assert hasattr(types_mod, "SpatialOperator")

    # AST-scan every .py file under src/fractional_cable/ to enforce clean-room imports
    src_pkg_dir = REPO_ROOT / "src" / "fractional_cable"
    py_files = sorted(src_pkg_dir.rglob("*.py"))
    assert len(py_files) >= 2

    allowed_top_level = set(sys.stdlib_module_names) | {
        "__future__",
        "numpy",
        "scipy",
        "matplotlib",
        "fractional_cable",
    }
    prohibited_top_level = {
        "sympy",
        "mpmath",
        "numdifftools",
        "findiff",
        "fenics",
        "dolfin",
        "firedrake",
        "scikit_fem",
        "skfem",
        "shenfun",
        "dedalus",
        "differentiate",
        "pyfrac",
        "fodeint",
    }

    for py_path in py_files:
        tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    top_mod = alias.name.split(".")[0]
                    assert top_mod not in prohibited_top_level, (
                        f"Prohibited import '{alias.name}' in {py_path.name}"
                    )
                    assert top_mod in allowed_top_level, (
                        f"Disallowed non-clean-room import '{alias.name}' in {py_path.name}"
                    )
            elif isinstance(node, ast.ImportFrom):
                if node.level == 0 and node.module is not None:
                    top_mod = node.module.split(".")[0]
                    assert top_mod not in prohibited_top_level, (
                        f"Prohibited import from '{node.module}' in {py_path.name}"
                    )
                    assert top_mod in allowed_top_level, (
                        f"Disallowed non-clean-room import from '{node.module}' in {py_path.name}"
                    )

    # Verify in a clean subprocess that importing fractional_cable does not load sympy
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys, fractional_cable; "
                "assert 'sympy' not in sys.modules, 'sympy loaded at runtime'; "
                "assert 'mpmath' not in sys.modules, 'mpmath loaded at runtime'; "
                "print(fractional_cable.__version__)"
            ),
        ],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        check=True,
    )
    assert proc.stdout.strip() == "0.1.0"


def test_python_and_core_dependency_versions() -> None:
    assert sys.version_info >= (3, 11)
    for pkg_name, min_ver in MIN_VERSIONS.items():
        installed = _parse_version_tuple(md.version(pkg_name))
        assert installed >= min_ver, f"{pkg_name} {installed} < required {min_ver}"

    req_lines = [
        line.strip()
        for line in (REPO_ROOT / "requirements.txt").read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.strip().startswith("#")
    ]
    for pkg_name in ("numpy", "scipy", "matplotlib"):
        assert any(line.startswith(pkg_name) for line in req_lines), f"Missing {pkg_name} in requirements.txt"
    assert not any(line.startswith("sympy") for line in req_lines)
    assert not any(line.startswith("pytest") for line in req_lines)

    req_dev = (REPO_ROOT / "requirements-dev.txt").read_text(encoding="utf-8")
    assert "sympy" in req_dev
    assert "pytest" in req_dev


def test_matrix_like_supports_dense_and_scipy_sparse() -> None:
    dense = np.eye(3, dtype=np.float64)
    csr_mat = sp.csr_matrix(dense)
    csr_arr = sp.csr_array(dense)

    assert sp.issparse(csr_mat)
    assert sp.issparse(csr_arr)
    assert not sp.issparse(dense)
    # Verify MatrixLike union works cleanly in runtime type inspection
    assert MatrixLike is not None
    assert isinstance(csr_mat, sp.spmatrix)
    assert isinstance(csr_arr, sp.sparray)


def test_locked_dataclasses_instantiate_with_expected_defaults() -> None:
    cfg = SolverConfig()
    assert cfg.forcing_convention == "lhs_phi"
    assert cfg.step1_scheme == "linear_full_weight"
    assert cfg.newton_tol == pytest.approx(1e-12)
    assert cfg.newton_max_iter == 10
    assert cfg.newton_norm == "inf_abs"
    assert cfg.use_sparse is False

    pair = InterfacePair(
        node_a=np.array([0, 1], dtype=np.int64),
        node_b=np.array([2, 3], dtype=np.int64),
        normal=np.array([[1.0, 0.0], [1.0, 0.0]], dtype=np.float64),
        is_junction=np.array([False, True], dtype=np.bool_),
    )
    iface = InterfaceSpec(mode="c0_value_and_normal_flux", pairs=(pair,))
    assert iface.mode == "c0_value_and_normal_flux"
    assert len(iface.pairs) == 1

    lap_sparse = sp.csr_array(np.eye(4, dtype=np.float64))
    dx_sparse = sp.csr_array(np.zeros((4, 4), dtype=np.float64))
    dy_sparse = sp.csr_array(np.zeros((4, 4), dtype=np.float64))
    op = SpatialOperator(
        name="unit_rect_2d",
        dim=2,
        degree=1,
        n_nodes_per_axis=2,
        coords=np.zeros((4, 2), dtype=np.float64),
        laplacian=lap_sparse,
        grad_mats=(dx_sparse, dy_sparse),
        boundary_mask=np.array([True, True, True, True], dtype=np.bool_),
        lgl_weights_nd=np.ones(4, dtype=np.float64),
        jacobian_det=None,
        block_ids=np.zeros(4, dtype=np.int64),
        block_shapes=((2, 2),),
        interface=None,
        geometry_status="exact_paper",
        is_reconstructed=False,
        provenance_note="smoke contract test",
    )
    assert op.dim == 2
    assert op.geometry_status == "exact_paper"
    assert op.is_reconstructed is False
    assert sp.issparse(op.laplacian)

    prob = ProblemSpec(
        problem_id="smoke_test",
        dim=2,
        alpha=0.5,
        beta=0.5,
        t_final=1.0,
        is_linear=True,
        exact_fn=lambda c, t: np.zeros(len(c), dtype=np.float64),
        forcing_paper_fn=lambda c, t: np.zeros(len(c), dtype=np.float64),
        linear_operator_fn=lambda c, t: np.zeros(len(c), dtype=np.float64),
        phi_fn=lambda v: np.zeros_like(v),
        phi_prime_fn=lambda v: np.zeros_like(v),
        initial_fn=lambda c: np.zeros(len(c), dtype=np.float64),
    )
    assert prob.is_linear is True

    res = SolveResult(
        v_final=np.zeros(4, dtype=np.float64),
        cpu_seconds=0.01,
        n_steps=4,
        tau=0.25,
        newton_iters_per_step=[0, 0, 0, 0],
        max_newton_corr=0.0,
        config=cfg,
    )
    assert res.snapshots == {}

    metrics = ErrorMetrics(
        rms=1e-4,
        l2_lgl=None,
        l2_area_normalized=None,
        linf=2e-4,
        domain_measure=1.0,
    )
    assert metrics.rms == pytest.approx(1e-4)
    assert metrics.domain_measure == pytest.approx(1.0)
