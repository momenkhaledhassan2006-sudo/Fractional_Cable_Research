"""Unit tests for Module 10 (metrics.py) and package exports."""

from __future__ import annotations

import math

import numpy as np
import pytest

import fractional_cable as fc
from fractional_cable import (
    ErrorMetrics,
    SpatialOperator,
    apply_dirichlet_and_interface_rows,
    build_rectangular_operator,
    compute_convergence_orders,
    compute_error_metrics,
    solve_fractional_cable,
)


def test_public_exports_present() -> None:
    expected = {
        "apply_dirichlet_and_interface_rows",
        "solve_fractional_cable",
        "compute_error_metrics",
        "compute_convergence_orders",
    }
    assert expected.issubset(set(fc.__all__))
    for name in expected:
        assert hasattr(fc, name)


def test_compute_error_metrics_2d_rectangular_and_exact_l2_integral() -> None:
    # On [0, 1] x [0, pi], domain_measure = pi.
    # Let error e(x, y) = x * sin(y).
    # Exact integral int_0^1 x^2 dx * int_0^pi sin^2(y) dy = (1/3) * (pi/2) = pi / 6.
    # Exact LGL L2 = sqrt(pi / 6), area-normalized L2 = sqrt((pi / 6) / pi) = 1 / sqrt(6).
    op = build_rectangular_operator([(0.0, 1.0), (0.0, math.pi)], degree=16)
    x = op.coords[:, 0]
    y = op.coords[:, 1]
    v_exact = np.cos(x) + y
    err = x * np.sin(y)
    v_num = v_exact - err

    metrics = compute_error_metrics(v_exact, v_num, op)
    assert isinstance(metrics, ErrorMetrics)
    assert metrics.domain_measure == pytest.approx(math.pi, rel=1e-13, abs=1e-13)
    assert metrics.l2_lgl == pytest.approx(math.sqrt(math.pi / 6.0), rel=1e-12, abs=1e-12)
    assert metrics.l2_area_normalized == pytest.approx(
        1.0 / math.sqrt(6.0), rel=1e-12, abs=1e-12
    )
    assert metrics.rms == pytest.approx(float(np.sqrt(np.mean(err**2))), rel=1e-14)
    assert metrics.linf == pytest.approx(float(np.max(np.abs(err))), rel=1e-14)


def test_compute_error_metrics_3d_rectangular_and_constant_error_identity() -> None:
    # On [0, 2] x [-1, 1] x [0, 3], domain_measure = 2 * 2 * 3 = 12.
    # For a constant error c = 0.25 across all nodes:
    # rms == linf == l2_area_normalized == 0.25, while l2_lgl == 0.25 * sqrt(12).
    op = build_rectangular_operator([(0.0, 2.0), (-1.0, 1.0), (0.0, 3.0)], degree=6)
    v_exact = np.ones(op.coords.shape[0], dtype=np.float64)
    v_num = v_exact - 0.25

    metrics = compute_error_metrics(v_exact, v_num, op)
    assert metrics.domain_measure == pytest.approx(12.0, rel=1e-13, abs=1e-13)
    assert metrics.rms == pytest.approx(0.25, rel=1e-14)
    assert metrics.linf == pytest.approx(0.25, rel=1e-14)
    assert metrics.l2_area_normalized == pytest.approx(0.25, rel=1e-13)
    assert metrics.l2_lgl == pytest.approx(0.25 * math.sqrt(12.0), rel=1e-13)


def test_compute_error_metrics_without_jacobian_det_and_validation() -> None:
    op = build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=4)
    op_no_jac = SpatialOperator(
        name=op.name,
        dim=op.dim,
        degree=op.degree,
        n_nodes_per_axis=op.n_nodes_per_axis,
        coords=op.coords,
        laplacian=op.laplacian,
        grad_mats=op.grad_mats,
        boundary_mask=op.boundary_mask,
        lgl_weights_nd=op.lgl_weights_nd,
        jacobian_det=None,
        block_ids=op.block_ids,
        block_shapes=op.block_shapes,
        interface=op.interface,
        geometry_status=op.geometry_status,
        is_reconstructed=op.is_reconstructed,
        provenance_note=op.provenance_note,
    )

    n_dof = op.coords.shape[0]
    v_exact = np.linspace(0.0, 1.0, n_dof, dtype=np.float64)
    v_num = np.zeros(n_dof, dtype=np.float64)
    metrics = compute_error_metrics(v_exact, v_num, op_no_jac)

    assert metrics.rms == pytest.approx(float(np.sqrt(np.mean(v_exact**2))), rel=1e-14)
    assert metrics.linf == pytest.approx(1.0, rel=1e-14)
    assert metrics.l2_lgl is None
    assert metrics.l2_area_normalized is None
    assert metrics.domain_measure is None

    with pytest.raises(ValueError):
        compute_error_metrics(v_exact[:-1], v_num, op)
    with pytest.raises(ValueError):
        compute_error_metrics(v_exact, v_num[:-1], op)
    with pytest.raises(ValueError):
        compute_error_metrics(v_exact.reshape(-1, 1), v_num, op)


def test_compute_convergence_orders_exact_and_validation() -> None:
    assert compute_convergence_orders([], []) == []
    assert compute_convergence_orders([1.0e-2], [4]) == [None]

    # Exact O(M^-2) decay
    res = [4, 8, 16, 32]
    errs = [1.0 / (m**2) for m in res]
    orders = compute_convergence_orders(errs, res)
    assert orders[0] is None
    for co in orders[1:]:
        assert co == pytest.approx(2.0, abs=1e-14)

    # Non-power-of-2 resolutions (e.g., Table 7: 10, 20, 30, 40)
    t7_res = [10, 20, 30, 40]
    t7_errs = [3.6828e-3, 9.8295e-4, 4.4502e-4, 2.5272e-4]
    t7_orders = compute_convergence_orders(t7_errs, t7_res)
    assert t7_orders[0] is None
    np.testing.assert_allclose(t7_orders[1:], [1.9056, 1.9544, 1.9669], atol=1e-4)

    # Error handling
    with pytest.raises(ValueError):
        compute_convergence_orders([1e-2, 1e-3], [4])
    with pytest.raises(ValueError):
        compute_convergence_orders([1e-2, 0.0], [4, 8])
    with pytest.raises(ValueError):
        compute_convergence_orders([1e-2, -1e-3], [4, 8])
    with pytest.raises(ValueError):
        compute_convergence_orders([1e-2, np.nan], [4, 8])
    with pytest.raises(ValueError):
        compute_convergence_orders([1e-2, 1e-3], [4, 0])
    with pytest.raises(ValueError):
        compute_convergence_orders([1e-2, 1e-3], [4, 4])
    with pytest.raises(TypeError):
        compute_convergence_orders([1e-2, 1e-3], [4, True])  # type: ignore[list-item]
