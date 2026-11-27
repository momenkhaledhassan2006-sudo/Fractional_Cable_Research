"""Unit, analytical, preset, and PDE convergence tests for Module 6 (fbm_2d)."""

from __future__ import annotations

import math

import numpy as np
import pytest
import scipy.sparse as sp
import sympy as sp_sym

from fractional_cable import (
    SolverConfig,
    compute_convergence_orders,
    compute_error_metrics,
    get_problem_spec,
    solve_fractional_cable,
)
from fractional_cable.fbm_2d import (
    REFERENCE_SEEDS_2D,
    build_fbm_2d_multiblock,
    build_fbm_2d_single_block,
    get_domain_2d_presets,
    shape_functions_2d,
)


def test_shape_functions_2d_partition_kronecker_sympy_and_completeness() -> None:
    assert REFERENCE_SEEDS_2D.shape == (8, 2)
    expected_ref = np.array(
        [
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [0.0, -1.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [-1.0, 0.0],
        ],
        dtype=np.float64,
    )
    np.testing.assert_allclose(REFERENCE_SEEDS_2D, expected_ref, atol=0.0, rtol=0.0)

    # 1. Kronecker delta at the 8 reference seed nodes
    psi_nodes, _, _ = shape_functions_2d(
        REFERENCE_SEEDS_2D[:, 0], REFERENCE_SEEDS_2D[:, 1]
    )
    assert psi_nodes.shape == (8, 8)
    np.testing.assert_allclose(psi_nodes, np.eye(8), atol=1e-15)

    # 2. Partition of unity & derivative zero-sums at interior/boundary sample points
    rng = np.random.default_rng(2026)
    xi_pts = rng.uniform(-1.0, 1.0, size=25)
    eta_pts = rng.uniform(-1.0, 1.0, size=25)
    psi, dxi, deta = shape_functions_2d(xi_pts, eta_pts)
    assert psi.shape == (25, 8)
    assert dxi.shape == (25, 8)
    assert deta.shape == (25, 8)
    np.testing.assert_allclose(np.sum(psi, axis=1), np.ones(25), atol=1e-15)
    np.testing.assert_allclose(np.sum(dxi, axis=1), np.zeros(25), atol=1e-15)
    np.testing.assert_allclose(np.sum(deta, axis=1), np.zeros(25), atol=1e-15)

    # 3. SymPy exact symbolic check of formulas and analytical partial derivatives
    xi_s, eta_s = sp_sym.symbols("xi eta", real=True)
    sym_psi = []
    for idx in range(4):
        xs = int(REFERENCE_SEEDS_2D[idx, 0])
        ys = int(REFERENCE_SEEDS_2D[idx, 1])
        sym_psi.append(
            sp_sym.Rational(1, 4) * (1 + xs * xi_s) * (1 + ys * eta_s) * (xs * xi_s + ys * eta_s - 1)
        )
    sym_psi.append(sp_sym.Rational(1, 2) * (1 - xi_s**2) * (1 - eta_s))
    sym_psi.append(sp_sym.Rational(1, 2) * (1 - eta_s**2) * (1 + xi_s))
    sym_psi.append(sp_sym.Rational(1, 2) * (1 - xi_s**2) * (1 + eta_s))
    sym_psi.append(sp_sym.Rational(1, 2) * (1 - eta_s**2) * (1 - xi_s))

    for col, expr in enumerate(sym_psi):
        f_psi = sp_sym.lambdify((xi_s, eta_s), expr, "numpy")
        f_dxi = sp_sym.lambdify((xi_s, eta_s), sp_sym.diff(expr, xi_s), "numpy")
        f_deta = sp_sym.lambdify((xi_s, eta_s), sp_sym.diff(expr, eta_s), "numpy")
        np.testing.assert_allclose(psi[:, col], f_psi(xi_pts, eta_pts), atol=1e-15)
        np.testing.assert_allclose(dxi[:, col], f_dxi(xi_pts, eta_pts), atol=1e-15)
        np.testing.assert_allclose(deta[:, col], f_deta(xi_pts, eta_pts), atol=1e-15)

    # 4. Serendipity 8-monomial completeness: {1, xi, eta, xi^2, xi*eta, eta^2, xi^2*eta, xi*eta^2}
    for p_xi, p_eta in [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (2, 1), (1, 2)]:
        nodal_vals = (REFERENCE_SEEDS_2D[:, 0] ** p_xi) * (REFERENCE_SEEDS_2D[:, 1] ** p_eta)
        exact_vals = (xi_pts**p_xi) * (eta_pts**p_eta)
        np.testing.assert_allclose(psi @ nodal_vals, exact_vals, atol=1e-14)

    # 5. Input validation
    with pytest.raises(ValueError, match="matching shapes"):
        shape_functions_2d(np.array([0.0, 0.5]), np.array([0.0]))
    with pytest.raises(ValueError, match="finite"):
        shape_functions_2d(np.array([np.nan]), np.array([0.0]))


def test_single_block_affine_and_curved_differentiation_and_jacobian_validation() -> None:
    # 1. Skewed affine parallelogram: exact differentiation of linear & quadratic functions
    skew_corners = np.array([[0.0, 0.0], [2.0, 0.5], [2.5, 2.5], [0.5, 2.0]], dtype=np.float64)
    skew_mids = np.array(
        [
            0.5 * (skew_corners[0] + skew_corners[1]),
            0.5 * (skew_corners[1] + skew_corners[2]),
            0.5 * (skew_corners[2] + skew_corners[3]),
            0.5 * (skew_corners[3] + skew_corners[0]),
        ],
        dtype=np.float64,
    )
    skew_seeds = np.vstack([skew_corners, skew_mids])
    op_skew = build_fbm_2d_single_block(
        skew_seeds, degree=6, name="skew_affine", is_reconstructed=False
    )
    assert op_skew.geometry_status == "exact_paper"
    assert op_skew.is_reconstructed is False
    assert op_skew.jacobian_det is not None
    assert np.all(op_skew.jacobian_det > 0.0)
    # Parallelogram area = det([2, 0.5; 0.5, 2]) = 3.75
    area_skew = float(np.sum(op_skew.lgl_weights_nd * op_skew.jacobian_det))
    assert area_skew == pytest.approx(3.75, rel=1e-14, abs=1e-14)

    x, y = op_skew.coords[:, 0], op_skew.coords[:, 1]
    u_quad = 1.5 - 0.7 * x + 2.3 * y + 0.8 * x * x - 1.1 * x * y + 0.4 * y * y
    ux_ex = -0.7 + 1.6 * x - 1.1 * y
    uy_ex = 2.3 - 1.1 * x + 0.8 * y
    lap_ex = np.full_like(x, 1.6 + 0.8)
    dx, dy = op_skew.grad_mats
    np.testing.assert_allclose(dx @ u_quad, ux_ex, atol=1e-12)
    np.testing.assert_allclose(dy @ u_quad, uy_ex, atol=1e-12)
    np.testing.assert_allclose(op_skew.laplacian @ u_quad, lap_ex, atol=1e-11)

    # 2. Curved block: exact linear differentiation + spectral convergence on sin(pi*x)*sin(pi*y)
    curved_seeds = np.array(
        [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.1, 1.0],
            [0.0, 0.9],
            [0.5, -0.08],
            [1.12, 0.5],
            [0.55, 1.02],
            [-0.06, 0.45],
        ],
        dtype=np.float64,
    )
    errs_grad: list[float] = []
    errs_lap: list[float] = []
    for deg in (4, 8, 18):
        op_c = build_fbm_2d_single_block(curved_seeds, degree=deg, name=f"curved_M{deg}")
        assert op_c.geometry_status == "reconstructed_blocked"
        assert op_c.is_reconstructed is True
        assert op_c.jacobian_det is not None
        assert np.all(op_c.jacobian_det > 0.0)

        xc, yc = op_c.coords[:, 0], op_c.coords[:, 1]
        dx_c, dy_c = op_c.grad_mats

        # Linear functions are exact on any curved 8-node element at M >= 2
        u_lin = 3.0 * xc - 2.5 * yc + 1.2
        np.testing.assert_allclose(dx_c @ u_lin, 3.0, atol=1e-12)
        np.testing.assert_allclose(dy_c @ u_lin, -2.5, atol=1e-12)

        # Smooth transcendental test
        u_sm = np.sin(math.pi * xc) * np.sin(math.pi * yc)
        ux_sm = math.pi * np.cos(math.pi * xc) * np.sin(math.pi * yc)
        uy_sm = math.pi * np.sin(math.pi * xc) * np.cos(math.pi * yc)
        lap_sm = -2.0 * (math.pi**2) * u_sm
        e_g = max(
            float(np.max(np.abs(dx_c @ u_sm - ux_sm))),
            float(np.max(np.abs(dy_c @ u_sm - uy_sm))),
        )
        e_l = float(np.max(np.abs(op_c.laplacian @ u_sm - lap_sm)))
        errs_grad.append(e_g)
        errs_lap.append(e_l)

    assert errs_grad[0] > errs_grad[1] > errs_grad[2]
    assert errs_lap[0] > errs_lap[1] > errs_lap[2]
    assert errs_grad[-1] < 1e-10
    assert errs_lap[-1] < 1e-8

    # 3. Dense vs sparse parity
    op_dense = build_fbm_2d_single_block(curved_seeds, degree=6, use_sparse=False)
    op_sparse = build_fbm_2d_single_block(curved_seeds, degree=6, use_sparse=True)
    assert sp.issparse(op_sparse.laplacian)
    np.testing.assert_allclose(op_sparse.grad_mats[0].toarray(), op_dense.grad_mats[0], atol=1e-14)
    np.testing.assert_allclose(op_sparse.grad_mats[1].toarray(), op_dense.grad_mats[1], atol=1e-14)
    np.testing.assert_allclose(op_sparse.laplacian.toarray(), op_dense.laplacian, atol=1e-13)

    # 4. Rejection of inverted/tangled/collapsed seeds (J <= 0)
    inverted_seeds = REFERENCE_SEEDS_2D.copy()
    inverted_seeds[[1, 3]] = inverted_seeds[[3, 1]]
    inverted_seeds[[4, 7]] = inverted_seeds[[7, 4]]
    inverted_seeds[[5, 6]] = inverted_seeds[[6, 5]]
    with pytest.raises(ValueError, match="Jacobian"):
        build_fbm_2d_single_block(inverted_seeds, degree=4)

    tangled_seeds = REFERENCE_SEEDS_2D.copy()
    tangled_seeds[[2, 3]] = tangled_seeds[[3, 2]]
    with pytest.raises(ValueError, match="Jacobian"):
        build_fbm_2d_single_block(tangled_seeds, degree=4)

    collapsed_seeds = REFERENCE_SEEDS_2D.copy()
    collapsed_seeds[1] = collapsed_seeds[0]
    collapsed_seeds[4] = collapsed_seeds[0]
    with pytest.raises(ValueError, match="Jacobian"):
        build_fbm_2d_single_block(collapsed_seeds, degree=4)

    with pytest.raises(ValueError, match="shape"):
        build_fbm_2d_single_block(np.zeros((4, 2)), degree=4)


@pytest.mark.parametrize(
    ("domain_id", "variant", "expected_blocks", "expected_area", "area_tol"),
    [
        ("omega1", "default_reconstructed", 4, 3.0, 1e-12),
        ("omega1", "single_block", 1, 3.0, 1e-12),
        ("omega2", "default_reconstructed", 2, 1.884319769668, 1e-11),
        ("omega2", "single_block", 1, 1.884319769668, 1e-11),
        ("omega3", "default_reconstructed", 3, 0.75, 1e-12),
        ("omega4", "default_reconstructed", 8, math.pi, 3e-3),
        ("omega4", "8_block_octant", 8, math.pi, 3e-3),
        ("omega4", "4_block_quadrant", 4, math.pi, 4e-2),
    ],
)
def test_domain_2d_presets_jacobian_area_and_interfaces(
    domain_id: str,
    variant: str,
    expected_blocks: int,
    expected_area: float,
    area_tol: float,
) -> None:
    preset = get_domain_2d_presets(domain_id, variant=variant)  # type: ignore[arg-type]
    assert preset["domain_id"] == domain_id
    assert preset["variant"] == variant
    assert preset["geometry_status"] == "reconstructed_blocked"
    assert preset["is_reconstructed"] is True
    assert len(preset["blocks_seeds"]) == expected_blocks

    op = build_fbm_2d_multiblock(
        preset["blocks_seeds"],
        degree=16,
        name=f"{domain_id}_{variant}",
    )
    assert op.geometry_status == "reconstructed_blocked"
    assert op.is_reconstructed is True
    assert op.jacobian_det is not None
    assert np.all(op.jacobian_det > 0.0)
    assert len(op.block_shapes) == expected_blocks

    area = float(np.sum(op.lgl_weights_nd * op.jacobian_det))
    assert abs(area - expected_area) < area_tol

    # Verify exterior boundary vs interface matching and outward unit normals
    if expected_blocks == 1:
        assert op.interface is None
        assert int(np.sum(op.boundary_mask)) == 4 * 16
    else:
        assert op.interface is not None
        assert len(op.interface.pairs) > 0
        for pair in op.interface.pairs:
            np.testing.assert_allclose(
                op.coords[pair.node_a], op.coords[pair.node_b], atol=1e-12
            )
            norms = np.linalg.norm(pair.normal, axis=1)
            np.testing.assert_allclose(norms, 1.0, atol=1e-13)
            # No exterior boundary node should ever fail matching
            assert np.all(op.boundary_mask[pair.node_a] == op.boundary_mask[pair.node_b])

        # Verify exact linear normal flux continuity and spectral smooth flux continuity
        x, y = op.coords[:, 0], op.coords[:, 1]
        dx, dy = op.grad_mats
        u_lin = 2.5 * x - 1.3 * y + 0.7
        ux_lin, uy_lin = dx @ u_lin, dy @ u_lin
        u_sm = np.sin(math.pi * x) * np.sin(math.pi * y)
        ux_sm, uy_sm = dx @ u_sm, dy @ u_sm
        for pair in op.interface.pairs:
            lin_jump = pair.normal[:, 0] * (ux_lin[pair.node_a] - ux_lin[pair.node_b]) + (
                pair.normal[:, 1] * (uy_lin[pair.node_a] - uy_lin[pair.node_b])
            )
            assert float(np.max(np.abs(lin_jump))) < 1e-11
            flux_jump = pair.normal[:, 0] * (ux_sm[pair.node_a] - ux_sm[pair.node_b]) + (
                pair.normal[:, 1] * (uy_sm[pair.node_a] - uy_sm[pair.node_b])
            )
            assert float(np.max(np.abs(flux_jump))) < 1e-9

        # Verify interior 4-way junction at (1, 1) on omega1 default_reconstructed
        if domain_id == "omega1" and variant == "default_reconstructed":
            center_nodes = np.flatnonzero(
                (np.abs(x - 1.0) < 1e-12) & (np.abs(y - 1.0) < 1e-12)
            )
            assert center_nodes.shape == (4,)
            assert not np.any(op.boundary_mask[center_nodes])
            found_center_junction = False
            for pair in op.interface.pairs:
                mask_c = np.isin(pair.node_a, center_nodes)
                if np.any(mask_c):
                    assert np.all(pair.is_junction[mask_c])
                    found_center_junction = True
            assert found_center_junction


def test_multiblock_dense_sparse_parity_and_validation() -> None:
    preset_o3 = get_domain_2d_presets("omega3", "default_reconstructed")
    op_d = build_fbm_2d_multiblock(preset_o3["blocks_seeds"], degree=5, use_sparse=False)
    op_s = build_fbm_2d_multiblock(preset_o3["blocks_seeds"], degree=5, use_sparse=True)
    assert sp.issparse(op_s.laplacian)
    np.testing.assert_allclose(op_s.grad_mats[0].toarray(), op_d.grad_mats[0], atol=1e-14)
    np.testing.assert_allclose(op_s.grad_mats[1].toarray(), op_d.grad_mats[1], atol=1e-14)
    np.testing.assert_allclose(op_s.laplacian.toarray(), op_d.laplacian, atol=1e-13)

    with pytest.raises(ValueError, match="at least 1 block"):
        build_fbm_2d_multiblock([], degree=4)
    with pytest.raises(ValueError, match="Unknown domain_id"):
        get_domain_2d_presets("omega5")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="Unknown variant"):
        get_domain_2d_presets("omega3", "single_block")


def test_omega3_fbm_2d_test3_convergence_and_omega1_omega2_omega4_solve() -> None:
    # Genuine 2D FBM solve on L-shaped Omega_3 (Test 3) confirming O(tau^2) convergence
    problem = get_problem_spec("test3_2d", alpha=0.5, beta=0.5)
    preset_o3 = get_domain_2d_presets("omega3", "default_reconstructed")
    resolutions = [4, 8, 16]
    rms_errors: list[float] = []
    l2_errors: list[float] = []

    for m in resolutions:
        spatial = build_fbm_2d_multiblock(
            preset_o3["blocks_seeds"],
            degree=m,
            coupling_mode="c0_value_and_normal_flux",
            name=f"omega3_M{m}",
        )
        result = solve_fractional_cable(
            problem,
            spatial,
            n_steps=m,
            config=SolverConfig(newton_tol=1e-12, newton_max_iter=10),
        )
        assert result.max_newton_corr < 1e-12
        assert spatial.interface is not None
        for pair in spatial.interface.pairs:
            assert np.max(np.abs(result.v_final[pair.node_a] - result.v_final[pair.node_b])) < 1e-12

        v_ex = problem.exact_fn(spatial.coords, problem.t_final)
        metrics = compute_error_metrics(v_ex, result.v_final, spatial)
        rms_errors.append(metrics.rms)
        assert metrics.l2_lgl is not None
        l2_errors.append(metrics.l2_lgl)

    assert rms_errors[0] > rms_errors[1] > rms_errors[2]
    assert l2_errors[0] > l2_errors[1] > l2_errors[2]
    orders_rms = compute_convergence_orders(rms_errors, resolutions)
    orders_l2 = compute_convergence_orders(l2_errors, resolutions)
    assert orders_rms[1] is not None and orders_rms[2] is not None
    assert orders_l2[1] is not None and orders_l2[2] is not None
    assert orders_rms[2] > 1.85
    assert orders_l2[2] > 1.85

    # Smoke-verify genuine nonlinear solves on Omega_1, Omega_2, and Omega_4 presets
    for dom_id in ("omega1", "omega2", "omega4"):
        preset = get_domain_2d_presets(dom_id, "default_reconstructed")  # type: ignore[arg-type]
        op = build_fbm_2d_multiblock(preset["blocks_seeds"], degree=6, name=f"{dom_id}_M6")
        res = solve_fractional_cable(problem, op, n_steps=6)
        assert res.max_newton_corr < 1e-12
        v_ex = problem.exact_fn(op.coords, problem.t_final)
        metrics = compute_error_metrics(v_ex, res.v_final, op)
        assert metrics.rms < 2e-2
