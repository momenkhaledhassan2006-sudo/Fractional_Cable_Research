"""Unit and verification tests for Module 7: 3D 20-node serendipity FBM."""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp
import sympy as sp_sym

from fractional_cable.fbm_3d import (
    REFERENCE_SEEDS_3D,
    build_fbm_3d_multiblock,
    build_fbm_3d_single_block,
    get_domain_3d_presets,
    shape_functions_3d,
)
from fractional_cable.lgl import lgl_nodes_weights
from fractional_cable.manufactured import get_problem_spec
from fractional_cable.metrics import compute_error_metrics
from fractional_cable.rectangular import build_rectangular_operator
from fractional_cable.solver import solve_fractional_cable
from fractional_cable.types import SolverConfig


def _affine_box_seeds(
    bounds: tuple[tuple[float, float], tuple[float, float], tuple[float, float]],
) -> np.ndarray:
    (ax, bx), (ay, by), (az, bz) = bounds
    seeds = np.empty((20, 3), dtype=np.float64)
    seeds[:, 0] = 0.5 * (ax + bx) + 0.5 * (bx - ax) * REFERENCE_SEEDS_3D[:, 0]
    seeds[:, 1] = 0.5 * (ay + by) + 0.5 * (by - ay) * REFERENCE_SEEDS_3D[:, 1]
    seeds[:, 2] = 0.5 * (az + bz) + 0.5 * (bz - az) * REFERENCE_SEEDS_3D[:, 2]
    return seeds


def _curved_positive_seeds() -> np.ndarray:
    """Smoothly curved single-block 20-node hexahedron with strictly positive Jacobian."""
    seeds = _affine_box_seeds(((0.0, 1.0), (0.0, 1.0), (0.0, 1.0)))
    # Perturb mid-edges slightly to induce genuine 3D curvature while keeping J > 0
    seeds[8, 1] -= 0.08
    seeds[10, 1] += 0.08
    seeds[9, 0] += 0.07
    seeds[11, 0] -= 0.06
    seeds[13, 2] += 0.05
    seeds[14, 0] += 0.06
    seeds[17, 2] += 0.07
    seeds[18, 2] += 0.05
    return seeds


def test_reference_seeds_3d_matches_fig1() -> None:
    assert REFERENCE_SEEDS_3D.shape == (20, 3)
    assert REFERENCE_SEEDS_3D.dtype == np.float64
    # Bottom corners 1..4 (idx 0..3) at zeta=-1
    assert np.all(REFERENCE_SEEDS_3D[0:4, 2] == -1.0)
    # Top corners 5..8 (idx 4..7) at zeta=+1
    assert np.all(REFERENCE_SEEDS_3D[4:8, 2] == 1.0)
    # Bottom mid-edges 9..12 (idx 8..11)
    assert np.all(REFERENCE_SEEDS_3D[8:12, 2] == -1.0)
    # Vertical mid-edges 13..16 (idx 12..15)
    assert np.all(REFERENCE_SEEDS_3D[12:16, 2] == 0.0)
    # Top mid-edges 17..20 (idx 16..19)
    assert np.all(REFERENCE_SEEDS_3D[16:20, 2] == 1.0)
    # All 20 nodes distinct
    dists = np.linalg.norm(
        REFERENCE_SEEDS_3D[:, None, :] - REFERENCE_SEEDS_3D[None, :, :], axis=2
    )
    np.fill_diagonal(dists, np.inf)
    assert np.min(dists) >= 1.0 - 1e-15


def test_shape_functions_3d_properties_and_sympy_derivatives() -> None:
    # 1. Kronecker delta at all 20 reference seeds
    psi_s, _, _, _ = shape_functions_3d(
        REFERENCE_SEEDS_3D[:, 0],
        REFERENCE_SEEDS_3D[:, 1],
        REFERENCE_SEEDS_3D[:, 2],
    )
    assert psi_s.shape == (20, 20)
    np.testing.assert_allclose(psi_s, np.eye(20), atol=1e-15)

    # 2. Partition of unity & derivative sum zero on interior + boundary sample points
    rng = np.random.default_rng(42)
    pts = rng.uniform(-1.0, 1.0, size=(35, 3))
    pts = np.vstack([pts, REFERENCE_SEEDS_3D, np.zeros((1, 3))])
    psi, dxi, deta, dzeta = shape_functions_3d(pts[:, 0], pts[:, 1], pts[:, 2])

    np.testing.assert_allclose(np.sum(psi, axis=1), np.ones(pts.shape[0]), atol=1e-14)
    np.testing.assert_allclose(np.sum(dxi, axis=1), np.zeros(pts.shape[0]), atol=1e-14)
    np.testing.assert_allclose(np.sum(deta, axis=1), np.zeros(pts.shape[0]), atol=1e-14)
    np.testing.assert_allclose(np.sum(dzeta, axis=1), np.zeros(pts.shape[0]), atol=1e-14)

    # 3. Linear & quadratic coordinate reproduction on reference cube
    np.testing.assert_allclose(psi @ REFERENCE_SEEDS_3D, pts, atol=1e-14)

    # 4. Exact SymPy verification of all 20 shape functions & partial derivatives
    s_xi, s_eta, s_zeta = sp_sym.symbols("xi eta zeta")
    sym_psi = []
    for i in range(8):
        xi_i, eta_i, zeta_i = REFERENCE_SEEDS_3D[i]
        sym_psi.append(
            sp_sym.Rational(1, 8)
            * (1 + int(xi_i) * s_xi)
            * (1 + int(eta_i) * s_eta)
            * (1 + int(zeta_i) * s_zeta)
            * (int(xi_i) * s_xi + int(eta_i) * s_eta + int(zeta_i) * s_zeta - 2)
        )
    # Build in paper index order 0..19
    sym_all = [None] * 20
    for i in range(8):
        sym_all[i] = sym_psi[i]
    for i in (8, 10, 16, 18):
        _, eta_i, zeta_i = REFERENCE_SEEDS_3D[i]
        sym_all[i] = (
            sp_sym.Rational(1, 4)
            * (1 - s_xi**2)
            * (1 + int(eta_i) * s_eta)
            * (1 + int(zeta_i) * s_zeta)
        )
    for i in (9, 11, 17, 19):
        xi_i, _, zeta_i = REFERENCE_SEEDS_3D[i]
        sym_all[i] = (
            sp_sym.Rational(1, 4)
            * (1 - s_eta**2)
            * (1 + int(zeta_i) * s_zeta)
            * (1 + int(xi_i) * s_xi)
        )
    for i in (12, 13, 14, 15):
        xi_i, eta_i, _ = REFERENCE_SEEDS_3D[i]
        sym_all[i] = (
            sp_sym.Rational(1, 4)
            * (1 - s_zeta**2)
            * (1 + int(xi_i) * s_xi)
            * (1 + int(eta_i) * s_eta)
        )

    test_pt = (0.37, -0.61, 0.23)
    subs = {s_xi: test_pt[0], s_eta: test_pt[1], s_zeta: test_pt[2]}
    p_num, gx_num, gy_num, gz_num = shape_functions_3d(
        np.array([test_pt[0]]), np.array([test_pt[1]]), np.array([test_pt[2]])
    )
    for i in range(20):
        expr = sym_all[i]
        assert expr is not None
        assert np.isclose(p_num[0, i], float(expr.evalf(subs=subs)), atol=1e-14)
        assert np.isclose(
            gx_num[0, i], float(sp_sym.diff(expr, s_xi).evalf(subs=subs)), atol=1e-14
        )
        assert np.isclose(
            gy_num[0, i], float(sp_sym.diff(expr, s_eta).evalf(subs=subs)), atol=1e-14
        )
        assert np.isclose(
            gz_num[0, i], float(sp_sym.diff(expr, s_zeta).evalf(subs=subs)), atol=1e-14
        )

    # 5. Central finite-difference check
    eps = 1e-7
    p0 = np.array([0.25, -0.4, 0.65])
    _, dxi_c, deta_c, dzeta_c = shape_functions_3d(
        np.array([p0[0]]), np.array([p0[1]]), np.array([p0[2]])
    )
    fd_xi = (
        shape_functions_3d(np.array([p0[0] + eps]), np.array([p0[1]]), np.array([p0[2]]))[0]
        - shape_functions_3d(np.array([p0[0] - eps]), np.array([p0[1]]), np.array([p0[2]]))[0]
    ) / (2.0 * eps)
    fd_eta = (
        shape_functions_3d(np.array([p0[0]]), np.array([p0[1] + eps]), np.array([p0[2]]))[0]
        - shape_functions_3d(np.array([p0[0]]), np.array([p0[1] - eps]), np.array([p0[2]]))[0]
    ) / (2.0 * eps)
    fd_zeta = (
        shape_functions_3d(np.array([p0[0]]), np.array([p0[1]]), np.array([p0[2] + eps]))[0]
        - shape_functions_3d(np.array([p0[0]]), np.array([p0[1]]), np.array([p0[2] - eps]))[0]
    ) / (2.0 * eps)
    np.testing.assert_allclose(dxi_c, fd_xi, atol=1e-9)
    np.testing.assert_allclose(deta_c, fd_eta, atol=1e-9)
    np.testing.assert_allclose(dzeta_c, fd_zeta, atol=1e-9)


def test_shape_functions_3d_validation() -> None:
    with pytest.raises(ValueError, match="identical shapes"):
        shape_functions_3d(np.zeros(3), np.zeros(4), np.zeros(3))
    with pytest.raises(ValueError, match="finite"):
        shape_functions_3d(np.array([np.nan]), np.array([0.0]), np.array([0.0]))


def test_single_block_affine_matches_rectangular_and_sparse_dense_parity() -> None:
    bounds = ((0.5, 2.5), (-1.0, 1.0), (0.0, 3.0))
    seeds = _affine_box_seeds(bounds)
    op_rect = build_rectangular_operator(bounds, degree=4, use_sparse=False)
    op_sp = build_fbm_3d_single_block(seeds, degree=4, use_sparse=True)
    op_dn = build_fbm_3d_single_block(seeds, degree=4, use_sparse=False, is_reconstructed=False)

    assert op_sp.geometry_status == "reconstructed_blocked"
    assert op_sp.is_reconstructed is True
    assert op_dn.geometry_status == "exact_paper"
    assert op_dn.is_reconstructed is False
    assert sp.issparse(op_sp.laplacian)
    assert isinstance(op_dn.laplacian, np.ndarray)

    np.testing.assert_allclose(op_sp.coords, op_rect.coords, atol=1e-13)
    np.testing.assert_allclose(op_sp.jacobian_det, op_rect.jacobian_det, atol=1e-13)
    np.testing.assert_allclose(op_sp.lgl_weights_nd, op_rect.lgl_weights_nd, atol=1e-14)
    np.testing.assert_array_equal(op_sp.boundary_mask, op_rect.boundary_mask)

    for d_sp, d_dn, d_rect in zip(op_sp.grad_mats, op_dn.grad_mats, op_rect.grad_mats, strict=True):
        np.testing.assert_allclose(d_sp.toarray(), d_dn, atol=1e-13)
        np.testing.assert_allclose(d_dn, d_rect, atol=1e-12)
    np.testing.assert_allclose(op_sp.laplacian.toarray(), op_dn.laplacian, atol=1e-11)
    np.testing.assert_allclose(op_dn.laplacian, op_rect.laplacian, atol=1e-11)


def test_single_block_curved_cofactor_identity_and_polynomial_exactness() -> None:
    seeds = _curved_positive_seeds()
    degree = 6
    op_sp = build_fbm_3d_single_block(seeds, degree=degree, use_sparse=True)
    op_dn = build_fbm_3d_single_block(seeds, degree=degree, use_sparse=False)

    assert op_sp.jacobian_det is not None
    assert np.all(op_sp.jacobian_det > 0.0)

    # Sparse/dense parity on curved block
    for d_sp, d_dn in zip(op_sp.grad_mats, op_dn.grad_mats, strict=True):
        np.testing.assert_allclose(d_sp.toarray(), d_dn, atol=1e-13)
    np.testing.assert_allclose(op_sp.laplacian.toarray(), op_dn.laplacian, atol=1e-11)

    # Independent verification of J and cofactor identity gamma = J * J^{-T} at every node
    xi_1d, _ = lgl_nodes_weights(degree)
    g = np.meshgrid(xi_1d, xi_1d, xi_1d, indexing="ij")
    _, dpsi_dxi, dpsi_deta, dpsi_dzeta = shape_functions_3d(
        g[0].ravel(), g[1].ravel(), g[2].ravel()
    )
    # Note J_mats[n] has columns dx/dxi, dx/deta, dx/dzeta
    j_mats = np.stack([dpsi_dxi @ seeds, dpsi_deta @ seeds, dpsi_dzeta @ seeds], axis=2)
    det_ref = np.linalg.det(j_mats)
    np.testing.assert_allclose(op_sp.jacobian_det, det_ref, atol=1e-13)

    # Verify gamma = det(J) * J^{-T} explicitly against physical differentiation of (x, y, z)
    # Since x, y, z are cubic in (xi, eta, zeta), degree >= 6 guarantees exactness to machine precision.
    x, y, z = op_sp.coords[:, 0], op_sp.coords[:, 1], op_sp.coords[:, 2]
    d_x, d_y, d_z = op_sp.grad_mats
    np.testing.assert_allclose(d_x @ x, np.ones_like(x), atol=1e-11)
    np.testing.assert_allclose(d_y @ x, np.zeros_like(x), atol=1e-11)
    np.testing.assert_allclose(d_z @ x, np.zeros_like(x), atol=1e-11)
    np.testing.assert_allclose(d_x @ y, np.zeros_like(y), atol=1e-11)
    np.testing.assert_allclose(d_y @ y, np.ones_like(y), atol=1e-11)
    np.testing.assert_allclose(d_z @ y, np.zeros_like(y), atol=1e-11)
    np.testing.assert_allclose(d_x @ z, np.zeros_like(z), atol=1e-11)
    np.testing.assert_allclose(d_y @ z, np.zeros_like(z), atol=1e-11)
    np.testing.assert_allclose(d_z @ z, np.ones_like(z), atol=1e-11)

    # Also verify explicit 3x3 cofactor formula matches J * inv(J)^T at every node
    inv_j_t = np.transpose(np.linalg.inv(j_mats), (0, 2, 1))
    cof_ref = det_ref[:, None, None] * inv_j_t
    d_xi, d_eta, d_zeta = dpsi_dxi @ seeds, dpsi_deta @ seeds, dpsi_dzeta @ seeds
    cof_explicit = np.stack(
        [
            np.column_stack([
                d_eta[:, 1] * d_zeta[:, 2] - d_zeta[:, 1] * d_eta[:, 2],
                -d_xi[:, 1] * d_zeta[:, 2] + d_zeta[:, 1] * d_xi[:, 2],
                d_xi[:, 1] * d_eta[:, 2] - d_eta[:, 1] * d_xi[:, 2],
            ]),
            np.column_stack([
                -d_eta[:, 0] * d_zeta[:, 2] + d_zeta[:, 0] * d_eta[:, 2],
                d_xi[:, 0] * d_zeta[:, 2] - d_zeta[:, 0] * d_xi[:, 2],
                -d_xi[:, 0] * d_eta[:, 2] + d_eta[:, 0] * d_xi[:, 2],
            ]),
            np.column_stack([
                d_eta[:, 0] * d_zeta[:, 1] - d_zeta[:, 0] * d_eta[:, 1],
                -d_xi[:, 0] * d_zeta[:, 1] + d_zeta[:, 0] * d_xi[:, 1],
                d_xi[:, 0] * d_eta[:, 1] - d_eta[:, 0] * d_xi[:, 1],
            ]),
        ],
        axis=1,
    )
    np.testing.assert_allclose(cof_explicit, cof_ref, atol=1e-13)

    r2 = x * x + y * y + z * z
    np.testing.assert_allclose(d_x @ r2, 2.0 * x, atol=1e-10)
    np.testing.assert_allclose(d_y @ r2, 2.0 * y, atol=1e-10)
    np.testing.assert_allclose(d_z @ r2, 2.0 * z, atol=1e-10)
    np.testing.assert_allclose(op_sp.laplacian @ r2, np.full_like(x, 6.0), atol=1e-9)

    # Also test full degree-4 polynomial on affine block
    aff_op = build_fbm_3d_single_block(
        _affine_box_seeds(((0.0, 1.5), (-0.5, 1.0), (0.2, 1.2))),
        degree=4,
        use_sparse=True,
    )
    xa, ya, za = aff_op.coords[:, 0], aff_op.coords[:, 1], aff_op.coords[:, 2]
    poly = xa**2 * ya + 2.0 * ya**2 * za - 3.0 * za**2 * xa + xa * ya * za
    dpoly_dx = 2.0 * xa * ya - 3.0 * za**2 + ya * za
    lap_poly = 2.0 * ya + 4.0 * za - 6.0 * xa
    np.testing.assert_allclose(aff_op.grad_mats[0] @ poly, dpoly_dx, atol=1e-11)
    np.testing.assert_allclose(aff_op.laplacian @ poly, lap_poly, atol=1e-10)


def test_single_block_rejects_inverted_and_singular_blocks() -> None:
    # Swapping bottom and top corners flips orientation -> J < 0
    inverted = REFERENCE_SEEDS_3D.copy()
    inverted[0:4], inverted[4:8] = REFERENCE_SEEDS_3D[4:8].copy(), REFERENCE_SEEDS_3D[0:4].copy()
    inverted[8:12], inverted[16:20] = REFERENCE_SEEDS_3D[16:20].copy(), REFERENCE_SEEDS_3D[8:12].copy()
    with pytest.raises(ValueError, match="strictly positive"):
        build_fbm_3d_single_block(inverted, degree=4)

    # Collapsed flat block -> J = 0
    collapsed = REFERENCE_SEEDS_3D.copy()
    collapsed[:, 2] = 0.0
    with pytest.raises(ValueError, match="strictly positive"):
        build_fbm_3d_single_block(collapsed, degree=4)

    # Bad seeds shape
    with pytest.raises(ValueError, match="shape"):
        build_fbm_3d_single_block(np.zeros((8, 3)), degree=4)


def test_single_block_curved_spectral_convergence() -> None:
    seeds = _curved_positive_seeds()
    errors_dx = []
    errors_lap = []
    for deg in (4, 8, 12, 16):
        op = build_fbm_3d_single_block(seeds, degree=deg, use_sparse=True)
        x, y, z = op.coords[:, 0], op.coords[:, 1], op.coords[:, 2]
        u = np.sin(np.pi * x) * np.sin(np.pi * y) * np.sin(np.pi * z)
        du_dx_ex = np.pi * np.cos(np.pi * x) * np.sin(np.pi * y) * np.sin(np.pi * z)
        lap_ex = -3.0 * (np.pi**2) * u

        err_dx = float(np.max(np.abs((op.grad_mats[0] @ u) - du_dx_ex)))
        err_lap = float(np.max(np.abs((op.laplacian @ u) - lap_ex)))
        errors_dx.append(err_dx)
        errors_lap.append(err_lap)

    # Spectral decay across M=4 -> 8 -> 12 -> 16
    assert errors_dx[1] < 1e-2 * errors_dx[0]
    assert errors_dx[2] < 1e-2 * errors_dx[1]
    assert errors_dx[3] < 1e-10
    assert errors_lap[1] < 1e-2 * errors_lap[0]
    assert errors_lap[2] < 1e-2 * errors_lap[1]
    assert errors_lap[3] < 1e-8


def test_presets_omega6_single_block_positive_jacobian_and_bbox() -> None:
    preset = get_domain_3d_presets("omega6_single_block_inferred")
    assert preset["geometry_status"] == "reconstructed_blocked"
    assert preset["is_reconstructed"] is True
    assert preset["n_blocks"] == 1

    seeds = preset["blocks_seeds"][0]
    for deg in (5, 10, 15, 20):
        op = build_fbm_3d_single_block(seeds, degree=deg, use_sparse=True)
        assert op.geometry_status == "reconstructed_blocked"
        assert op.is_reconstructed is True
        assert op.jacobian_det is not None
        assert float(np.min(op.jacobian_det)) > 0.0

    # Verify Fig. 16 bounding-box evidence ~[0.0816, 0.9184] at M=20
    op20 = build_fbm_3d_single_block(seeds, degree=20, use_sparse=True)
    np.testing.assert_allclose(np.min(op20.coords, axis=0), 0.0816, atol=5e-4)
    np.testing.assert_allclose(np.max(op20.coords, axis=0), 0.9184, atol=5e-4)


@pytest.mark.parametrize(
    "domain_id",
    [
        "omega5_solid_stated",
        "omega5_hollow_fig15_inferred",
        "omega6_single_block_inferred",
        "omega6_7block_cubed_sphere",
    ],
)
def test_all_3d_presets_jacobian_volume_and_provenance(domain_id: str) -> None:
    preset = get_domain_3d_presets(domain_id)  # type: ignore[arg-type]
    assert preset["geometry_status"] == "reconstructed_blocked"
    assert preset["is_reconstructed"] is True
    assert len(preset["blocks_seeds"]) == preset["n_blocks"]

    vols = []
    for deg in (2, 3, 5, 10, 15, 20):
        op = build_fbm_3d_multiblock(preset["blocks_seeds"], degree=deg, use_sparse=True)
        assert op.geometry_status == "reconstructed_blocked"
        assert op.is_reconstructed is True
        assert op.jacobian_det is not None
        assert float(np.min(op.jacobian_det)) > 0.0
        vol = float(np.sum(op.lgl_weights_nd * op.jacobian_det))
        vols.append(vol)

    # Quadrature converges rapidly to the mapped block volume as M increases
    assert abs(vols[-1] - vols[-2]) < 1e-11
    assert abs(vols[-1] - vols[-3]) < 1e-11

    if domain_id in ("omega5_solid_stated", "omega5_hollow_fig15_inferred"):
        # Within 0.1% of pi/4
        assert abs(vols[-1] - np.pi / 4.0) / (np.pi / 4.0) < 1e-3
    elif domain_id == "omega6_7block_cubed_sphere":
        # 7-block cubed-sphere achieves high geometric fidelity (< 1% error vs pi/6)
        assert abs(vols[-1] - np.pi / 6.0) / (np.pi / 6.0) < 1e-2


def test_omega6_7block_higher_fidelity_than_single_block() -> None:
    p_single = get_domain_3d_presets("omega6_single_block_inferred")
    p_seven = get_domain_3d_presets("omega6_7block_cubed_sphere")

    op1 = build_fbm_3d_multiblock(p_single["blocks_seeds"], degree=10, use_sparse=True)
    op7 = build_fbm_3d_multiblock(p_seven["blocks_seeds"], degree=10, use_sparse=True)

    assert op1.jacobian_det is not None and op7.jacobian_det is not None
    vol1 = float(np.sum(op1.lgl_weights_nd * op1.jacobian_det))
    vol7 = float(np.sum(op7.lgl_weights_nd * op7.jacobian_det))
    err1 = abs(vol1 - np.pi / 6.0)
    err7 = abs(vol7 - np.pi / 6.0)
    assert err7 < 0.05 * err1


def test_multiblock_interface_pairing_normals_boundary_and_junctions() -> None:
    # 1. omega5_solid_stated: 3 blocks meeting along central vertical line (3 pairs)
    p5s = get_domain_3d_presets("omega5_solid_stated")
    op5s = build_fbm_3d_multiblock(p5s["blocks_seeds"], degree=5, use_sparse=True)
    assert op5s.interface is not None
    assert len(op5s.interface.pairs) == 3

    for pair in op5s.interface.pairs:
        # Paired physical coordinates must match within interface_tol
        np.testing.assert_allclose(
            op5s.coords[pair.node_a], op5s.coords[pair.node_b], atol=1e-11
        )
        # Outward normals must have unit length
        norms = np.linalg.norm(pair.normal, axis=1)
        np.testing.assert_allclose(norms, np.ones_like(norms), atol=1e-13)
        # Central line (x=0.42, y=0.42) is shared by all 3 blocks -> is_junction=True
        central_mask = (
            np.isclose(op5s.coords[pair.node_a, 0], 0.42, atol=1e-10)
            & np.isclose(op5s.coords[pair.node_a, 1], 0.42, atol=1e-10)
        )
        assert np.any(central_mask)
        assert np.all(pair.is_junction[central_mask])
        assert not np.any(pair.is_junction[~central_mask])

        # Exterior boundary_mask: True at z=0, z=1, x=0, y=0, r=1; False strictly inside
        pts = op5s.coords[pair.node_a]
        on_ext = (
            np.isclose(pts[:, 2], 0.0, atol=1e-11)
            | np.isclose(pts[:, 2], 1.0, atol=1e-11)
            | np.isclose(pts[:, 0], 0.0, atol=1e-11)
            | np.isclose(pts[:, 1], 0.0, atol=1e-11)
            | np.isclose(pts[:, 0] ** 2 + pts[:, 1] ** 2, 1.0, atol=1e-10)
        )
        np.testing.assert_array_equal(op5s.boundary_mask[pair.node_a], on_ext)
        np.testing.assert_array_equal(op5s.boundary_mask[pair.node_b], on_ext)

    # 2. omega5_hollow_fig15_inferred: 2 blocks sharing theta=pi/4 face -> 1 pair, no junctions
    p5h = get_domain_3d_presets("omega5_hollow_fig15_inferred")
    op5h = build_fbm_3d_multiblock(p5h["blocks_seeds"], degree=5, use_sparse=True)
    assert op5h.interface is not None
    assert len(op5h.interface.pairs) == 1
    pair5h = op5h.interface.pairs[0]
    np.testing.assert_allclose(
        op5h.coords[pair5h.node_a], op5h.coords[pair5h.node_b], atol=1e-11
    )
    assert not np.any(pair5h.is_junction)
    # Normal from block 0 (0 <= theta <= pi/4) to block 1 (pi/4 <= theta <= pi/2) is (-1/sqrt(2), 1/sqrt(2), 0)
    expected_n = np.tile(
        np.array([-1.0 / np.sqrt(2.0), 1.0 / np.sqrt(2.0), 0.0]),
        (pair5h.normal.shape[0], 1),
    )
    np.testing.assert_allclose(pair5h.normal, expected_n, atol=1e-12)

    # 3. omega6_7block_cubed_sphere: 18 interface pairs (6 cube-cap + 12 cap-cap)
    p6 = get_domain_3d_presets("omega6_7block_cubed_sphere")
    op6 = build_fbm_3d_multiblock(p6["blocks_seeds"], degree=5, use_sparse=True)
    assert op6.interface is not None
    assert len(op6.interface.pairs) == 18
    for pair in op6.interface.pairs:
        np.testing.assert_allclose(
            op6.coords[pair.node_a], op6.coords[pair.node_b], atol=1e-11
        )
        np.testing.assert_allclose(
            np.linalg.norm(pair.normal, axis=1), np.ones(pair.normal.shape[0]), atol=1e-13
        )
        assert np.any(pair.is_junction)


def test_multiblock_dense_sparse_parity_and_validation() -> None:
    p5s = get_domain_3d_presets("omega5_solid_stated")
    op_sp = build_fbm_3d_multiblock(p5s["blocks_seeds"], degree=4, use_sparse=True)
    op_dn = build_fbm_3d_multiblock(
        p5s["blocks_seeds"],
        degree=4,
        coupling_mode="decoupled_exact_dirichlet",
        use_sparse=False,
    )
    assert op_sp.interface is not None and op_sp.interface.mode == "c0_value_and_normal_flux"
    assert op_dn.interface is not None and op_dn.interface.mode == "decoupled_exact_dirichlet"
    for g_sp, g_dn in zip(op_sp.grad_mats, op_dn.grad_mats, strict=True):
        np.testing.assert_allclose(g_sp.toarray(), g_dn, atol=1e-12)
    np.testing.assert_allclose(op_sp.laplacian.toarray(), op_dn.laplacian, atol=1e-10)

    p6s = get_domain_3d_presets("omega6_single_block_inferred")
    op1 = build_fbm_3d_multiblock(p6s["blocks_seeds"], degree=4, use_sparse=True)
    assert op1.interface is None

    with pytest.raises(ValueError, match="at least one block"):
        build_fbm_3d_multiblock([], degree=4)
    with pytest.raises(ValueError, match="interface_tol"):
        build_fbm_3d_multiblock(p6s["blocks_seeds"], degree=4, interface_tol=-1e-3)
    with pytest.raises(ValueError, match="Unknown 3D domain preset"):
        get_domain_3d_presets("invalid_preset")  # type: ignore[arg-type]


def test_multiblock_3d_end_to_end_pde_solve_smoke() -> None:
    prob = get_problem_spec("test4_3d", alpha=0.5, beta=0.8)
    cfg = SolverConfig(use_sparse=True)

    p5h = get_domain_3d_presets("omega5_hollow_fig15_inferred")
    op5h = build_fbm_3d_multiblock(p5h["blocks_seeds"], degree=5, use_sparse=True)
    res = solve_fractional_cable(prob, op5h, n_steps=5, config=cfg)
    exact = prob.exact_fn(op5h.coords, prob.t_final)
    metrics = compute_error_metrics(exact, res.v_final, op5h)
    assert metrics.rms < 5e-3
    assert metrics.l2_lgl is not None and metrics.l2_lgl < 5e-3
    assert op5h.interface is not None
    pair = op5h.interface.pairs[0]
    np.testing.assert_allclose(res.v_final[pair.node_a], res.v_final[pair.node_b], atol=1e-12)
