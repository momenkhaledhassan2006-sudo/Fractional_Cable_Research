"""Unit and analytical verification tests for Modules 4 & 5 (LGL & Rectangular)."""

from __future__ import annotations

import math

import numpy as np
import pytest
import scipy.sparse as sp

from fractional_cable import (
    SpatialOperator,
    build_rectangular_operator,
    legendre_diff_matrix,
    lgl_nodes_weights,
)


@pytest.mark.parametrize("degree", [1, 2, 3, 4, 6, 8, 16, 32])
def test_lgl_nodes_descending_symmetry_weights_and_quadrature_exactness(
    degree: int,
) -> None:
    nodes, weights = lgl_nodes_weights(degree)

    assert nodes.shape == (degree + 1,)
    assert weights.shape == (degree + 1,)
    assert nodes.dtype == np.float64
    assert weights.dtype == np.float64

    # Strictly descending order and exact endpoints [-1, 1]
    assert nodes[0] == 1.0
    assert nodes[-1] == -1.0
    assert np.all(np.diff(nodes) < 0.0)
    assert np.all(weights > 0.0)

    # Symmetry and total integral of 1
    np.testing.assert_allclose(nodes[::-1], -nodes, atol=1e-15, rtol=0.0)
    np.testing.assert_allclose(weights[::-1], weights, atol=1e-15, rtol=0.0)
    assert np.sum(weights) == pytest.approx(2.0, abs=1e-14)

    # Interior nodes satisfy L_M'(x_i) = 0 independently via numpy Legendre basis
    if degree >= 2:
        leg_poly = np.polynomial.legendre.Legendre.basis(degree)
        leg_deriv = leg_poly.deriv()
        leg_deriv2 = leg_deriv.deriv()
        residual = leg_deriv(nodes[1:-1])
        newton_err = residual / leg_deriv2(nodes[1:-1])
        np.testing.assert_allclose(residual, 0.0, atol=1e-11, rtol=0.0)
        np.testing.assert_allclose(newton_err, 0.0, atol=1e-14, rtol=0.0)

    # Quadrature exactness for monomials x^k up to degree 2*M - 1
    for k in range(0, 2 * degree):
        exact_integral = 0.0 if k % 2 == 1 else 2.0 / float(k + 1)
        quad_val = float(np.sum(weights * (nodes ** k)))
        assert quad_val == pytest.approx(exact_integral, abs=1e-13, rel=1e-13)

    # Verify quadrature is NOT exact at degree 2*M using [L_M(x)]^2:
    # exact integral is 2/(2M+1), while LGL quadrature gives (M+1) * 2/(M(M+1)) = 2/M.
    leg_m_vals = np.polynomial.legendre.Legendre.basis(degree)(nodes)
    exact_over = 2.0 / float(2 * degree + 1)
    quad_over = float(np.sum(weights * (leg_m_vals ** 2)))
    assert quad_over == pytest.approx(2.0 / float(degree), abs=1e-13)
    assert abs(quad_over - exact_over) > 1.0 / float(degree + 1)


def test_lgl_closed_form_small_degrees_and_validation() -> None:
    x1, w1 = lgl_nodes_weights(1)
    np.testing.assert_allclose(x1, [1.0, -1.0], atol=1e-15)
    np.testing.assert_allclose(w1, [1.0, 1.0], atol=1e-15)

    x2, w2 = lgl_nodes_weights(2)
    np.testing.assert_allclose(x2, [1.0, 0.0, -1.0], atol=1e-15)
    np.testing.assert_allclose(w2, [1.0 / 3.0, 4.0 / 3.0, 1.0 / 3.0], atol=1e-15)

    x3, w3 = lgl_nodes_weights(3)
    s3 = 1.0 / math.sqrt(5.0)
    np.testing.assert_allclose(x3, [1.0, s3, -s3, -1.0], atol=1e-15)
    np.testing.assert_allclose(w3, [1.0 / 6.0, 5.0 / 6.0, 5.0 / 6.0, 1.0 / 6.0], atol=1e-15)

    x4, w4 = lgl_nodes_weights(4)
    s4 = math.sqrt(3.0 / 7.0)
    np.testing.assert_allclose(x4, [1.0, s4, 0.0, -s4, -1.0], atol=1e-15)
    np.testing.assert_allclose(
        w4, [0.1, 49.0 / 90.0, 32.0 / 45.0, 49.0 / 90.0, 0.1], atol=1e-15
    )

    for bad_deg in (0, -2):
        with pytest.raises(ValueError):
            lgl_nodes_weights(bad_deg)
    for bad_type in (True, False, 2.5, "4"):
        with pytest.raises(TypeError):
            lgl_nodes_weights(bad_type)  # type: ignore[arg-type]


@pytest.mark.parametrize("degree", [1, 2, 4, 8, 16, 32])
def test_legendre_diff_matrix_def21_and_polynomial_exactness(degree: int) -> None:
    nodes, _ = lgl_nodes_weights(degree)
    d_mat = legendre_diff_matrix(nodes)

    assert d_mat.shape == (degree + 1, degree + 1)
    assert d_mat.dtype == np.float64

    # Definition 2.1 diagonal entries
    corner = 0.25 * degree * (degree + 1)
    assert d_mat[0, 0] == pytest.approx(corner, abs=1e-14)
    assert d_mat[-1, -1] == pytest.approx(-corner, abs=1e-14)
    if degree >= 2:
        np.testing.assert_allclose(np.diag(d_mat)[1:-1], 0.0, atol=1e-15)

    # Row sums vanish (derivative of constant 1 is 0)
    np.testing.assert_allclose(np.sum(d_mat, axis=1), 0.0, atol=1e-11)

    # Exact polynomial differentiation up to degree M
    tol = 1e-10 if degree >= 16 else 1e-12
    for k in range(1, degree + 1):
        deriv_num = d_mat @ (nodes ** k)
        deriv_exact = float(k) * (nodes ** (k - 1))
        np.testing.assert_allclose(deriv_num, deriv_exact, atol=tol, rtol=0.0)

    # Degree M + 1 Chebyshev polynomial T_{M+1}(x) cannot be differentiated exactly
    t_over = np.polynomial.chebyshev.Chebyshev.basis(degree + 1)
    u_over = t_over(nodes)
    du_over_exact = t_over.deriv()(nodes)
    err_over = np.max(np.abs(d_mat @ u_over - du_over_exact))
    assert err_over > 0.5


def test_legendre_diff_matrix_validation_and_conditioning_scaling() -> None:
    nodes, _ = lgl_nodes_weights(4)

    # Reject ascending order, duplicates, wrong endpoints, non-finite, wrong dims
    with pytest.raises(ValueError):
        legendre_diff_matrix(nodes[::-1])
    with pytest.raises(ValueError):
        legendre_diff_matrix(np.array([1.0, 0.0, 0.0, -1.0]))
    with pytest.raises(ValueError):
        legendre_diff_matrix(np.array([0.9, 0.0, -1.0]))
    with pytest.raises(ValueError):
        legendre_diff_matrix(np.array([1.0, np.nan, -1.0]))
    with pytest.raises(ValueError):
        legendre_diff_matrix(np.array([1.0]))
    with pytest.raises(ValueError):
        legendre_diff_matrix(nodes.reshape(1, -1))

    # Conditioning scaling: ||D||_2 ~ O(M^2), ||-D_int^2||_2 ~ O(M^4), cond(-D_int^2) ~ O(M^4)
    degrees = np.array([8, 16, 32, 64], dtype=np.float64)
    d_norms = []
    d2_norms = []
    d2_conds = []
    for deg in degrees:
        x, _ = lgl_nodes_weights(int(deg))
        d_mat = legendre_diff_matrix(x)
        d2_int = -(d_mat @ d_mat)[1:-1, 1:-1]
        d_norms.append(np.linalg.norm(d_mat, ord=2))
        d2_norms.append(np.linalg.norm(d2_int, ord=2))
        d2_conds.append(np.linalg.cond(d2_int))

    slope_d = float(np.polyfit(np.log(degrees), np.log(d_norms), 1)[0])
    slope_d2 = float(np.polyfit(np.log(degrees), np.log(d2_norms), 1)[0])
    slope_cond = float(np.polyfit(np.log(degrees), np.log(d2_conds), 1)[0])
    assert 1.85 <= slope_d <= 2.15
    assert 3.70 <= slope_d2 <= 4.30
    assert 3.70 <= slope_cond <= 4.30


def test_rectangular_2d_coordinate_layout_boundary_and_quadrature() -> None:
    bounds = [(0.0, 1.0), (0.0, math.pi)]
    deg = 6
    op = build_rectangular_operator(bounds, degree=deg)

    assert isinstance(op, SpatialOperator)
    assert op.dim == 2
    assert op.degree == deg
    assert op.n_nodes_per_axis == deg + 1
    assert op.block_shapes == ((deg + 1, deg + 1),)
    assert op.interface is None
    assert op.geometry_status == "exact_paper"
    assert op.is_reconstructed is False
    assert "2/(b_k - a_k)" in op.provenance_note

    n = deg + 1
    assert op.coords.shape == (n * n, 2)
    assert op.boundary_mask.shape == (n * n,)
    assert np.sum(op.boundary_mask) == 4 * n - 4
    assert np.all(op.block_ids == 0)

    # Verify strict C-order ij indexing and descending coordinate order per axis
    xi, _ = lgl_nodes_weights(deg)
    x_1d = 0.5 + 0.5 * xi
    y_1d = 0.5 * math.pi + 0.5 * math.pi * xi
    for i in range(n):
        for j in range(n):
            idx = i * n + j
            np.testing.assert_allclose(op.coords[idx], [x_1d[i], y_1d[j]], atol=1e-15)
            on_bdry = i in (0, n - 1) or j in (0, n - 1)
            assert bool(op.boundary_mask[idx]) is on_bdry

    # Physical integral on anisotropic domain [0, 1] x [0, pi]
    # f(x, y) = x^3 * y^2 -> int_0^1 x^3 dx * int_0^pi y^2 dy = (1/4) * (pi^3 / 3)
    assert op.jacobian_det is not None
    x = op.coords[:, 0]
    y = op.coords[:, 1]
    f_vals = (x ** 3) * (y ** 2)
    quad_integral = float(np.sum(op.lgl_weights_nd * op.jacobian_det * f_vals))
    exact_integral = 0.25 * (math.pi ** 3) / 3.0
    assert quad_integral == pytest.approx(exact_integral, rel=1e-13, abs=1e-13)


def test_rectangular_3d_coordinate_layout_boundary_and_diagnostic_node_count() -> None:
    bounds = [(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)]
    op_can = build_rectangular_operator(bounds, degree=5)
    assert op_can.dim == 3
    assert op_can.degree == 5
    assert op_can.n_nodes_per_axis == 6
    assert op_can.coords.shape == (216, 3)
    assert op_can.block_shapes == ((6, 6, 6),)
    assert np.sum(op_can.boundary_mask) == 6**3 - 4**3

    # Verify strict C-order (i * ny + j) * nz + k
    xi, _ = lgl_nodes_weights(5)
    x_1d = 0.5 + 0.5 * xi
    for i in range(6):
        for j in range(6):
            for k in range(6):
                idx = (i * 6 + j) * 6 + k
                np.testing.assert_allclose(
                    op_can.coords[idx], [x_1d[i], x_1d[j], x_1d[k]], atol=1e-15
                )

    # Diagnostic n_nodes_per_axis=degree mode
    op_diag = build_rectangular_operator(bounds, degree=5, n_nodes_per_axis=5)
    assert op_diag.degree == 5
    assert op_diag.n_nodes_per_axis == 5
    assert op_diag.coords.shape == (125, 3)
    assert op_diag.block_shapes == ((5, 5, 5),)
    assert "diagnostic n_nodes_per_axis=5" in op_diag.provenance_note
    assert op_diag.jacobian_det is not None
    # Constant 1 integrates to volume 1.0
    assert float(np.sum(op_diag.lgl_weights_nd * op_diag.jacobian_det)) == pytest.approx(
        1.0, abs=1e-14
    )


@pytest.mark.parametrize(
    ("bounds", "degree"),
    [
        ([(0.0, 1.0), (0.0, 1.0)], 16),
        ([(0.0, math.pi), (0.0, math.pi)], 16),
    ],
)
def test_rectangular_2d_spectral_derivatives_and_laplacian_accuracy(
    bounds: list[tuple[float, float]], degree: int
) -> None:
    op = build_rectangular_operator(bounds, degree=degree)
    d_x, d_y = op.grad_mats
    x = op.coords[:, 0]
    y = op.coords[:, 1]

    # Exact polynomial derivative & Laplacian
    u_poly = 2.0 * (x ** 3) * (y ** 2) - 5.0 * x * (y ** 4)
    du_dx_exact = 6.0 * (x ** 2) * (y ** 2) - 5.0 * (y ** 4)
    du_dy_exact = 4.0 * (x ** 3) * y - 20.0 * x * (y ** 3)
    lap_poly_exact = (12.0 * x * (y ** 2)) + (4.0 * (x ** 3) - 60.0 * x * (y ** 2))
    np.testing.assert_allclose(d_x @ u_poly, du_dx_exact, atol=1e-9)
    np.testing.assert_allclose(d_y @ u_poly, du_dy_exact, atol=1e-9)
    np.testing.assert_allclose(op.laplacian @ u_poly, lap_poly_exact, atol=1e-8)

    # Trigonometric Test 2 spatial function: cos(x) * cos(y) -> Delta u = -2 u
    u_cos = np.cos(x) * np.cos(y)
    np.testing.assert_allclose(d_x @ u_cos, -np.sin(x) * np.cos(y), atol=1e-10)
    np.testing.assert_allclose(d_y @ u_cos, -np.cos(x) * np.sin(y), atol=1e-10)
    np.testing.assert_allclose(op.laplacian @ u_cos, -2.0 * u_cos, atol=1e-9)

    # Exponential Test 1 spatial function: exp(x + y) -> Delta u = 2 u
    u_exp = np.exp(x + y)
    np.testing.assert_allclose(op.laplacian @ u_exp, 2.0 * u_exp, atol=1e-8)

    # Physical integral on [0, 1]^2 and [0, pi]^2
    assert op.jacobian_det is not None
    domain_area = (bounds[0][1] - bounds[0][0]) * (bounds[1][1] - bounds[1][0])
    assert float(np.sum(op.lgl_weights_nd * op.jacobian_det)) == pytest.approx(
        domain_area, rel=1e-13, abs=1e-13
    )
    if math.isclose(bounds[0][1], math.pi):
        # int_{[0,pi]^2} sin(x)*sin(y) dx dy = 4
        int_sin = float(np.sum(op.lgl_weights_nd * op.jacobian_det * (np.sin(x) * np.sin(y))))
        assert int_sin == pytest.approx(4.0, abs=1e-12)


@pytest.mark.parametrize(
    ("bounds", "degree"),
    [
        ([(0.0, 1.0), (0.0, 1.0), (0.0, 1.0)], 12),
        ([(0.0, math.pi), (0.0, math.pi), (0.0, math.pi)], 16),
    ],
)
def test_rectangular_3d_spectral_derivatives_laplacian_and_quadrature(
    bounds: list[tuple[float, float]], degree: int
) -> None:
    op = build_rectangular_operator(bounds, degree=degree)
    d_x, d_y, d_z = op.grad_mats
    x = op.coords[:, 0]
    y = op.coords[:, 1]
    z = op.coords[:, 2]

    # Test 4 spatial function on [0, 1]^3 and smooth trig on [0, pi]^3
    freq = math.pi if math.isclose(bounds[0][1], 1.0) else 1.0
    u_sin = np.sin(freq * x) * np.sin(freq * y) * np.sin(freq * z)
    np.testing.assert_allclose(
        d_x @ u_sin,
        freq * np.cos(freq * x) * np.sin(freq * y) * np.sin(freq * z),
        atol=1e-8,
    )
    np.testing.assert_allclose(
        d_y @ u_sin,
        freq * np.sin(freq * x) * np.cos(freq * y) * np.sin(freq * z),
        atol=1e-8,
    )
    np.testing.assert_allclose(
        d_z @ u_sin,
        freq * np.sin(freq * x) * np.sin(freq * y) * np.cos(freq * z),
        atol=1e-8,
    )
    np.testing.assert_allclose(op.laplacian @ u_sin, -3.0 * (freq ** 2) * u_sin, atol=1e-6)

    # Test 1 / Test 2 3D spatial functions
    u_exp = np.exp(x + y + z)
    np.testing.assert_allclose(op.laplacian @ u_exp, 3.0 * u_exp, atol=1e-6)
    u_cos = np.cos(x) * np.cos(y) * np.cos(z)
    np.testing.assert_allclose(op.laplacian @ u_cos, -3.0 * u_cos, atol=1e-7)

    # Physical volume quadrature
    assert op.jacobian_det is not None
    # int (x^2 + 2 y z) over [a, b]^3
    a, b = bounds[0]
    exact_vol_int = ((b**3 - a**3) / 3.0) * ((b - a) ** 2) + 2.0 * (b - a) * (
        0.5 * (b**2 - a**2)
    ) ** 2
    num_vol_int = float(np.sum(op.lgl_weights_nd * op.jacobian_det * (x**2 + 2.0 * y * z)))
    assert num_vol_int == pytest.approx(exact_vol_int, rel=1e-12, abs=1e-12)


@pytest.mark.parametrize(
    "bounds",
    [
        [(0.0, 1.0), (0.0, math.pi)],
        [(0.0, 1.0), (0.0, math.pi), (-1.0, 2.0)],
    ],
)
def test_rectangular_dense_vs_sparse_parity(bounds: list[tuple[float, float]]) -> None:
    deg = 5
    op_dense = build_rectangular_operator(bounds, degree=deg, use_sparse=False)
    op_sparse = build_rectangular_operator(bounds, degree=deg, use_sparse=True)

    assert not sp.issparse(op_dense.laplacian)
    assert sp.issparse(op_sparse.laplacian)
    assert op_sparse.laplacian.format == "csr"

    np.testing.assert_allclose(
        op_sparse.laplacian.toarray(), op_dense.laplacian, atol=1e-13, rtol=1e-13
    )
    for g_dense, g_sparse in zip(op_dense.grad_mats, op_sparse.grad_mats, strict=True):
        assert sp.issparse(g_sparse)
        assert g_sparse.format == "csr"
        np.testing.assert_allclose(g_sparse.toarray(), g_dense, atol=1e-13, rtol=1e-13)

    rng = np.random.default_rng(12345)
    vec = rng.standard_normal(op_dense.coords.shape[0])
    np.testing.assert_allclose(op_sparse.laplacian @ vec, op_dense.laplacian @ vec, atol=1e-12)


def test_proposition_1_non_symmetry_and_positivity_m6() -> None:
    """Verify DEV-05 / equation_audit.md §4.3 Proposition 1 facts at M = 6."""
    nodes, _ = lgl_nodes_weights(6)
    d_mat = legendre_diff_matrix(nodes)
    a_1d = -(d_mat @ d_mat)[1:-1, 1:-1]

    # 1D interior matrix is NOT symmetric, matching audit exact norms
    skew_2 = np.linalg.norm(a_1d - a_1d.T, ord=2)
    skew_f = np.linalg.norm(a_1d - a_1d.T, ord="fro")
    assert skew_2 == pytest.approx(7.9163, abs=1e-4)
    assert skew_f == pytest.approx(14.3358, abs=1e-4)

    # All eigenvalues of A_1D are real and strictly positive
    eigs_1d = np.linalg.eigvals(a_1d)
    assert np.all(np.abs(eigs_1d.imag) < 1e-12)
    eigs_1d_sorted = np.sort(eigs_1d.real)
    np.testing.assert_allclose(
        eigs_1d_sorted, [2.4674, 9.8754, 21.4709, 50.1246, 56.0617], atol=1e-4
    )

    # Symmetric part is SPD with min eigenvalue ~ 2.3781
    sym_1d = 0.5 * (a_1d + a_1d.T)
    sym_eigs_1d = np.linalg.eigvalsh(sym_1d)
    assert float(sym_eigs_1d[0]) == pytest.approx(2.3781, abs=1e-4)
    assert np.all(sym_eigs_1d > 0.0)

    # 2D interior matrix on [-1, 1]^2 at M = 6
    op_2d = build_rectangular_operator([(-1.0, 1.0), (-1.0, 1.0)], degree=6)
    interior = ~op_2d.boundary_mask
    a_2d = -np.asarray(op_2d.laplacian)[np.ix_(interior, interior)]
    assert np.linalg.norm(a_2d - a_2d.T, ord=2) == pytest.approx(15.8325, abs=1e-4)
    sym_2d = 0.5 * (a_2d + a_2d.T)
    sym_eigs_2d = np.linalg.eigvalsh(sym_2d)
    assert float(sym_eigs_2d[0]) == pytest.approx(4.7562, abs=1e-4)


def test_rectangular_input_validation() -> None:
    with pytest.raises(ValueError):
        build_rectangular_operator([(0.0, 1.0)], degree=4)
    with pytest.raises(ValueError):
        build_rectangular_operator([(0.0, 1.0)] * 4, degree=4)
    with pytest.raises(ValueError):
        build_rectangular_operator([(1.0, 1.0), (0.0, 1.0)], degree=4)
    with pytest.raises(ValueError):
        build_rectangular_operator([(2.0, 1.0), (0.0, 1.0)], degree=4)
    with pytest.raises(ValueError):
        build_rectangular_operator([(0.0, np.inf), (0.0, 1.0)], degree=4)
    with pytest.raises(ValueError):
        build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=0)
    with pytest.raises(TypeError):
        build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=True)
    with pytest.raises(ValueError):
        build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=4, n_nodes_per_axis=1)
    with pytest.raises(TypeError):
        build_rectangular_operator([(0.0, 1.0), (0.0, 1.0)], degree=4, n_nodes_per_axis=False)
