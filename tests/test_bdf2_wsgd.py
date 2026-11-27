"""Unit, convergence, and algebraic verification tests for Modules 2 & 3 (bdf2.py, wsgd.py)."""

from __future__ import annotations

import math

import numpy as np
import pytest
import scipy.sparse as sp
import sympy as sym

from fractional_cable import (
    bdf2_history_rhs,
    build_bdf2_lhs_matrix,
    build_step1_system,
    gl_coefficients,
    wsgd_history_convolution,
    wsgd_weights,
)


@pytest.mark.parametrize("gamma", [0.1, 0.5, 0.9])
def test_gl_and_wsgd_weights_exact_recurrence_and_sum_to_zero(gamma: float) -> None:
    n_max = 15
    g = gl_coefficients(gamma, n_max)
    g_expected = np.array(
        [((-1.0) ** k) * float(sym.binomial(sym.Rational(str(gamma)), k)) for k in range(n_max + 1)],
        dtype=np.float64,
    )
    assert np.allclose(g, g_expected, rtol=1e-13, atol=1e-14)

    w = wsgd_weights(gamma, n_max)
    theta1 = 1.0 + 0.5 * gamma
    theta2 = 0.5 * gamma
    assert w[0] == pytest.approx(theta1, rel=1e-14)
    for k in range(1, n_max + 1):
        assert w[k] == pytest.approx(theta1 * g[k] - theta2 * g[k - 1], rel=1e-14, abs=1e-15)

    # Partial sum sum_{k=0}^N w_k -> 0 as N -> inf (monotonically shrinking remainder)
    w_long = wsgd_weights(gamma, 4000)
    s_50 = abs(float(np.sum(w_long[:51])))
    s_500 = abs(float(np.sum(w_long[:501])))
    s_4000 = abs(float(np.sum(w_long)))
    assert s_4000 < s_500 < s_50
    # Asymptotic remainder of sum_{k=0}^N g_k is O(N^{-gamma})
    assert s_4000 < 2.0 * (4000.0 ** (-gamma))


def test_wsgd_fourier_symbol_and_bdf2_limit() -> None:
    # Symbolic Fourier check (equation_audit.md line 172):
    # ((1 - e^{-s})/s)^gamma * (1 + gamma/2 - gamma/2 * e^{-s}) = 1 + (-gamma^2/8 - 5*gamma/24) s^2 + O(s^3)
    s, gam = sym.symbols("s gamma")
    symbol = ((1 - sym.exp(-s)) / s) ** gam * (1 + gam / 2 - gam / 2 * sym.exp(-s))
    ser = sym.series(symbol, s, 0, 3)
    expected = 1 + (-gam ** 2 / 8 - 5 * gam / 24) * (s ** 2)
    assert sym.simplify(ser.removeO() - expected) == 0

    # At gamma -> 1, WSGD with shifts (0, -1) reduces exactly to BDF2 weights [3/2, -2, 1/2, 0, ...]
    w_bdf2 = wsgd_weights(1.0, 8)
    assert np.allclose(w_bdf2[:3], [1.5, -2.0, 0.5], atol=1e-14)
    assert np.allclose(w_bdf2[3:], 0.0, atol=1e-14)


@pytest.mark.parametrize("gamma", [0.1, 0.5, 0.9])
@pytest.mark.parametrize("p", [2.5, 3.0, 3.25])
def test_wsgd_second_order_convergence_on_monomials(gamma: float, p: float) -> None:
    t_final = 1.0
    exact_rl = math.gamma(p + 1.0) / math.gamma(p + 1.0 - gamma) * (t_final ** (p - gamma))

    errors = []
    for n_steps in (40, 80, 160):
        tau = t_final / n_steps
        t_grid = np.linspace(0.0, t_final, n_steps + 1)
        u_vals = t_grid ** p
        w = wsgd_weights(gamma, n_steps)
        # Eq. (2.2): tau^{-gamma} * (w_0 * u_n + sum_{k=1}^n w_k u_{n-k})
        states = [np.array([u_vals[m]], dtype=np.float64) for m in range(n_steps)]
        hist = float(wsgd_history_convolution(w, states, n_steps)[0])
        approx_rl = (tau ** (-gamma)) * (w[0] * u_vals[n_steps] + hist)
        errors.append(abs(approx_rl - exact_rl))

    co1 = math.log(errors[0] / errors[1]) / math.log(2.0)
    co2 = math.log(errors[1] / errors[2]) / math.log(2.0)
    assert co1 == pytest.approx(2.0, abs=0.05)
    assert co2 == pytest.approx(2.0, abs=0.03)


def test_wsgd_toeplitz_convolution_positivity_lemma3() -> None:
    rng = np.random.default_rng(12345)
    for gamma in (0.15, 0.5, 0.85):
        n_steps = 40
        w = wsgd_weights(gamma, n_steps)
        for _ in range(5):
            u = rng.normal(size=(n_steps + 1, 4))
            quadratic_form = 0.0
            for n in range(n_steps + 1):
                conv_n = w[0] * u[n]
                if n >= 1:
                    conv_n = conv_n + wsgd_history_convolution(w, list(u[:n]), n)
                quadratic_form += float(np.dot(conv_n, u[n]))
            assert quadratic_form >= -1e-13


def test_wsgd_history_convolution_exact_indexing_and_bounds() -> None:
    w = wsgd_weights(0.4, 5)
    # Nonzero U^0 vs zero U^0 to verify k=step_n pairs with states[0] and k=1 with states[step_n - 1]
    states_nonzero = [
        np.array([1.7, -0.3]),  # U^0
        np.array([2.1, 0.8]),   # U^1
        np.array([-0.5, 3.2]),  # U^2
        np.array([4.0, 1.1]),   # U^3
    ]
    states_zero_u0 = [np.array([0.0, 0.0]), *states_nonzero[1:]]

    for step_n in (1, 2, 3, 4):
        expected = sum(w[k] * states_nonzero[step_n - k] for k in range(1, step_n + 1))
        actual = wsgd_history_convolution(w, states_nonzero, step_n)
        assert np.allclose(actual, expected, rtol=1e-14, atol=1e-14)

        actual_zero_u0 = wsgd_history_convolution(w, states_zero_u0, step_n)
        # Difference must be exactly w[step_n] * U^0
        assert np.allclose(actual - actual_zero_u0, w[step_n] * states_nonzero[0], rtol=1e-14, atol=1e-14)

    # Strict bounds validation
    with pytest.raises(ValueError):
        wsgd_history_convolution(w, states_nonzero, 0)
    with pytest.raises(ValueError):
        wsgd_history_convolution(w, states_nonzero, 5)  # len(states) == 4 < 5
    with pytest.raises(ValueError):
        wsgd_history_convolution(w[:3], states_nonzero, 3)  # len(weights) == 3 <= 3
    with pytest.raises(ValueError):
        wsgd_history_convolution(w, [np.array([1.0]), np.array([1.0, 2.0])], 2)
    with pytest.raises(TypeError):
        wsgd_history_convolution(w, states_nonzero, True)  # type: ignore[arg-type]


def test_bdf2_exactness_on_quadratics() -> None:
    c0, c1, c2 = 1.5, -2.3, 4.2
    tau = 0.125
    t_n = 0.75
    v_n = np.array([c0 + c1 * t_n + c2 * (t_n ** 2)], dtype=np.float64)
    v_n1 = np.array([c0 + c1 * (t_n - tau) + c2 * ((t_n - tau) ** 2)], dtype=np.float64)
    v_n2 = np.array([c0 + c1 * (t_n - 2.0 * tau) + c2 * ((t_n - 2.0 * tau) ** 2)], dtype=np.float64)

    dt_bdf2 = (1.5 * v_n - bdf2_history_rhs(v_n1, v_n2)) / tau
    dt_exact = c1 + 2.0 * c2 * t_n
    assert np.allclose(dt_bdf2, [dt_exact], rtol=1e-13, atol=1e-13)


@pytest.mark.parametrize(("alpha", "beta"), [(0.1, 0.5), (0.5, 0.5), (0.9, 0.2)])
def test_bdf2_wsgd_scalar_cable_ode_second_order_convergence(alpha: float, beta: float) -> None:
    """Solve v'(t) + lam * D_t^{1-alpha} v(t) + D_t^{1-beta} v(t) = f(t) in 0D."""
    lam = 2.0 * (math.pi ** 2)
    p = 3.25
    t_final = 1.0
    lap_scalar = np.array([[-lam]], dtype=np.float64)

    def v_exact(t: float) -> float:
        return t ** p

    def f_exact(t: float) -> float:
        if t == 0.0:
            return 0.0
        g_p1 = math.gamma(p + 1.0)
        return (
            p * (t ** (p - 1.0))
            + lam * g_p1 / math.gamma(p + alpha) * (t ** (p + alpha - 1.0))
            + g_p1 / math.gamma(p + beta) * (t ** (p + beta - 1.0))
        )

    errors = []
    for n_steps in (20, 40, 80):
        tau = t_final / n_steps
        w_a = wsgd_weights(1.0 - alpha, n_steps)
        w_b = wsgd_weights(1.0 - beta, n_steps)

        v_hist = [np.array([0.0], dtype=np.float64)]
        # Step 1 (separate from BDF2)
        a1, b1 = build_step1_system(
            scheme="linear_full_weight",
            tau=tau,
            alpha=alpha,
            beta=beta,
            w0_alpha=float(w_a[0]),
            w1_alpha=float(w_a[1]),
            w0_beta=float(w_b[0]),
            w1_beta=float(w_b[1]),
            laplacian=lap_scalar,
            v0=v_hist[0],
            f0=np.array([f_exact(0.0)]),
            f_half=np.array([f_exact(0.5 * tau)]),
            f1=np.array([f_exact(tau)]),
            phi_v0=np.array([0.0]),
            phi_placement="lhs",
        )
        v1 = np.linalg.solve(a1, b1)
        v_hist.append(v1)

        # BDF2 steps n >= 2
        a_bdf2 = build_bdf2_lhs_matrix(1, tau, alpha, beta, float(w_a[0]), float(w_b[0]), lap_scalar)
        for n in range(2, n_steps + 1):
            t_n = n * tau
            lap_hist = [lap_scalar @ v_m for v_m in v_hist]
            hist_a = wsgd_history_convolution(w_a, lap_hist, n)
            hist_b = wsgd_history_convolution(w_b, v_hist, n)
            rhs = (
                bdf2_history_rhs(v_hist[n - 1], v_hist[n - 2])
                + (tau ** alpha) * hist_a
                - (tau ** beta) * hist_b
                + tau * np.array([f_exact(t_n)])
            )
            v_n = np.linalg.solve(a_bdf2, rhs)
            v_hist.append(v_n)

        errors.append(abs(float(v_hist[-1][0]) - v_exact(t_final)))

    co = math.log(errors[1] / errors[2]) / math.log(2.0)
    assert co > 1.93
    assert errors[2] < errors[1] < errors[0]


def test_step1_schemes_distinct_and_separate_from_bdf2() -> None:
    tau = 0.25
    alpha, beta = 0.4, 0.7
    w_a = wsgd_weights(1.0 - alpha, 2)
    w_b = wsgd_weights(1.0 - beta, 2)
    lap = np.array([[-4.0]], dtype=np.float64)

    # Nonzero v0 and nonlinear Phi(v0) to exercise every term in Step 1
    v0 = np.array([0.3], dtype=np.float64)
    phi_v0 = v0 ** 3 - v0
    f0 = np.array([0.1], dtype=np.float64)
    f_half = np.array([0.6], dtype=np.float64)
    f1 = np.array([1.7], dtype=np.float64)

    a_bdf2 = build_bdf2_lhs_matrix(1, tau, alpha, beta, float(w_a[0]), float(w_b[0]), lap)

    a_lin, b_lin_lhs = build_step1_system(
        "linear_full_weight",
        tau, alpha, beta,
        float(w_a[0]), float(w_a[1]), float(w_b[0]), float(w_b[1]),
        lap, v0, f0, f_half, f1, phi_v0, phi_placement="lhs",
    )
    _, b_lin_rhs = build_step1_system(
        "linear_full_weight",
        tau, alpha, beta,
        float(w_a[0]), float(w_a[1]), float(w_b[0]), float(w_b[1]),
        lap, v0, f0, f_half, f1, phi_v0, phi_placement="rhs",
    )
    a_imp, b_imp = build_step1_system(
        "implicit_newton_full_weight",
        tau, alpha, beta,
        float(w_a[0]), float(w_a[1]), float(w_b[0]), float(w_b[1]),
        lap, v0, f0, f_half, f1, phi_v0, phi_placement="lhs",
    )
    a_cn_mid, b_cn_mid = build_step1_system(
        "printed_half_weight_cn_midpoint",
        tau, alpha, beta,
        float(w_a[0]), float(w_a[1]), float(w_b[0]), float(w_b[1]),
        lap, v0, f0, f_half, f1, phi_v0, phi_placement="lhs",
    )
    a_cn_avg, b_cn_avg = build_step1_system(
        "printed_half_weight_cn_avg",
        tau, alpha, beta,
        float(w_a[0]), float(w_a[1]), float(w_b[0]), float(w_b[1]),
        lap, v0, f0, f_half, f1, phi_v0, phi_placement="lhs",
    )

    # Full-weight vs half-weight vs BDF2 LHS matrices are distinct (1 vs 0.5 vs 1.5 diagonal offset)
    assert np.allclose(a_lin, a_imp)
    assert np.allclose(a_cn_mid, a_cn_avg)
    assert float(a_bdf2[0, 0] - a_lin[0, 0]) == pytest.approx(0.5, abs=1e-14)
    assert not np.allclose(a_lin, a_cn_mid)

    # Phi placement sign in linear_full_weight vs implicit (which excludes Phi)
    assert np.allclose(b_imp - b_lin_lhs, tau * phi_v0, atol=1e-14)
    assert np.allclose(b_lin_rhs - b_imp, tau * phi_v0, atol=1e-14)

    # Half-weight midpoint vs average forcing
    assert np.allclose(b_cn_avg - b_cn_mid, tau * (0.5 * (f0 + f1) - f_half), atol=1e-14)


def test_sparse_and_dense_bdf2_and_step1_parity() -> None:
    n_dof = 6
    diag = -2.0 * np.ones(n_dof, dtype=np.float64)
    off = np.ones(n_dof - 1, dtype=np.float64)
    lap_dense = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    lap_csr_mat = sp.csr_matrix(lap_dense)
    lap_csr_arr = sp.csr_array(lap_dense)

    tau = 0.1
    alpha, beta = 0.35, 0.75
    w_a = wsgd_weights(1.0 - alpha, 2)
    w_b = wsgd_weights(1.0 - beta, 2)

    a_dense = build_bdf2_lhs_matrix(n_dof, tau, alpha, beta, float(w_a[0]), float(w_b[0]), lap_dense)
    a_mat = build_bdf2_lhs_matrix(n_dof, tau, alpha, beta, float(w_a[0]), float(w_b[0]), lap_csr_mat)
    a_arr = build_bdf2_lhs_matrix(n_dof, tau, alpha, beta, float(w_a[0]), float(w_b[0]), lap_csr_arr)

    assert isinstance(a_dense, np.ndarray)
    assert isinstance(a_mat, sp.spmatrix)
    assert isinstance(a_arr, sp.sparray)
    assert np.allclose(a_dense, a_mat.toarray(), atol=1e-14)
    assert np.allclose(a_dense, a_arr.toarray(), atol=1e-14)

    v0 = np.linspace(0.1, 0.6, n_dof, dtype=np.float64)
    f0 = np.ones(n_dof, dtype=np.float64)
    f_half = 1.5 * np.ones(n_dof, dtype=np.float64)
    f1 = 2.0 * np.ones(n_dof, dtype=np.float64)
    phi_v0 = v0 ** 3

    s_dense, r_dense = build_step1_system(
        "linear_full_weight", tau, alpha, beta,
        float(w_a[0]), float(w_a[1]), float(w_b[0]), float(w_b[1]),
        lap_dense, v0, f0, f_half, f1, phi_v0, "lhs",
    )
    s_mat, r_mat = build_step1_system(
        "linear_full_weight", tau, alpha, beta,
        float(w_a[0]), float(w_a[1]), float(w_b[0]), float(w_b[1]),
        lap_csr_mat, v0, f0, f_half, f1, phi_v0, "lhs",
    )
    s_arr, r_arr = build_step1_system(
        "linear_full_weight", tau, alpha, beta,
        float(w_a[0]), float(w_a[1]), float(w_b[0]), float(w_b[1]),
        lap_csr_arr, v0, f0, f_half, f1, phi_v0, "lhs",
    )
    assert isinstance(s_dense, np.ndarray)
    assert isinstance(s_mat, sp.spmatrix)
    assert isinstance(s_arr, sp.sparray)
    assert np.allclose(s_dense, s_mat.toarray(), atol=1e-14)
    assert np.allclose(s_dense, s_arr.toarray(), atol=1e-14)
    assert np.allclose(r_dense, r_mat, atol=1e-14)
    assert np.allclose(r_dense, r_arr, atol=1e-14)
