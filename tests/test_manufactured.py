"""Unit and symbolic verification tests for Module 1 (manufactured.py)."""

from __future__ import annotations

import numpy as np
import pytest
import sympy as sp

from fractional_cable import (
    eval_continuous_residual,
    eval_forcing,
    get_problem_spec,
    verify_test4_laplacian,
)


def _symbolic_rl_monomial_derivative(
    t_sym: sp.Symbol, exponent: sp.Expr, gamma_order: sp.Expr
) -> sp.Expr:
    """Compute {}_{0}^{RL} D_t^{gamma_order} (t^exponent) directly from Eq. (1.6)."""
    zeta = sp.Symbol("zeta", positive=True)
    integral = sp.integrate((t_sym - zeta) ** (-gamma_order) * (zeta ** exponent), (zeta, 0, t_sym))
    return sp.simplify(sp.diff(integral, t_sym) / sp.gamma(1 - gamma_order))


@pytest.mark.parametrize(
    ("test_id", "alpha_rat", "beta_rat"),
    [
        ("test1_2d", sp.Rational(1, 5), sp.Rational(3, 5)),
        ("test1_3d", sp.Rational(1, 4), sp.Rational(3, 4)),
        ("test2_2d", sp.Rational(3, 10), sp.Rational(3, 10)),
        ("test2_3d", sp.Rational(1, 2), sp.Rational(3, 5)),
        ("test3_2d", sp.Rational(2, 5), sp.Rational(4, 5)),
        ("test4_3d", sp.Rational(1, 2), sp.Rational(4, 5)),
    ],
)
def test_symbolic_exact_solutions_rl_derivatives_laplacians_and_residuals(
    test_id: str, alpha_rat: sp.Rational, beta_rat: sp.Rational
) -> None:
    x, y, z = sp.symbols("x y z", real=True)
    t_sym = sp.Symbol("t", positive=True)
    alpha_f = float(alpha_rat)
    beta_f = float(beta_rat)

    if test_id == "test1_2d":
        p_exp = 2 + (alpha_rat + beta_rat) / 2
        spatial = sp.exp(x + y)
        phi_expr = sp.Integer(0)
        coords_vars = (x, y)
        pts = np.array([[0.15, 0.25], [0.7, 0.9], [0.0, 1.0]], dtype=np.float64)
        t_val = 0.75
    elif test_id == "test1_3d":
        p_exp = sp.Integer(3)
        spatial = sp.exp(x + y + z)
        phi_expr = sp.Integer(0)
        coords_vars = (x, y, z)
        pts = np.array([[0.1, 0.2, 0.3], [0.8, 0.5, 0.9]], dtype=np.float64)
        t_val = 0.6
    elif test_id == "test2_2d":
        p_exp = sp.Rational(13, 4)
        spatial = sp.cos(x) * sp.cos(y)
        v_sym_tmp = (t_sym ** p_exp) * spatial
        phi_expr = v_sym_tmp ** 3 - v_sym_tmp
        coords_vars = (x, y)
        pts = np.array([[0.4, 1.1], [2.0, 2.5], [np.pi / 3, np.pi / 4]], dtype=np.float64)
        t_val = 1.4
    elif test_id == "test2_3d":
        p_exp = sp.Rational(13, 4)
        spatial = sp.cos(x) * sp.cos(y) * sp.cos(z)
        v_sym_tmp = (t_sym ** p_exp) * spatial
        phi_expr = v_sym_tmp ** 3 - v_sym_tmp
        coords_vars = (x, y, z)
        pts = np.array([[0.3, 0.7, 1.2], [2.1, 1.5, 0.8]], dtype=np.float64)
        t_val = 1.25
    elif test_id == "test3_2d":
        p_exp = sp.Integer(3)
        spatial = sp.sin(sp.pi * x) * sp.sin(sp.pi * y)
        v_sym_tmp = (t_sym ** p_exp) * spatial
        phi_expr = v_sym_tmp ** 2 - v_sym_tmp
        coords_vars = (x, y)
        pts = np.array([[0.25, 0.6], [1.2, 0.8], [0.5, 0.5]], dtype=np.float64)
        t_val = 0.85
    else:
        assert test_id == "test4_3d"
        p_exp = sp.Integer(3)
        spatial = sp.sin(sp.pi * x) * sp.sin(sp.pi * y) * sp.sin(sp.pi * z)
        v_sym_tmp = (t_sym ** p_exp) * spatial
        phi_expr = v_sym_tmp ** 3
        coords_vars = (x, y, z)
        pts = np.array([[0.25, 0.35, 0.45], [0.6, 0.7, 0.2]], dtype=np.float64)
        t_val = 0.9

    v_sym = (t_sym ** p_exp) * spatial
    dt_v_sym = sp.diff(v_sym, t_sym)
    lap_spatial_sym = sum(sp.diff(spatial, var, 2) for var in coords_vars)

    rl_diff_time = _symbolic_rl_monomial_derivative(t_sym, p_exp, 1 - alpha_rat)
    rl_leak_time = _symbolic_rl_monomial_derivative(t_sym, p_exp, 1 - beta_rat)

    # L[v] = d_t v - D_t^{1-alpha}(Delta v) + D_t^{1-beta}(v)
    lv_sym = sp.simplify(dt_v_sym - rl_diff_time * lap_spatial_sym + rl_leak_time * spatial)
    f_paper_sym = sp.simplify(lv_sym + phi_expr)
    f_consistent_rhs_sym = sp.simplify(lv_sym - phi_expr)

    v_sym_u = sp.Symbol("u")
    if test_id.startswith("test1"):
        phi_u = sp.Integer(0)
    elif test_id.startswith("test2"):
        phi_u = v_sym_u ** 3 - v_sym_u
    elif test_id == "test3_2d":
        phi_u = v_sym_u ** 2 - v_sym_u
    else:
        phi_u = v_sym_u ** 3
    phi_prime_u = sp.diff(phi_u, v_sym_u)

    prob = get_problem_spec(test_id, alpha_f, beta_f)
    assert prob.dim == len(coords_vars)

    subs_common = {t_sym: sp.Float(t_val, 30)}
    for i in range(pts.shape[0]):
        subs = dict(subs_common)
        for var, val in zip(coords_vars, pts[i]):
            subs[var] = sp.Float(float(val), 30)
        v_expected_i = float(v_sym.evalf(subs=subs))
        lv_expected_i = float(lv_sym.evalf(subs=subs))
        fp_expected_i = float(f_paper_sym.evalf(subs=subs))
        fc_expected_i = float(f_consistent_rhs_sym.evalf(subs=subs))
        phi_expected_i = float(phi_u.evalf(subs={v_sym_u: v_expected_i}))
        phi_p_expected_i = float(phi_prime_u.evalf(subs={v_sym_u: v_expected_i}))

        pt_row = pts[i : i + 1]
        v_num = prob.exact_fn(pt_row, t_val)
        lv_num = prob.linear_operator_fn(pt_row, t_val)
        fp_num = prob.forcing_paper_fn(pt_row, t_val)
        phi_num = prob.phi_fn(v_num)
        phi_p_num = prob.phi_prime_fn(v_num)

        assert np.allclose(v_num, [v_expected_i], rtol=1e-13, atol=1e-14)
        assert np.allclose(lv_num, [lv_expected_i], rtol=1e-12, atol=1e-13)
        assert np.allclose(fp_num, [fp_expected_i], rtol=1e-12, atol=1e-13)
        assert np.allclose(phi_num, [phi_expected_i], rtol=1e-13, atol=1e-14)
        assert np.allclose(phi_p_num, [phi_p_expected_i], rtol=1e-13, atol=1e-14)
        assert np.allclose(
            eval_forcing(prob, pt_row, t_val, "rhs_phi_consistent"),
            [fc_expected_i],
            rtol=1e-12,
            atol=1e-13,
        )

    # Check forcing conventions and continuous residuals across all points at once
    f_lhs = eval_forcing(prob, pts, t_val, "lhs_phi")
    f_rhs_printed = eval_forcing(prob, pts, t_val, "rhs_phi_printed")
    assert np.allclose(f_lhs, f_rhs_printed, rtol=0.0, atol=0.0)

    res_lhs = eval_continuous_residual(prob, pts, t_val, "lhs_phi")
    res_rhs_consistent = eval_continuous_residual(prob, pts, t_val, "rhs_phi_consistent")
    res_rhs_printed = eval_continuous_residual(prob, pts, t_val, "rhs_phi_printed")
    phi_exact = prob.phi_fn(prob.exact_fn(pts, t_val))

    assert np.allclose(res_lhs, 0.0, atol=1e-13)
    assert np.allclose(res_rhs_consistent, 0.0, atol=1e-13)
    assert np.allclose(res_rhs_printed, -2.0 * phi_exact, rtol=1e-13, atol=1e-13)
    if not prob.is_linear:
        assert np.max(np.abs(res_rhs_printed)) > 1e-6


def test_test4_laplacian_and_printed_coefficients_exact() -> None:
    x, y, z, t_sym, a_sym, b_sym = sp.symbols("x y z t alpha beta", positive=True)
    v_sym = (t_sym ** 3) * sp.sin(sp.pi * x) * sp.sin(sp.pi * y) * sp.sin(sp.pi * z)
    lap_sym = sp.simplify(sp.diff(v_sym, x, 2) + sp.diff(v_sym, y, 2) + sp.diff(v_sym, z, 2))
    assert sp.simplify(lap_sym + 3 * (sp.pi ** 2) * v_sym) == 0

    rl_diff_coeff = sp.simplify(3 * (sp.pi ** 2) * sp.gamma(4) / sp.gamma(3 + a_sym))
    rl_leak_coeff = sp.simplify(sp.gamma(4) / sp.gamma(3 + b_sym))
    assert sp.simplify(rl_diff_coeff - 18 * (sp.pi ** 2) / sp.gamma(3 + a_sym)) == 0
    assert sp.simplify(rl_leak_coeff - 6 / sp.gamma(3 + b_sym)) == 0

    coords = np.array([[0.2, 0.4, 0.7], [0.5, 0.5, 0.5], [0.9, 0.1, 0.3]], dtype=np.float64)
    # 2-arg call (as specified in dispatch)
    report_default = verify_test4_laplacian(coords, 0.8)
    assert np.allclose(report_default["laplacian_residual"], 0.0, atol=1e-13)
    assert np.allclose(report_default["diffusion_term_residual"], 0.0, atol=1e-13)
    assert np.allclose(report_default["leakage_term_residual"], 0.0, atol=1e-13)
    assert np.allclose(report_default["linear_operator_residual"], 0.0, atol=1e-13)
    assert np.allclose(report_default["paper_linear_operator_residual"], 0.0, atol=1e-13)
    assert np.allclose(
        report_default["diffusion_coeff_paper"],
        report_default["diffusion_coeff_derived"],
        rtol=1e-14,
    )
    assert np.allclose(
        report_default["leakage_coeff_paper"],
        report_default["leakage_coeff_derived"],
        rtol=1e-14,
    )

    # Arbitrary (alpha, beta)
    report_ab = verify_test4_laplacian(coords, 0.65, alpha=0.2, beta=0.8)
    assert np.allclose(report_ab["laplacian_residual"], 0.0, atol=1e-13)
    assert np.allclose(report_ab["linear_operator_residual"], 0.0, atol=1e-13)


def test_t_zero_behavior_and_input_validation() -> None:
    for test_id, dim in (
        ("test1_2d", 2),
        ("test1_3d", 3),
        ("test2_2d", 2),
        ("test2_3d", 3),
        ("test3_2d", 2),
        ("test4_3d", 3),
    ):
        prob = get_problem_spec(test_id, 0.3, 0.7)
        coords = np.full((4, dim), 0.4, dtype=np.float64)
        assert np.allclose(prob.initial_fn(coords), 0.0, atol=0.0)
        assert np.allclose(prob.exact_fn(coords, 0.0), 0.0, atol=0.0)
        assert np.allclose(prob.linear_operator_fn(coords, 0.0), 0.0, atol=0.0)
        assert np.allclose(prob.forcing_paper_fn(coords, 0.0), 0.0, atol=0.0)
        assert np.allclose(eval_continuous_residual(prob, coords, 0.0, "lhs_phi"), 0.0, atol=0.0)

    with pytest.raises(ValueError):
        get_problem_spec("unknown_test", 0.5, 0.5)
    with pytest.raises(ValueError):
        get_problem_spec("test1_2d", 0.0, 0.5)
    with pytest.raises(ValueError):
        get_problem_spec("test1_2d", 0.5, 1.0)

    prob2 = get_problem_spec("test2_2d", 0.4, 0.6)
    with pytest.raises(ValueError):
        prob2.exact_fn(np.zeros((3, 3)), 0.5)
    with pytest.raises(ValueError):
        prob2.exact_fn(np.zeros((3, 2)), -0.1)
    with pytest.raises(ValueError):
        eval_forcing(prob2, np.zeros((2, 2)), 0.5, "invalid")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        eval_continuous_residual(prob2, np.zeros((2, 2)), 0.5, "invalid")  # type: ignore[arg-type]
