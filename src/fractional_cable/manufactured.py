"""Module 1: Manufactured solutions, forcing functions, and continuous residuals.

Implements all six benchmark test problems from Section 6 of paper.pdf
(Tests 1-4 in 2D and 3D), including exact solutions, nonlinear reaction terms
Phi(v) and derivatives Phi'(v), the continuous linear fractional cable operator
L[v], printed vs. consistent forcing functions, continuous PDE residuals,
and independent verification of the Test 4 3D Laplacian.

All formulas follow ``research/reproduction_spec.md`` and
``research/equation_audit.md``.
"""

from __future__ import annotations

from typing import Callable

import numpy as np
from scipy.special import gamma as scipy_gamma

from .types import FloatArray, ForcingConvention, ProblemSpec

_SUPPORTED_TESTS = (
    "test1_2d",
    "test1_3d",
    "test2_2d",
    "test2_3d",
    "test3_2d",
    "test4_3d",
)


def _validate_fractional_orders(alpha: float, beta: float) -> tuple[float, float]:
    a = float(alpha)
    b = float(beta)
    if not (np.isfinite(a) and 0.0 < a < 1.0):
        raise ValueError(f"alpha must lie strictly in (0, 1); got {alpha!r}")
    if not (np.isfinite(b) and 0.0 < b < 1.0):
        raise ValueError(f"beta must lie strictly in (0, 1); got {beta!r}")
    return a, b


def _validate_coords(coords: FloatArray, dim: int) -> FloatArray:
    arr = np.asarray(coords, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] != dim:
        raise ValueError(
            f"coords must have shape (N, {dim}); got shape {arr.shape}"
        )
    return arr


def _validate_time(t: float) -> float:
    t_val = float(t)
    if not np.isfinite(t_val) or t_val < 0.0:
        raise ValueError(f"t must be finite and >= 0.0; got {t!r}")
    return t_val


def _make_separable_problem(
    *,
    problem_id: str,
    dim: int,
    alpha: float,
    beta: float,
    t_final: float,
    is_linear: bool,
    time_exponent: float,
    laplacian_eigenvalue: float,
    spatial_fn: Callable[[FloatArray], FloatArray],
    phi_fn: Callable[[FloatArray], FloatArray],
    phi_prime_fn: Callable[[FloatArray], FloatArray],
) -> ProblemSpec:
    """Construct a separable manufactured ProblemSpec v(x,t) = t^p * phi(x)."""
    p = float(time_exponent)
    mu = float(laplacian_eigenvalue)
    gamma_p1 = float(scipy_gamma(p + 1.0))
    gamma_pa = float(scipy_gamma(p + alpha))
    gamma_pb = float(scipy_gamma(p + beta))

    diff_coeff = -mu * gamma_p1 / gamma_pa
    leak_coeff = gamma_p1 / gamma_pb

    def exact_fn(coords: FloatArray, t: float) -> FloatArray:
        arr = _validate_coords(coords, dim)
        t_val = _validate_time(t)
        if t_val == 0.0:
            return np.zeros(arr.shape[0], dtype=np.float64)
        return np.asarray((t_val ** p) * spatial_fn(arr), dtype=np.float64)

    def linear_operator_fn(coords: FloatArray, t: float) -> FloatArray:
        arr = _validate_coords(coords, dim)
        t_val = _validate_time(t)
        if t_val == 0.0:
            # p > 2 in all benchmark problems, so t^(p-1), t^(p+alpha-1),
            # and t^(p+beta-1) all vanish at t = 0.
            return np.zeros(arr.shape[0], dtype=np.float64)
        time_factor = (
            p * (t_val ** (p - 1.0))
            + diff_coeff * (t_val ** (p + alpha - 1.0))
            + leak_coeff * (t_val ** (p + beta - 1.0))
        )
        return np.asarray(time_factor * spatial_fn(arr), dtype=np.float64)

    def forcing_paper_fn(coords: FloatArray, t: float) -> FloatArray:
        lv = linear_operator_fn(coords, t)
        if is_linear:
            return lv
        v_exact = exact_fn(coords, t)
        return np.asarray(lv + phi_fn(v_exact), dtype=np.float64)

    def initial_fn(coords: FloatArray) -> FloatArray:
        arr = _validate_coords(coords, dim)
        return np.zeros(arr.shape[0], dtype=np.float64)

    return ProblemSpec(
        problem_id=problem_id,
        dim=dim,  # type: ignore[arg-type]
        alpha=alpha,
        beta=beta,
        t_final=float(t_final),
        is_linear=is_linear,
        exact_fn=exact_fn,
        forcing_paper_fn=forcing_paper_fn,
        linear_operator_fn=linear_operator_fn,
        phi_fn=phi_fn,
        phi_prime_fn=phi_prime_fn,
        initial_fn=initial_fn,
    )


def get_problem_spec(test_id: str, alpha: float, beta: float) -> ProblemSpec:
    """Return the exact analytical specification for a benchmark test problem.

    Supported ``test_id`` values:
    - ``"test1_2d"``: $v = t^{2+(\\alpha+\\beta)/2} e^{x+y}$, $T=1$, $\\Phi=0$
    - ``"test1_3d"``: $v = t^3 e^{x+y+z}$, $T=1$, $\\Phi=0$
    - ``"test2_2d"``: $v = t^{13/4} \\cos(x)\\cos(y)$, $T=2$, $\\Phi(v)=v^3-v$
    - ``"test2_3d"``: $v = t^{13/4} \\cos(x)\\cos(y)\\cos(z)$, $T=2$, $\\Phi(v)=v^3-v$
    - ``"test3_2d"``: $v = t^3 \\sin(\\pi x)\\sin(\\pi y)$, $T=1$, $\\Phi(v)=v^2-v$
    - ``"test4_3d"``: $v = t^3 \\sin(\\pi x)\\sin(\\pi y)\\sin(\\pi z)$, $T=1$, $\\Phi(v)=v^3$
    """
    a, b = _validate_fractional_orders(alpha, beta)

    def zero_phi(v: FloatArray) -> FloatArray:
        return np.zeros_like(np.asarray(v, dtype=np.float64), dtype=np.float64)

    def cubic_minus_v(v: FloatArray) -> FloatArray:
        arr = np.asarray(v, dtype=np.float64)
        return np.asarray(arr ** 3 - arr, dtype=np.float64)

    def cubic_minus_v_prime(v: FloatArray) -> FloatArray:
        arr = np.asarray(v, dtype=np.float64)
        return np.asarray(3.0 * (arr ** 2) - 1.0, dtype=np.float64)

    def quad_minus_v(v: FloatArray) -> FloatArray:
        arr = np.asarray(v, dtype=np.float64)
        return np.asarray(arr ** 2 - arr, dtype=np.float64)

    def quad_minus_v_prime(v: FloatArray) -> FloatArray:
        arr = np.asarray(v, dtype=np.float64)
        return np.asarray(2.0 * arr - 1.0, dtype=np.float64)

    def cubic_phi(v: FloatArray) -> FloatArray:
        arr = np.asarray(v, dtype=np.float64)
        return np.asarray(arr ** 3, dtype=np.float64)

    def cubic_phi_prime(v: FloatArray) -> FloatArray:
        arr = np.asarray(v, dtype=np.float64)
        return np.asarray(3.0 * (arr ** 2), dtype=np.float64)

    if test_id == "test1_2d":
        return _make_separable_problem(
            problem_id="test1_2d",
            dim=2,
            alpha=a,
            beta=b,
            t_final=1.0,
            is_linear=True,
            time_exponent=2.0 + 0.5 * (a + b),
            laplacian_eigenvalue=2.0,
            spatial_fn=lambda c: np.exp(c[:, 0] + c[:, 1]),
            phi_fn=zero_phi,
            phi_prime_fn=zero_phi,
        )

    if test_id == "test1_3d":
        return _make_separable_problem(
            problem_id="test1_3d",
            dim=3,
            alpha=a,
            beta=b,
            t_final=1.0,
            is_linear=True,
            time_exponent=3.0,
            laplacian_eigenvalue=3.0,
            spatial_fn=lambda c: np.exp(c[:, 0] + c[:, 1] + c[:, 2]),
            phi_fn=zero_phi,
            phi_prime_fn=zero_phi,
        )

    if test_id == "test2_2d":
        return _make_separable_problem(
            problem_id="test2_2d",
            dim=2,
            alpha=a,
            beta=b,
            t_final=2.0,
            is_linear=False,
            time_exponent=13.0 / 4.0,
            laplacian_eigenvalue=-2.0,
            spatial_fn=lambda c: np.cos(c[:, 0]) * np.cos(c[:, 1]),
            phi_fn=cubic_minus_v,
            phi_prime_fn=cubic_minus_v_prime,
        )

    if test_id == "test2_3d":
        return _make_separable_problem(
            problem_id="test2_3d",
            dim=3,
            alpha=a,
            beta=b,
            t_final=2.0,
            is_linear=False,
            time_exponent=13.0 / 4.0,
            laplacian_eigenvalue=-3.0,
            spatial_fn=lambda c: np.cos(c[:, 0]) * np.cos(c[:, 1]) * np.cos(c[:, 2]),
            phi_fn=cubic_minus_v,
            phi_prime_fn=cubic_minus_v_prime,
        )

    if test_id == "test3_2d":
        return _make_separable_problem(
            problem_id="test3_2d",
            dim=2,
            alpha=a,
            beta=b,
            t_final=1.0,
            is_linear=False,
            time_exponent=3.0,
            laplacian_eigenvalue=-2.0 * (np.pi ** 2),
            spatial_fn=lambda c: np.sin(np.pi * c[:, 0]) * np.sin(np.pi * c[:, 1]),
            phi_fn=quad_minus_v,
            phi_prime_fn=quad_minus_v_prime,
        )

    if test_id == "test4_3d":
        return _make_separable_problem(
            problem_id="test4_3d",
            dim=3,
            alpha=a,
            beta=b,
            t_final=1.0,
            is_linear=False,
            time_exponent=3.0,
            laplacian_eigenvalue=-3.0 * (np.pi ** 2),
            spatial_fn=lambda c: (
                np.sin(np.pi * c[:, 0])
                * np.sin(np.pi * c[:, 1])
                * np.sin(np.pi * c[:, 2])
            ),
            phi_fn=cubic_phi,
            phi_prime_fn=cubic_phi_prime,
        )

    raise ValueError(
        f"Unknown test_id {test_id!r}; expected one of {_SUPPORTED_TESTS}"
    )


def eval_forcing(
    problem: ProblemSpec,
    coords: FloatArray,
    t: float,
    forcing_convention: ForcingConvention = "lhs_phi",
) -> FloatArray:
    """Evaluate the manufactured source term under the requested Phi convention.

    - ``"lhs_phi"``: returns ``forcing_paper_fn(coords, t)`` for
      ``L[v] + Phi(v) = f_paper`` (calibrated 2D default).
    - ``"rhs_phi_printed"``: returns ``forcing_paper_fn(coords, t)`` for the
      paper's printed Eq. (4.8) ``L[v] - Phi(v) = f_paper``.
    - ``"rhs_phi_consistent"``: returns ``L[v] - Phi(v)`` so that Eq. (4.8)
      has zero continuous residual.
    """
    if forcing_convention in ("lhs_phi", "rhs_phi_printed"):
        return np.asarray(problem.forcing_paper_fn(coords, t), dtype=np.float64)
    if forcing_convention == "rhs_phi_consistent":
        lv = problem.linear_operator_fn(coords, t)
        phi_v = problem.phi_fn(problem.exact_fn(coords, t))
        return np.asarray(lv - phi_v, dtype=np.float64)
    raise ValueError(f"Unknown forcing_convention {forcing_convention!r}")


def eval_continuous_residual(
    problem: ProblemSpec,
    coords: FloatArray,
    t: float,
    forcing_convention: ForcingConvention = "lhs_phi",
) -> FloatArray:
    """Evaluate the continuous PDE residual for the exact manufactured solution.

    Returns:
    - ``L[v] + Phi(v) - f`` for ``"lhs_phi"`` (identically 0),
    - ``L[v] - Phi(v) - f`` for ``"rhs_phi_printed"`` (identically ``-2*Phi(v)``)
      and ``"rhs_phi_consistent"`` (identically 0).
    """
    lv = problem.linear_operator_fn(coords, t)
    phi_v = problem.phi_fn(problem.exact_fn(coords, t))
    f_val = eval_forcing(problem, coords, t, forcing_convention=forcing_convention)
    if forcing_convention == "lhs_phi":
        return np.asarray(lv + phi_v - f_val, dtype=np.float64)
    if forcing_convention in ("rhs_phi_printed", "rhs_phi_consistent"):
        return np.asarray(lv - phi_v - f_val, dtype=np.float64)
    raise ValueError(f"Unknown forcing_convention {forcing_convention!r}")


def verify_test4_laplacian(
    coords: FloatArray,
    t: float,
    alpha: float = 0.5,
    beta: float = 0.5,
) -> dict[str, FloatArray]:
    """Verify Test 4's 3D Laplacian and printed RL forcing coefficients analytically.

    Computes ``Delta(t^3 sin(pi x) sin(pi y) sin(pi z)) = -3 pi^2 v`` and
    verifies exact agreement with Test 4's printed coefficients
    ``18 pi^2 / Gamma(3 + alpha) * t^(2 + alpha)`` and
    ``6 / Gamma(3 + beta) * t^(2 + beta)`` (with ``Gamma(4) = 6``).
    """
    a, b = _validate_fractional_orders(alpha, beta)
    arr = _validate_coords(coords, 3)
    t_val = _validate_time(t)

    spatial = (
        np.sin(np.pi * arr[:, 0])
        * np.sin(np.pi * arr[:, 1])
        * np.sin(np.pi * arr[:, 2])
    )
    if t_val == 0.0:
        exact_v = np.zeros(arr.shape[0], dtype=np.float64)
        dt_v = np.zeros(arr.shape[0], dtype=np.float64)
        rl_diff_term = np.zeros(arr.shape[0], dtype=np.float64)
        rl_leak_term = np.zeros(arr.shape[0], dtype=np.float64)
        paper_diff_term = np.zeros(arr.shape[0], dtype=np.float64)
        paper_leak_term = np.zeros(arr.shape[0], dtype=np.float64)
    else:
        exact_v = np.asarray((t_val ** 3) * spatial, dtype=np.float64)
        dt_v = np.asarray(3.0 * (t_val ** 2) * spatial, dtype=np.float64)
        gamma_4 = float(scipy_gamma(4.0))
        gamma_3a = float(scipy_gamma(3.0 + a))
        gamma_3b = float(scipy_gamma(3.0 + b))
        rl_diff_term = np.asarray(
            -(gamma_4 / gamma_3a) * (t_val ** (2.0 + a)) * (-3.0 * (np.pi ** 2) * spatial),
            dtype=np.float64,
        )
        rl_leak_term = np.asarray(
            (gamma_4 / gamma_3b) * (t_val ** (2.0 + b)) * spatial,
            dtype=np.float64,
        )
        paper_diff_term = np.asarray(
            (18.0 * (np.pi ** 2) / gamma_3a) * (t_val ** (2.0 + a)) * spatial,
            dtype=np.float64,
        )
        paper_leak_term = np.asarray(
            (6.0 / gamma_3b) * (t_val ** (2.0 + b)) * spatial,
            dtype=np.float64,
        )

    dxx_v = np.asarray(-(np.pi ** 2) * exact_v, dtype=np.float64)
    dyy_v = np.asarray(-(np.pi ** 2) * exact_v, dtype=np.float64)
    dzz_v = np.asarray(-(np.pi ** 2) * exact_v, dtype=np.float64)
    laplacian_v = np.asarray(dxx_v + dyy_v + dzz_v, dtype=np.float64)
    expected_laplacian_v = np.asarray(-3.0 * (np.pi ** 2) * exact_v, dtype=np.float64)

    gamma_4 = float(scipy_gamma(4.0))
    gamma_3a = float(scipy_gamma(3.0 + a))
    gamma_3b = float(scipy_gamma(3.0 + b))

    prob = get_problem_spec("test4_3d", a, b)
    derived_linear_op = np.asarray(dt_v + rl_diff_term + rl_leak_term, dtype=np.float64)
    paper_linear_op = np.asarray(dt_v + paper_diff_term + paper_leak_term, dtype=np.float64)

    return {
        "exact_v": exact_v,
        "dxx_v": dxx_v,
        "dyy_v": dyy_v,
        "dzz_v": dzz_v,
        "laplacian_v": laplacian_v,
        "expected_laplacian_v": expected_laplacian_v,
        "laplacian_residual": np.asarray(laplacian_v - expected_laplacian_v, dtype=np.float64),
        "diffusion_coeff_paper": np.array([18.0 * (np.pi ** 2) / gamma_3a], dtype=np.float64),
        "diffusion_coeff_derived": np.array(
            [3.0 * (np.pi ** 2) * gamma_4 / gamma_3a], dtype=np.float64
        ),
        "leakage_coeff_paper": np.array([6.0 / gamma_3b], dtype=np.float64),
        "leakage_coeff_derived": np.array([gamma_4 / gamma_3b], dtype=np.float64),
        "diffusion_term_residual": np.asarray(rl_diff_term - paper_diff_term, dtype=np.float64),
        "leakage_term_residual": np.asarray(rl_leak_term - paper_leak_term, dtype=np.float64),
        "linear_operator_residual": np.asarray(
            derived_linear_op - prob.linear_operator_fn(arr, t_val), dtype=np.float64
        ),
        "paper_linear_operator_residual": np.asarray(
            paper_linear_op - prob.linear_operator_fn(arr, t_val), dtype=np.float64
        ),
    }


__all__ = [
    "eval_continuous_residual",
    "eval_forcing",
    "get_problem_spec",
    "verify_test4_laplacian",
]
