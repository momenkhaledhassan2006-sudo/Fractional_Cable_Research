"""Module 2: BDF2 temporal discretization and separate Step 1 starting schemes.

Implements:
- BDF2 history right-hand side ``2 * V^{n-1} - 0.5 * V^{n-2}`` (Eq. 2.1 / 4.8).
- BDF2-WSGD left-hand-side operator ``A`` (Eq. 4.5 / 4.9) for both dense
  ``np.ndarray`` and SciPy sparse (``spmatrix`` / ``sparray``) matrices.
- Special first-step (``n = 1``) starting systems kept strictly separate from
  BDF2 time stepping, supporting all four ``Step1Scheme`` options:
  - ``"linear_full_weight"``: calibrated inference for 2D rectangular domains
    (``Phi`` frozen at ``V^0``; authors' own Step 1 code unconfirmed).
  - ``"implicit_newton_full_weight"``: labelled diagnostic treating ``Phi(V^1)``
    implicitly via Newton iteration (RHS returned excludes ``Phi(V^1)``).
  - ``"printed_half_weight_cn_midpoint"`` and ``"printed_half_weight_cn_avg"``:
    paper's printed p. 8 half-weight Crank-Nicolson scheme (does NOT reproduce
    Table 3), with ``V^{1/2}`` approximated at ``V^0`` because ``V^{1/2}`` is
    undefined in the paper.
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import scipy.sparse as sp

from .types import FloatArray, MatrixLike, Step1Scheme


def _validate_step_params(tau: float, alpha: float, beta: float) -> tuple[float, float, float]:
    tau_val = float(tau)
    a = float(alpha)
    b = float(beta)
    if not (np.isfinite(tau_val) and tau_val > 0.0):
        raise ValueError(f"tau must be finite and > 0; got {tau!r}")
    if not (np.isfinite(a) and 0.0 < a < 1.0):
        raise ValueError(f"alpha must lie strictly in (0, 1); got {alpha!r}")
    if not (np.isfinite(b) and 0.0 < b < 1.0):
        raise ValueError(f"beta must lie strictly in (0, 1); got {beta!r}")
    return tau_val, a, b


def _build_scaled_identity_minus_laplacian(
    n_dof: int,
    diag_coeff: float,
    lap_coeff: float,
    laplacian: MatrixLike,
) -> MatrixLike:
    """Build ``diag_coeff * I - lap_coeff * laplacian`` preserving dense/sparse kind."""
    if n_dof <= 0:
        raise ValueError(f"n_dof must be positive; got {n_dof!r}")
    if laplacian.shape != (n_dof, n_dof):
        raise ValueError(
            f"laplacian must have shape ({n_dof}, {n_dof}); got {laplacian.shape}"
        )

    if sp.issparse(laplacian):
        if isinstance(laplacian, sp.sparray):
            ident = sp.eye_array(n_dof, dtype=np.float64, format="csr")
        else:
            ident = sp.eye(n_dof, dtype=np.float64, format="csr")
        return diag_coeff * ident - lap_coeff * laplacian.tocsr()

    lap_dense = np.asarray(laplacian, dtype=np.float64)
    return np.asarray(
        diag_coeff * np.eye(n_dof, dtype=np.float64) - lap_coeff * lap_dense,
        dtype=np.float64,
    )


def bdf2_history_rhs(v_prev1: FloatArray, v_prev2: FloatArray) -> FloatArray:
    """Return the BDF2 two-step history term ``2 * V^{n-1} - 0.5 * V^{n-2}``.

    Follows Lemma 1, Eq. (2.1) and Eq. (4.8) after multiplying the BDF2 time
    derivative ``(3 V^n - 4 V^{n-1} + V^{n-2}) / (2 tau)`` by ``tau``.
    """
    arr1 = np.asarray(v_prev1, dtype=np.float64)
    arr2 = np.asarray(v_prev2, dtype=np.float64)
    if arr1.shape != arr2.shape:
        raise ValueError(
            f"v_prev1 and v_prev2 must have identical shapes; got {arr1.shape} vs {arr2.shape}"
        )
    return np.asarray(2.0 * arr1 - 0.5 * arr2, dtype=np.float64)


def build_bdf2_lhs_matrix(
    n_dof: int,
    tau: float,
    alpha: float,
    beta: float,
    w0_alpha: float,
    w0_beta: float,
    laplacian: MatrixLike,
) -> MatrixLike:
    """Construct the BDF2-WSGD LHS matrix ``A`` for ``n >= 2`` (Eqs. 4.5 / 4.9).

    .. math::
        \\mathcal{A} = \\left(\\frac{3}{2} + \\tau^{\\beta} w_0^{(1-\\beta)}\\right) I
                      - \\tau^{\\alpha} w_0^{(1-\\alpha)} \\Delta^{(2)}

    Supports both dense ``np.ndarray`` and SciPy sparse (``spmatrix``/``sparray``)
    discrete Laplacians.
    """
    tau_val, a, b = _validate_step_params(tau, alpha, beta)
    diag_coeff = 1.5 + (tau_val ** b) * float(w0_beta)
    lap_coeff = (tau_val ** a) * float(w0_alpha)
    return _build_scaled_identity_minus_laplacian(n_dof, diag_coeff, lap_coeff, laplacian)


def build_step1_system(
    scheme: Step1Scheme,
    tau: float,
    alpha: float,
    beta: float,
    w0_alpha: float,
    w1_alpha: float,
    w0_beta: float,
    w1_beta: float,
    laplacian: MatrixLike,
    v0: FloatArray,
    f0: FloatArray,
    f_half: FloatArray,
    f1: FloatArray,
    phi_v0: FloatArray,
    phi_placement: Literal["lhs", "rhs"] = "lhs",
) -> tuple[MatrixLike, FloatArray]:
    """Construct the Step 1 (``n = 1``) linear matrix and known RHS vector.

    This starting procedure is intentionally kept separate from BDF2 (``n >= 2``).

    Scheme semantics:
    - ``"linear_full_weight"``: **Calibrated inference for 2D rectangular domains**
      (authors' own Step 1 code remains unconfirmed). Uses full WSGD weights with
      ``Phi`` frozen explicitly at ``V^0``:
      ``(1 + tau^beta w0_beta) V^1 - tau^alpha w0_alpha Delta^(2) V^1
      = V^0 + tau^alpha w1_alpha Delta^(2) V^0 - tau^beta w1_beta V^0
      + tau f^1 + s_phi * tau * Phi(V^0)``,
      where ``s_phi = -1`` for ``phi_placement == "lhs"`` and ``+1`` for ``"rhs"``.
      (For ``V^0 = 0``, the ``V^0`` history terms vanish identically.)
    - ``"implicit_newton_full_weight"``: Labelled diagnostic sharing the full-weight
      matrix ``A_1`` and returning the known RHS ``B_1`` excluding ``Phi(V^1)``,
      so the caller's Newton solver solves ``A_1 V^1 +/- tau Phi(V^1) = B_1``.
    - ``"printed_half_weight_cn_midpoint"`` / ``"printed_half_weight_cn_avg"``:
      Reflects the paper's printed p. 8 half-weight Crank-Nicolson scheme
      (*does not reproduce Table 3*), using ``f^{1/2} = f_half`` (midpoint) or
      ``0.5 * (f0 + f1)`` (endpoint average) and approximating ``V^{1/2}`` at
      ``V^0`` because ``V^{1/2}`` is undefined in ``paper.pdf``.
    """
    tau_val, a, b = _validate_step_params(tau, alpha, beta)
    if phi_placement not in ("lhs", "rhs"):
        raise ValueError(f"phi_placement must be 'lhs' or 'rhs'; got {phi_placement!r}")

    v0_arr = np.asarray(v0, dtype=np.float64)
    f0_arr = np.asarray(f0, dtype=np.float64)
    f_half_arr = np.asarray(f_half, dtype=np.float64)
    f1_arr = np.asarray(f1, dtype=np.float64)
    phi_v0_arr = np.asarray(phi_v0, dtype=np.float64)

    if v0_arr.ndim != 1:
        raise ValueError(f"v0 must be a 1D vector; got shape {v0_arr.shape}")
    n_dof = v0_arr.shape[0]
    for name, arr in (
        ("f0", f0_arr),
        ("f_half", f_half_arr),
        ("f1", f1_arr),
        ("phi_v0", phi_v0_arr),
    ):
        if arr.shape != (n_dof,):
            raise ValueError(f"{name} must have shape ({n_dof},); got {arr.shape}")

    if laplacian.shape != (n_dof, n_dof):
        raise ValueError(
            f"laplacian must have shape ({n_dof}, {n_dof}); got {laplacian.shape}"
        )

    lap_v0 = np.asarray(laplacian @ v0_arr, dtype=np.float64)
    phi_sign = -1.0 if phi_placement == "lhs" else 1.0

    if scheme in ("linear_full_weight", "implicit_newton_full_weight"):
        diag_coeff = 1.0 + (tau_val ** b) * float(w0_beta)
        lap_coeff = (tau_val ** a) * float(w0_alpha)
        lhs_mat = _build_scaled_identity_minus_laplacian(
            n_dof, diag_coeff, lap_coeff, laplacian
        )
        rhs = (
            v0_arr
            + (tau_val ** a) * float(w1_alpha) * lap_v0
            - (tau_val ** b) * float(w1_beta) * v0_arr
            + tau_val * f1_arr
        )
        if scheme == "linear_full_weight":
            rhs = rhs + phi_sign * tau_val * phi_v0_arr
        return lhs_mat, np.asarray(rhs, dtype=np.float64)

    if scheme in ("printed_half_weight_cn_midpoint", "printed_half_weight_cn_avg"):
        diag_coeff = 1.0 + 0.5 * (tau_val ** b) * float(w0_beta)
        lap_coeff = 0.5 * (tau_val ** a) * float(w0_alpha)
        lhs_mat = _build_scaled_identity_minus_laplacian(
            n_dof, diag_coeff, lap_coeff, laplacian
        )
        f_eff = (
            f_half_arr
            if scheme == "printed_half_weight_cn_midpoint"
            else 0.5 * (f0_arr + f1_arr)
        )
        # Paper's p. 8 formula leaves V^{1/2} undefined; approximated at V^0.
        rhs = (
            v0_arr
            + 0.5 * (tau_val ** a) * float(w1_alpha) * lap_v0
            - 0.5 * (tau_val ** b) * float(w1_beta) * v0_arr
            + tau_val * f_eff
            + phi_sign * tau_val * phi_v0_arr
        )
        return lhs_mat, np.asarray(rhs, dtype=np.float64)

    raise ValueError(f"Unknown Step1Scheme {scheme!r}")


__all__ = [
    "bdf2_history_rhs",
    "build_bdf2_lhs_matrix",
    "build_step1_system",
]
