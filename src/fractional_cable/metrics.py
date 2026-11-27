"""Module 10: Discrete error norms and convergence order calculations.

Implements candidate discrete error norms (plain RMS over all DOFs, LGL-weighted
integral L2, domain-measure-normalized L2, and L-infinity) alongside empirical
convergence order computation.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from .types import ErrorMetrics, FloatArray, SpatialOperator


def compute_error_metrics(
    v_exact: FloatArray,
    v_num: FloatArray,
    spatial: SpatialOperator,
) -> ErrorMetrics:
    """Compute discrete error metrics between exact and numerical solutions.

    Parameters
    ----------
    v_exact:
        Exact solution vector of shape ``(n_dof,)``.
    v_num:
        Numerical solution vector of shape ``(n_dof,)``.
    spatial:
        Spatial operator providing ``n_dof``, quadrature weights ``lgl_weights_nd``,
        and optional ``jacobian_det``.
    """
    n_dof = spatial.coords.shape[0]
    exact_arr = np.asarray(v_exact, dtype=np.float64)
    num_arr = np.asarray(v_num, dtype=np.float64)

    if exact_arr.ndim != 1 or exact_arr.shape != (n_dof,):
        raise ValueError(
            f"v_exact must be a 1D array of shape ({n_dof},); got {exact_arr.shape}"
        )
    if num_arr.ndim != 1 or num_arr.shape != (n_dof,):
        raise ValueError(
            f"v_num must be a 1D array of shape ({n_dof},); got {num_arr.shape}"
        )

    diff = exact_arr - num_arr
    rms = float(np.sqrt(np.mean(diff * diff)))
    linf = float(np.max(np.abs(diff)))

    if spatial.jacobian_det is None:
        return ErrorMetrics(
            rms=rms,
            l2_lgl=None,
            l2_area_normalized=None,
            linf=linf,
            domain_measure=None,
        )

    w_nd = np.asarray(spatial.lgl_weights_nd, dtype=np.float64)
    j_det = np.asarray(spatial.jacobian_det, dtype=np.float64)
    if w_nd.shape != (n_dof,) or j_det.shape != (n_dof,):
        raise ValueError(
            "spatial.lgl_weights_nd and spatial.jacobian_det must have shape "
            f"({n_dof},); got {w_nd.shape} and {j_det.shape}"
        )

    phys_weights = w_nd * np.abs(j_det)
    domain_measure = float(np.sum(phys_weights))
    if not (np.isfinite(domain_measure) and domain_measure > 0.0):
        raise ValueError(
            f"domain_measure must be finite and positive; got {domain_measure!r}"
        )

    l2_lgl = float(np.sqrt(np.sum(phys_weights * (diff * diff))))
    l2_area_normalized = float(l2_lgl / np.sqrt(domain_measure))

    return ErrorMetrics(
        rms=rms,
        l2_lgl=l2_lgl,
        l2_area_normalized=l2_area_normalized,
        linf=linf,
        domain_measure=domain_measure,
    )


def compute_convergence_orders(
    errors: Sequence[float],
    resolutions: Sequence[int],
) -> list[float | None]:
    """Compute empirical convergence orders ``log(e_{i-1}/e_i) / log(M_i/M_{i-1})``.

    Returns a list of length ``len(errors)`` whose first entry is ``None``.
    """
    if len(errors) != len(resolutions):
        raise ValueError(
            f"errors and resolutions must have the same length; got {len(errors)} vs {len(resolutions)}"
        )
    if len(errors) == 0:
        return []

    parsed_res: list[int] = []
    for idx, res in enumerate(resolutions):
        if isinstance(res, bool) or not isinstance(res, (int, np.integer)):
            raise TypeError(
                f"resolutions[{idx}] must be an integer; got {type(res).__name__}"
            )
        res_int = int(res)
        if res_int <= 0:
            raise ValueError(f"resolutions[{idx}] must be > 0; got {res!r}")
        parsed_res.append(res_int)

    parsed_errs: list[float] = []
    for idx, err in enumerate(errors):
        err_val = float(err)
        if not (np.isfinite(err_val) and err_val > 0.0):
            raise ValueError(
                f"errors[{idx}] must be finite and > 0 for log convergence order; got {err!r}"
            )
        parsed_errs.append(err_val)

    orders: list[float | None] = [None]
    for idx in range(1, len(parsed_errs)):
        m_prev = parsed_res[idx - 1]
        m_curr = parsed_res[idx]
        if m_curr == m_prev:
            raise ValueError(
                f"Consecutive resolutions at indices {idx - 1} and {idx} must be distinct; got {m_prev}"
            )
        order = np.log(parsed_errs[idx - 1] / parsed_errs[idx]) / np.log(
            float(m_curr) / float(m_prev)
        )
        orders.append(float(order))

    return orders


__all__ = [
    "compute_convergence_orders",
    "compute_error_metrics",
]
