"""Module 4: Legendre-Gauss-Lobatto (LGL) quadrature and differentiation matrix.

Implements Definition 2.1 of ``paper.pdf`` from first principles using the
three-term Legendre recurrence and Newton-Raphson polishing:

- Nodes ``x_0 = +1.0 > x_1 > ... > x_M = -1.0`` (strictly descending order,
  length ``M + 1``), where interior nodes are the roots of ``L_M'(x) = 0``.
- Quadrature weights ``w_i = 2 / (M * (M + 1) * [L_M(x_i)]^2)``.
- First-order spectral differentiation matrix ``D`` on ``[-1, 1]`` with
  ``D[0, 0] = +M*(M+1)/4``, ``D[M, M] = -M*(M+1)/4``, ``D[i, i] = 0`` for
  ``0 < i < M``, and ``D[i, j] = L_M(x_i) / (L_M(x_j) * (x_i - x_j))`` for
  ``i != j``.
"""

from __future__ import annotations

import numpy as np

from .types import FloatArray


def _legendre_val_and_deriv(degree: int, x: FloatArray) -> tuple[FloatArray, FloatArray]:
    """Evaluate Legendre polynomial ``L_M(x)`` and derivative ``L_M'(x)``."""
    x_arr = np.asarray(x, dtype=np.float64)
    if degree == 0:
        return np.ones_like(x_arr, dtype=np.float64), np.zeros_like(x_arr, dtype=np.float64)
    if degree == 1:
        return x_arr.copy(), np.ones_like(x_arr, dtype=np.float64)

    l_prev = np.ones_like(x_arr, dtype=np.float64)
    l_curr = x_arr.copy()
    dl_prev = np.zeros_like(x_arr, dtype=np.float64)
    dl_curr = np.ones_like(x_arr, dtype=np.float64)

    for k in range(1, degree):
        l_next = ((2 * k + 1) * x_arr * l_curr - k * l_prev) / float(k + 1)
        dl_next = (2 * k + 1) * l_curr + dl_prev
        l_prev, l_curr = l_curr, l_next
        dl_prev, dl_curr = dl_curr, dl_next

    return l_curr, dl_curr


def lgl_nodes_weights(degree: int) -> tuple[FloatArray, FloatArray]:
    """Compute descending LGL nodes and quadrature weights on ``[-1, 1]``.

    Parameters
    ----------
    degree:
        Polynomial degree ``M >= 1``. Returns ``M + 1`` nodes and weights.

    Returns
    -------
    nodes, weights:
        1D ``float64`` arrays of shape ``(degree + 1,)`` with
        ``nodes[0] = +1.0 > nodes[1] > ... > nodes[degree] = -1.0`` and
        positive quadrature weights summing to ``2.0``.
    """
    if isinstance(degree, bool) or not isinstance(degree, (int, np.integer)):
        raise TypeError(f"degree must be an integer >= 1; got {type(degree).__name__}")
    m = int(degree)
    if m < 1:
        raise ValueError(f"degree must be >= 1; got {degree!r}")

    nodes = np.empty(m + 1, dtype=np.float64)
    nodes[0] = 1.0
    nodes[m] = -1.0

    if m == 1:
        weights = np.array([1.0, 1.0], dtype=np.float64)
        return nodes, weights

    if m == 2:
        nodes[1] = 0.0
        weights = np.array([1.0 / 3.0, 4.0 / 3.0, 1.0 / 3.0], dtype=np.float64)
        return nodes, weights

    if m % 2 == 0:
        nodes[m // 2] = 0.0

    n_half = (m - 1) // 2
    if n_half > 0:
        j_idx = np.arange(1, n_half + 1, dtype=np.float64)
        x_half = np.cos(np.pi * j_idx / float(m))
        m_factor = float(m * (m + 1))

        for _ in range(50):
            l_val, dl_val = _legendre_val_and_deriv(m, x_half)
            # Legendre ODE: (1 - x^2) L_M''(x) = 2x L_M'(x) - M(M+1) L_M(x)
            ddl_val = (2.0 * x_half * dl_val - m_factor * l_val) / (1.0 - x_half * x_half)
            delta = dl_val / ddl_val
            x_new = x_half - delta
            # Guard against out-of-interval steps if any occur at extreme degree
            out_of_bounds = (x_new <= 0.0) | (x_new >= 1.0)
            if np.any(out_of_bounds):
                x_new = np.where(out_of_bounds, 0.5 * (x_half + np.clip(x_new, 1e-15, 1.0 - 1e-15)), x_new)
            x_half = x_new
            if np.max(np.abs(delta)) <= 1e-15:
                break

        # One final polishing step at machine precision
        l_val, dl_val = _legendre_val_and_deriv(m, x_half)
        ddl_val = (2.0 * x_half * dl_val - m_factor * l_val) / (1.0 - x_half * x_half)
        x_half = x_half - dl_val / ddl_val

        nodes[1 : n_half + 1] = x_half
        nodes[m - n_half : m] = -x_half[::-1]

    l_all, _ = _legendre_val_and_deriv(m, nodes)
    weights = 2.0 / (float(m * (m + 1)) * (l_all * l_all))
    # Enforce exact endpoint weights and symmetry
    w_end = 2.0 / float(m * (m + 1))
    weights[0] = w_end
    weights[m] = w_end
    if n_half > 0:
        w_sym = 0.5 * (weights[1 : n_half + 1] + weights[m - n_half : m][::-1])
        weights[1 : n_half + 1] = w_sym
        weights[m - n_half : m] = w_sym[::-1]

    return nodes, weights


def legendre_diff_matrix(nodes: FloatArray) -> FloatArray:
    """Build the first-order Legendre differentiation matrix ``D`` on ``[-1, 1]``.

    Implements Definition 2.1 of ``paper.pdf`` for strictly descending nodes
    ``nodes[0] = +1.0 > ... > nodes[M] = -1.0`` of length ``M + 1 >= 2``.
    """
    nodes_arr = np.asarray(nodes, dtype=np.float64)
    if nodes_arr.ndim != 1:
        raise ValueError(f"nodes must be a 1D array; got shape {nodes_arr.shape}")
    n_nodes = nodes_arr.shape[0]
    if n_nodes < 2:
        raise ValueError(f"nodes must have length >= 2; got {n_nodes}")
    if not np.all(np.isfinite(nodes_arr)):
        raise ValueError("nodes must contain only finite values")
    if not np.all(np.diff(nodes_arr) < 0.0):
        raise ValueError("nodes must be strictly descending: x_0 > x_1 > ... > x_M")
    if not (
        np.isclose(nodes_arr[0], 1.0, atol=1e-12, rtol=0.0)
        and np.isclose(nodes_arr[-1], -1.0, atol=1e-12, rtol=0.0)
    ):
        raise ValueError(
            f"nodes must have endpoints +1.0 and -1.0; got ({nodes_arr[0]}, {nodes_arr[-1]})"
        )

    m = n_nodes - 1
    l_vals, _ = _legendre_val_and_deriv(m, nodes_arr)

    diff = nodes_arr[:, None] - nodes_arr[None, :]
    np.fill_diagonal(diff, 1.0)
    d_mat = (l_vals[:, None] / l_vals[None, :]) / diff

    corner = 0.25 * float(m * (m + 1))
    np.fill_diagonal(d_mat, 0.0)
    d_mat[0, 0] = corner
    d_mat[m, m] = -corner
    return np.asarray(d_mat, dtype=np.float64)


__all__ = [
    "legendre_diff_matrix",
    "lgl_nodes_weights",
]
