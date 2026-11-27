"""Module 3: Grunwald-Letnikov and second-order WSGD weights and history convolution.

Implements Lemma 2, Eq. (2.2) of ``paper.pdf`` (shifts ``(p, q) = (0, -1)``):

.. math::
    g_0^{(\\gamma)} = 1, \\qquad
    g_k^{(\\gamma)} = \\frac{k - 1 - \\gamma}{k} g_{k-1}^{(\\gamma)} \\quad (k \\ge 1),

.. math::
    \\theta_1 = 1 + \\frac{\\gamma}{2}, \\quad \\theta_2 = \\frac{\\gamma}{2}, \\quad
    w_0^{(\\gamma)} = \\theta_1 g_0^{(\\gamma)}, \\quad
    w_k^{(\\gamma)} = \\theta_1 g_k^{(\\gamma)} - \\theta_2 g_{k-1}^{(\\gamma)} \\quad (k \\ge 1),

and the history convolution ``sum_{k=1}^{n} w_k^{(gamma)} U^{n-k}`` with strict
bounds validation and exact indexing.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from .types import FloatArray


def _validate_gamma_and_n_max(gamma: float, n_max: int) -> tuple[float, int]:
    if isinstance(n_max, bool) or not isinstance(n_max, (int, np.integer)):
        raise TypeError(f"n_max must be an integer; got {type(n_max).__name__}")
    n_int = int(n_max)
    if n_int < 0:
        raise ValueError(f"n_max must be >= 0; got {n_max!r}")

    g_val = float(gamma)
    if not (np.isfinite(g_val) and g_val >= 0.0):
        raise ValueError(f"gamma must be finite and >= 0.0; got {gamma!r}")
    return g_val, n_int


def gl_coefficients(gamma: float, n_max: int) -> FloatArray:
    """Compute Grunwald-Letnikov coefficients ``g_k^{(gamma)}`` for ``k = 0..n_max``."""
    g_val, n_int = _validate_gamma_and_n_max(gamma, n_max)
    g = np.empty(n_int + 1, dtype=np.float64)
    g[0] = 1.0
    for k in range(1, n_int + 1):
        g[k] = ((k - 1.0 - g_val) / float(k)) * g[k - 1]
    return g


def wsgd_weights(gamma: float, n_max: int) -> FloatArray:
    """Compute 2nd-order WSGD weights ``w_k^{(gamma)}`` (shifts (0, -1)) for ``k = 0..n_max``."""
    g_val, n_int = _validate_gamma_and_n_max(gamma, n_max)
    g = gl_coefficients(g_val, n_int)
    theta1 = 1.0 + 0.5 * g_val
    theta2 = 0.5 * g_val

    w = np.empty(n_int + 1, dtype=np.float64)
    w[0] = theta1 * g[0]
    if n_int >= 1:
        w[1:] = theta1 * g[1:] - theta2 * g[:-1]
    return w


def wsgd_history_convolution(
    weights: FloatArray,
    states: Sequence[FloatArray],
    step_n: int,
) -> FloatArray:
    """Compute the WSGD history sum ``sum_{k=1}^{step_n} w_k * states[step_n - k]``.

    Strict bounds validation ensures ``step_n >= 1``, ``len(weights) > step_n``,
    ``len(states) >= step_n``, and consistent state array shapes. Notice that:
    - ``k = 1`` pairs with ``states[step_n - 1]`` (``U^{n-1}``),
    - ``k = step_n`` pairs with ``states[0]`` (``U^0``).
    """
    if isinstance(step_n, bool) or not isinstance(step_n, (int, np.integer)):
        raise TypeError(f"step_n must be an integer; got {type(step_n).__name__}")
    n_int = int(step_n)
    if n_int < 1:
        raise ValueError(f"step_n must be >= 1; got {step_n!r}")

    w_arr = np.asarray(weights, dtype=np.float64)
    if w_arr.ndim != 1:
        raise ValueError(f"weights must be a 1D array; got shape {w_arr.shape}")
    if w_arr.shape[0] <= n_int:
        raise ValueError(
            f"weights length ({w_arr.shape[0]}) must be > step_n ({n_int})"
        )
    if len(states) < n_int:
        raise ValueError(
            f"states length ({len(states)}) must be >= step_n ({n_int})"
        )

    first_state = np.asarray(states[0], dtype=np.float64)
    ref_shape = first_state.shape
    history_slice = [first_state]
    for idx in range(1, n_int):
        arr = np.asarray(states[idx], dtype=np.float64)
        if arr.shape != ref_shape:
            raise ValueError(
                f"states[{idx}] shape {arr.shape} does not match states[0] shape {ref_shape}"
            )
        history_slice.append(arr)

    stacked = np.stack(history_slice, axis=0)
    # Reverse axis 0 so index (k - 1) corresponds to states[step_n - k].
    result = np.tensordot(w_arr[1 : n_int + 1], stacked[::-1], axes=(0, 0))
    return np.asarray(result, dtype=np.float64)


__all__ = [
    "gl_coefficients",
    "wsgd_history_convolution",
    "wsgd_weights",
]
