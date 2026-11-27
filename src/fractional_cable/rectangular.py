"""Module 5: Rectangular 2D and 3D tensor-product spectral spatial operators.

Constructs ``SpatialOperator`` instances on rectangular boxes
``[a_0, b_0] x [a_1, b_1]`` (2D) or ``[a_0, b_0] x [a_1, b_1] x [a_2, b_2]`` (3D)
following the locked C-order (``indexing="ij"``, ``.ravel(order="C")``) layout
and correcting the physical scaling ``D_k = (2 / (b_k - a_k)) * D`` omitted from
Section 4 (p. 8) of ``paper.pdf``.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal, cast

import numpy as np
import scipy.sparse as sp

from .lgl import legendre_diff_matrix, lgl_nodes_weights
from .types import BoolArray, FloatArray, MatrixLike, SpatialOperator


def _validate_rectangular_inputs(
    bounds: Sequence[tuple[float, float]],
    degree: int,
    n_nodes_per_axis: int | None,
) -> tuple[tuple[tuple[float, float], ...], int, int]:
    if len(bounds) not in (2, 3):
        raise ValueError(f"bounds must specify 2D or 3D axes; got len={len(bounds)}")

    parsed_bounds: list[tuple[float, float]] = []
    for axis_idx, pair in enumerate(bounds):
        if len(pair) != 2:
            raise ValueError(f"bounds[{axis_idx}] must be a (a, b) pair; got {pair!r}")
        a_val = float(pair[0])
        b_val = float(pair[1])
        if not (np.isfinite(a_val) and np.isfinite(b_val)):
            raise ValueError(f"bounds[{axis_idx}] must be finite; got {pair!r}")
        if not b_val > a_val:
            raise ValueError(f"bounds[{axis_idx}] must satisfy b > a; got {pair!r}")
        parsed_bounds.append((a_val, b_val))

    if isinstance(degree, bool) or not isinstance(degree, (int, np.integer)):
        raise TypeError(f"degree must be an integer >= 1; got {type(degree).__name__}")
    deg_int = int(degree)
    if deg_int < 1:
        raise ValueError(f"degree must be >= 1; got {degree!r}")

    if n_nodes_per_axis is None:
        n_nodes = deg_int + 1
    else:
        if isinstance(n_nodes_per_axis, bool) or not isinstance(
            n_nodes_per_axis, (int, np.integer)
        ):
            raise TypeError(
                f"n_nodes_per_axis must be an integer >= 2; got {type(n_nodes_per_axis).__name__}"
            )
        n_nodes = int(n_nodes_per_axis)
        if n_nodes < 2:
            raise ValueError(f"n_nodes_per_axis must be >= 2; got {n_nodes_per_axis!r}")

    return tuple(parsed_bounds), deg_int, n_nodes


def build_rectangular_operator(
    bounds: Sequence[tuple[float, float]],
    degree: int,
    n_nodes_per_axis: int | None = None,
    use_sparse: bool = False,
) -> SpatialOperator:
    """Build a 2D or 3D rectangular tensor-product LGL ``SpatialOperator``.

    Parameters
    ----------
    bounds:
        Axis intervals ``[(a_x, b_x), (a_y, b_y)]`` (2D) or
        ``[(a_x, b_x), (a_y, b_y), (a_z, b_z)]`` (3D) with ``b_k > a_k``.
    degree:
        Nominal polynomial degree ``M >= 1`` recorded in ``SpatialOperator.degree``.
    n_nodes_per_axis:
        Number of LGL collocation nodes per axis. Defaults to ``degree + 1``
        (canonical 2D rectangular convention: polynomial degree ``M`` with
        ``M + 1`` nodes). Passing ``n_nodes_per_axis=degree`` constructs LGL
        nodes of degree ``n_nodes_per_axis - 1`` so ``n_nodes_per_axis`` matches
        the node count cleanly for 3D diagnostic probes.
    use_sparse:
        When ``True``, assemble ``grad_mats`` and ``laplacian`` via
        ``scipy.sparse.kron(..., format="csr")``; otherwise use dense ``np.kron``.
    """
    parsed_bounds, deg_int, n_nodes = _validate_rectangular_inputs(
        bounds, degree, n_nodes_per_axis
    )
    dim = cast(Literal[2, 3], len(parsed_bounds))

    # Generate 1D reference LGL nodes/weights of degree (n_nodes - 1)
    xi_1d, w_1d = lgl_nodes_weights(n_nodes - 1)
    d_ref = legendre_diff_matrix(xi_1d)

    axes_1d: list[FloatArray] = []
    d1_axes: list[FloatArray] = []
    d2_axes: list[FloatArray] = []
    jac_scale = 1.0

    for a_k, b_k in parsed_bounds:
        half_len = 0.5 * (b_k - a_k)
        mid = 0.5 * (a_k + b_k)
        # Affine map preserves descending order of xi_1d -> positive dx_k/dxi = half_len
        x_k = mid + half_len * xi_1d
        d1_k = (1.0 / half_len) * d_ref
        d2_k = d1_k @ d1_k
        axes_1d.append(np.asarray(x_k, dtype=np.float64))
        d1_axes.append(np.asarray(d1_k, dtype=np.float64))
        d2_axes.append(np.asarray(d2_k, dtype=np.float64))
        jac_scale *= half_len

    grids = np.meshgrid(*axes_1d, indexing="ij")
    coords = np.asarray(
        np.column_stack([grid.ravel(order="C") for grid in grids]),
        dtype=np.float64,
    )
    n_dof = coords.shape[0]

    b1d = np.zeros(n_nodes, dtype=np.bool_)
    b1d[0] = True
    b1d[-1] = True

    if dim == 2:
        lgl_weights_nd = np.asarray(np.kron(w_1d, w_1d), dtype=np.float64)
        boundary_mask: BoolArray = np.asarray(
            (b1d[:, None] | b1d[None, :]).ravel(order="C"), dtype=np.bool_
        )
    else:
        lgl_weights_nd = np.asarray(
            np.kron(np.kron(w_1d, w_1d), w_1d), dtype=np.float64
        )
        boundary_mask = np.asarray(
            (b1d[:, None, None] | b1d[None, :, None] | b1d[None, None, :]).ravel(
                order="C"
            ),
            dtype=np.bool_,
        )

    jacobian_det = np.full(n_dof, jac_scale, dtype=np.float64)
    block_ids = np.zeros(n_dof, dtype=np.int64)
    block_shapes = (tuple([n_nodes] * dim),)

    if use_sparse:
        ident_sp = sp.eye(n_nodes, dtype=np.float64, format="csr")
        d1_sp = [sp.csr_matrix(mat) for mat in d1_axes]
        d2_sp = [sp.csr_matrix(mat) for mat in d2_axes]
        if dim == 2:
            d_x: MatrixLike = sp.kron(d1_sp[0], ident_sp, format="csr")
            d_y: MatrixLike = sp.kron(ident_sp, d1_sp[1], format="csr")
            grad_mats: tuple[MatrixLike, ...] = (d_x, d_y)
            laplacian: MatrixLike = (
                sp.kron(d2_sp[0], ident_sp, format="csr")
                + sp.kron(ident_sp, d2_sp[1], format="csr")
            ).tocsr()
        else:
            d_x = sp.kron(sp.kron(d1_sp[0], ident_sp, format="csr"), ident_sp, format="csr")
            d_y = sp.kron(sp.kron(ident_sp, d1_sp[1], format="csr"), ident_sp, format="csr")
            d_z: MatrixLike = sp.kron(
                sp.kron(ident_sp, ident_sp, format="csr"), d1_sp[2], format="csr"
            )
            grad_mats = (d_x, d_y, d_z)
            laplacian = (
                sp.kron(sp.kron(d2_sp[0], ident_sp, format="csr"), ident_sp, format="csr")
                + sp.kron(sp.kron(ident_sp, d2_sp[1], format="csr"), ident_sp, format="csr")
                + sp.kron(sp.kron(ident_sp, ident_sp, format="csr"), d2_sp[2], format="csr")
            ).tocsr()
    else:
        ident_np = np.eye(n_nodes, dtype=np.float64)
        if dim == 2:
            d_x = np.asarray(np.kron(d1_axes[0], ident_np), dtype=np.float64)
            d_y = np.asarray(np.kron(ident_np, d1_axes[1]), dtype=np.float64)
            grad_mats = (d_x, d_y)
            laplacian = np.asarray(
                np.kron(d2_axes[0], ident_np) + np.kron(ident_np, d2_axes[1]),
                dtype=np.float64,
            )
        else:
            d_x = np.asarray(
                np.kron(np.kron(d1_axes[0], ident_np), ident_np), dtype=np.float64
            )
            d_y = np.asarray(
                np.kron(np.kron(ident_np, d1_axes[1]), ident_np), dtype=np.float64
            )
            d_z = np.asarray(
                np.kron(np.kron(ident_np, ident_np), d1_axes[2]), dtype=np.float64
            )
            grad_mats = (d_x, d_y, d_z)
            laplacian = np.asarray(
                np.kron(np.kron(d2_axes[0], ident_np), ident_np)
                + np.kron(np.kron(ident_np, d2_axes[1]), ident_np)
                + np.kron(np.kron(ident_np, ident_np), d2_axes[2]),
                dtype=np.float64,
            )

    bounds_str = " x ".join(f"[{a_k:g}, {b_k:g}]" for a_k, b_k in parsed_bounds)
    node_mode = (
        "canonical M+1 nodes"
        if n_nodes == deg_int + 1
        else f"diagnostic n_nodes_per_axis={n_nodes} (LGL degree {n_nodes - 1})"
    )
    provenance_note = (
        f"Exact rectangular tensor-product LGL operator on {bounds_str}; "
        f"nominal degree={deg_int}, {node_mode}; C-order ij flattening; "
        f"physical scaling 2/(b_k - a_k) applied per DEV-03."
    )

    return SpatialOperator(
        name=f"rect_{dim}d_M{deg_int}_n{n_nodes}",
        dim=dim,
        degree=deg_int,
        n_nodes_per_axis=n_nodes,
        coords=coords,
        laplacian=laplacian,
        grad_mats=grad_mats,
        boundary_mask=boundary_mask,
        lgl_weights_nd=lgl_weights_nd,
        jacobian_det=jacobian_det,
        block_ids=block_ids,
        block_shapes=block_shapes,
        interface=None,
        geometry_status="exact_paper",
        is_reconstructed=False,
        provenance_note=provenance_note,
    )


__all__ = [
    "build_rectangular_operator",
]
