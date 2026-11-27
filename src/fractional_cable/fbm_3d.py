"""Module 7: Three-dimensional 20-node serendipity Finite Block Method (FBM).

Implements the 3D isoparametric 20-node quadratic serendipity hexahedral
coordinate mapping, Jacobian determinant, explicit 2x2-minor cofactors,
physical differentiation matrices (Eq. 3.5 of ``paper.pdf``), discrete
Laplacian ``Delta^(2) = D_x^2 + D_y^2 + D_z^2``, multi-block assembly with
automatic interface detection and outward face normals, and explicitly tagged
reconstructed 3D domain presets for ``Omega_5`` and ``Omega_6``.

Governance & Provenance (Requirement R4)
----------------------------------------
``paper.pdf`` does NOT specify block counts, block decompositions, seed-point
coordinates, or algebraic interface-coupling equations for ``Omega_5`` or
``Omega_6``. Moreover, ``Omega_5`` exhibits an unresolved contradiction between
Section 3.4 / Fig. 4 (solid quarter-cylinder ``0 <= x^2 + y^2 <= 1``) and
Fig. 15 (visualized hollow quarter-annular cylinder ``1 <= x^2 + y^2 <= 2``).
All 3D domain presets here are therefore tagged
``geometry_status="reconstructed_blocked"`` and ``is_reconstructed=True`` and
must never be presented as the authors' published configurations.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any, Literal

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.spatial import cKDTree

from .lgl import legendre_diff_matrix, lgl_nodes_weights
from .types import (
    BoolArray,
    CouplingMode,
    FloatArray,
    IntArray,
    InterfacePair,
    InterfaceSpec,
    MatrixLike,
    SpatialOperator,
)

# Reference 20-node quadratic serendipity hexahedron in [-1, 1]^3
# Numbering matches paper.pdf Fig. 1 (p. 5):
#   1..4  (idx 0..3):   bottom corners (zeta = -1)
#   5..8  (idx 4..7):   top corners    (zeta = +1)
#   9..12 (idx 8..11):  bottom mid-edges (zeta = -1)
#  13..16 (idx 12..15): vertical mid-edges (zeta = 0)
#  17..20 (idx 16..19): top mid-edges    (zeta = +1)
REFERENCE_SEEDS_3D: FloatArray = np.array(
    [
        [-1.0, -1.0, -1.0],  # 1
        [1.0, -1.0, -1.0],   # 2
        [1.0, 1.0, -1.0],    # 3
        [-1.0, 1.0, -1.0],   # 4
        [-1.0, -1.0, 1.0],   # 5
        [1.0, -1.0, 1.0],    # 6
        [1.0, 1.0, 1.0],     # 7
        [-1.0, 1.0, 1.0],    # 8
        [0.0, -1.0, -1.0],   # 9
        [1.0, 0.0, -1.0],    # 10
        [0.0, 1.0, -1.0],    # 11
        [-1.0, 0.0, -1.0],   # 12
        [-1.0, -1.0, 0.0],   # 13
        [1.0, -1.0, 0.0],    # 14
        [1.0, 1.0, 0.0],     # 15
        [-1.0, 1.0, 0.0],    # 16
        [0.0, -1.0, 1.0],    # 17
        [1.0, 0.0, 1.0],     # 18
        [0.0, 1.0, 1.0],     # 19
        [-1.0, 0.0, 1.0],    # 20
    ],
    dtype=np.float64,
)

_CORNER_INDICES = (0, 1, 2, 3, 4, 5, 6, 7)
_XI_MID_INDICES = (8, 10, 16, 18)    # paper 9, 11, 17, 19
_ETA_MID_INDICES = (9, 11, 17, 19)   # paper 10, 12, 18, 20
_ZETA_MID_INDICES = (12, 13, 14, 15) # paper 13, 14, 15, 16


def shape_functions_3d(
    xi: FloatArray,
    eta: FloatArray,
    zeta: FloatArray,
) -> tuple[FloatArray, FloatArray, FloatArray, FloatArray]:
    """Evaluate 20-node quadratic serendipity hexahedral shape functions and derivatives.

    Parameters
    ----------
    xi, eta, zeta:
        Reference coordinates in ``[-1, 1]`` with identical shapes. Flattened
        in C-order to length ``N``.

    Returns
    -------
    psi, dpsi_dxi, dpsi_deta, dpsi_dzeta:
        Float64 arrays of shape ``(N, 20)``.
    """
    xi_arr = np.asarray(xi, dtype=np.float64)
    eta_arr = np.asarray(eta, dtype=np.float64)
    zeta_arr = np.asarray(zeta, dtype=np.float64)

    if xi_arr.shape != eta_arr.shape or xi_arr.shape != zeta_arr.shape:
        raise ValueError(
            "xi, eta, zeta must have identical shapes; got "
            f"{xi_arr.shape}, {eta_arr.shape}, {zeta_arr.shape}"
        )
    if not (
        np.all(np.isfinite(xi_arr))
        and np.all(np.isfinite(eta_arr))
        and np.all(np.isfinite(zeta_arr))
    ):
        raise ValueError("xi, eta, zeta must contain only finite values")

    xi_1d = xi_arr.ravel(order="C")
    eta_1d = eta_arr.ravel(order="C")
    zeta_1d = zeta_arr.ravel(order="C")
    n_pts = xi_1d.size

    psi = np.empty((n_pts, 20), dtype=np.float64)
    dpsi_dxi = np.empty((n_pts, 20), dtype=np.float64)
    dpsi_deta = np.empty((n_pts, 20), dtype=np.float64)
    dpsi_dzeta = np.empty((n_pts, 20), dtype=np.float64)

    one_minus_xi2 = 1.0 - xi_1d * xi_1d
    one_minus_eta2 = 1.0 - eta_1d * eta_1d
    one_minus_zeta2 = 1.0 - zeta_1d * zeta_1d

    # Corners: i = 0..7 (paper 1..8)
    for i in _CORNER_INDICES:
        xi_i, eta_i, zeta_i = REFERENCE_SEEDS_3D[i]
        a = 1.0 + xi_i * xi_1d
        b = 1.0 + eta_i * eta_1d
        c = 1.0 + zeta_i * zeta_1d
        s = xi_i * xi_1d + eta_i * eta_1d + zeta_i * zeta_1d - 2.0
        psi[:, i] = 0.125 * a * b * c * s
        dpsi_dxi[:, i] = 0.125 * xi_i * b * c * (s + a)
        dpsi_deta[:, i] = 0.125 * eta_i * a * c * (s + b)
        dpsi_dzeta[:, i] = 0.125 * zeta_i * a * b * (s + c)

    # Mid-edges along xi: paper 9, 11, 17, 19
    for i in _XI_MID_INDICES:
        _, eta_i, zeta_i = REFERENCE_SEEDS_3D[i]
        b = 1.0 + eta_i * eta_1d
        c = 1.0 + zeta_i * zeta_1d
        psi[:, i] = 0.25 * one_minus_xi2 * b * c
        dpsi_dxi[:, i] = -0.5 * xi_1d * b * c
        dpsi_deta[:, i] = 0.25 * eta_i * one_minus_xi2 * c
        dpsi_dzeta[:, i] = 0.25 * zeta_i * one_minus_xi2 * b

    # Mid-edges along eta: paper 10, 12, 18, 20
    for i in _ETA_MID_INDICES:
        xi_i, _, zeta_i = REFERENCE_SEEDS_3D[i]
        a = 1.0 + xi_i * xi_1d
        c = 1.0 + zeta_i * zeta_1d
        psi[:, i] = 0.25 * one_minus_eta2 * c * a
        dpsi_dxi[:, i] = 0.25 * xi_i * one_minus_eta2 * c
        dpsi_deta[:, i] = -0.5 * eta_1d * c * a
        dpsi_dzeta[:, i] = 0.25 * zeta_i * one_minus_eta2 * a

    # Mid-edges along zeta: paper 13, 14, 15, 16
    for i in _ZETA_MID_INDICES:
        xi_i, eta_i, _ = REFERENCE_SEEDS_3D[i]
        a = 1.0 + xi_i * xi_1d
        b = 1.0 + eta_i * eta_1d
        psi[:, i] = 0.25 * one_minus_zeta2 * a * b
        dpsi_dxi[:, i] = 0.25 * xi_i * one_minus_zeta2 * b
        dpsi_deta[:, i] = 0.25 * eta_i * one_minus_zeta2 * a
        dpsi_dzeta[:, i] = -0.5 * zeta_1d * a * b

    return psi, dpsi_dxi, dpsi_deta, dpsi_dzeta


def _validate_degree_and_nodes(degree: int, n_nodes: int | None) -> tuple[int, int]:
    if isinstance(degree, bool) or not isinstance(degree, (int, np.integer)):
        raise TypeError(f"degree must be an integer >= 1; got {type(degree).__name__}")
    deg_int = int(degree)
    if deg_int < 1:
        raise ValueError(f"degree must be >= 1; got {degree!r}")

    if n_nodes is None:
        n_nodes_int = deg_int + 1
    else:
        if isinstance(n_nodes, bool) or not isinstance(n_nodes, (int, np.integer)):
            raise TypeError(
                f"n_nodes must be an integer >= 2; got {type(n_nodes).__name__}"
            )
        n_nodes_int = int(n_nodes)
        if n_nodes_int < 2:
            raise ValueError(f"n_nodes must be >= 2; got {n_nodes!r}")

    return deg_int, n_nodes_int


def _validate_seeds_3d(seeds: FloatArray, label: str = "seeds") -> FloatArray:
    seeds_arr = np.asarray(seeds, dtype=np.float64)
    if seeds_arr.shape != (20, 3):
        raise ValueError(f"{label} must have shape (20, 3); got {seeds_arr.shape}")
    if not np.all(np.isfinite(seeds_arr)):
        raise ValueError(f"{label} must contain only finite values")
    return seeds_arr


def _build_single_block_internal(
    seeds: FloatArray,
    deg_int: int,
    n_nodes_int: int,
    name: str,
    is_reconstructed: bool,
    provenance_note: str,
    use_sparse: bool,
) -> tuple[SpatialOperator, FloatArray]:
    """Build a single 3D FBM block and return ``(SpatialOperator, cofactors)``.

    ``cofactors`` has shape ``(n_dof, 3, 3)`` where entry ``[:, i, k]`` is
    ``gamma_{i+1, k+1}``.
    """
    seeds_arr = _validate_seeds_3d(seeds)

    xi_1d, w_1d = lgl_nodes_weights(n_nodes_int - 1)
    d_ref = legendre_diff_matrix(xi_1d)

    xi_grid, eta_grid, zeta_grid = np.meshgrid(xi_1d, xi_1d, xi_1d, indexing="ij")
    xi_flat = xi_grid.ravel(order="C")
    eta_flat = eta_grid.ravel(order="C")
    zeta_flat = zeta_grid.ravel(order="C")
    n_dof = xi_flat.size

    psi, dpsi_dxi, dpsi_deta, dpsi_dzeta = shape_functions_3d(
        xi_flat, eta_flat, zeta_flat
    )

    coords = np.asarray(psi @ seeds_arr, dtype=np.float64)

    dxyz_dxi = dpsi_dxi @ seeds_arr
    dxyz_deta = dpsi_deta @ seeds_arr
    dxyz_dzeta = dpsi_dzeta @ seeds_arr

    dx_dxi, dy_dxi, dz_dxi = dxyz_dxi[:, 0], dxyz_dxi[:, 1], dxyz_dxi[:, 2]
    dx_deta, dy_deta, dz_deta = dxyz_deta[:, 0], dxyz_deta[:, 1], dxyz_deta[:, 2]
    dx_dzeta, dy_dzeta, dz_dzeta = dxyz_dzeta[:, 0], dxyz_dzeta[:, 1], dxyz_dzeta[:, 2]

    # Explicit 2x2 minors matching paper.pdf p. 6: gamma = J * J^{-T}
    g11 = dy_deta * dz_dzeta - dy_dzeta * dz_deta
    g12 = -dy_dxi * dz_dzeta + dy_dzeta * dz_dxi
    g13 = dy_dxi * dz_deta - dy_deta * dz_dxi

    g21 = -dx_deta * dz_dzeta + dx_dzeta * dz_deta
    g22 = dx_dxi * dz_dzeta - dx_dzeta * dz_dxi
    g23 = -dx_dxi * dz_deta + dx_deta * dz_dxi

    g31 = dx_deta * dy_dzeta - dx_dzeta * dy_deta
    g32 = -dx_dxi * dy_dzeta + dx_dzeta * dy_dxi
    g33 = dx_dxi * dy_deta - dx_deta * dy_dxi

    j_det = np.asarray(dx_dxi * g11 + dy_dxi * g21 + dz_dxi * g31, dtype=np.float64)

    if not np.all(np.isfinite(j_det)):
        raise ValueError(f"Non-finite Jacobian determinant encountered in {name!r}")
    min_j = float(np.min(j_det))
    if min_j <= 0.0:
        raise ValueError(
            f"Jacobian determinant must be strictly positive at every collocation node "
            f"in {name!r}; got min(J) = {min_j:.6e}"
        )

    cofactors = np.empty((n_dof, 3, 3), dtype=np.float64)
    cofactors[:, 0, 0] = g11
    cofactors[:, 0, 1] = g12
    cofactors[:, 0, 2] = g13
    cofactors[:, 1, 0] = g21
    cofactors[:, 1, 1] = g22
    cofactors[:, 1, 2] = g23
    cofactors[:, 2, 0] = g31
    cofactors[:, 2, 1] = g32
    cofactors[:, 2, 2] = g33

    inv_j = 1.0 / j_det
    b_scale = cofactors * inv_j[:, None, None]

    if use_sparse:
        ident_sp = sp.eye(n_nodes_int, dtype=np.float64, format="csr")
        d_sp = sp.csr_matrix(d_ref, dtype=np.float64)
        d_xi = sp.kron(sp.kron(d_sp, ident_sp, format="csr"), ident_sp, format="csr")
        d_eta = sp.kron(sp.kron(ident_sp, d_sp, format="csr"), ident_sp, format="csr")
        d_zeta = sp.kron(sp.kron(ident_sp, ident_sp, format="csr"), d_sp, format="csr")

        def _phys_d(row_idx: int) -> sp.csr_matrix:
            b0 = sp.diags(b_scale[:, row_idx, 0], offsets=0, format="csr")
            b1 = sp.diags(b_scale[:, row_idx, 1], offsets=0, format="csr")
            b2 = sp.diags(b_scale[:, row_idx, 2], offsets=0, format="csr")
            return (b0 @ d_xi + b1 @ d_eta + b2 @ d_zeta).tocsr()

        d_x: MatrixLike = _phys_d(0)
        d_y: MatrixLike = _phys_d(1)
        d_z: MatrixLike = _phys_d(2)
        laplacian: MatrixLike = (d_x @ d_x + d_y @ d_y + d_z @ d_z).tocsr()
    else:
        ident_np = np.eye(n_nodes_int, dtype=np.float64)
        d_xi_np = np.kron(np.kron(d_ref, ident_np), ident_np)
        d_eta_np = np.kron(np.kron(ident_np, d_ref), ident_np)
        d_zeta_np = np.kron(np.kron(ident_np, ident_np), d_ref)

        def _phys_d_np(row_idx: int) -> FloatArray:
            return np.asarray(
                b_scale[:, row_idx, 0:1] * d_xi_np
                + b_scale[:, row_idx, 1:2] * d_eta_np
                + b_scale[:, row_idx, 2:3] * d_zeta_np,
                dtype=np.float64,
            )

        d_x = _phys_d_np(0)
        d_y = _phys_d_np(1)
        d_z = _phys_d_np(2)
        laplacian = np.asarray(d_x @ d_x + d_y @ d_y + d_z @ d_z, dtype=np.float64)

    lgl_weights_nd = np.asarray(
        np.kron(np.kron(w_1d, w_1d), w_1d), dtype=np.float64
    )

    b1d = np.zeros(n_nodes_int, dtype=np.bool_)
    b1d[0] = True
    b1d[-1] = True
    boundary_mask: BoolArray = np.asarray(
        (b1d[:, None, None] | b1d[None, :, None] | b1d[None, None, :]).ravel(order="C"),
        dtype=np.bool_,
    )

    block_ids: IntArray = np.zeros(n_dof, dtype=np.int64)
    block_shapes = ((n_nodes_int, n_nodes_int, n_nodes_int),)
    geom_status: Literal["exact_paper", "reconstructed_blocked"] = (
        "reconstructed_blocked" if is_reconstructed else "exact_paper"
    )
    note = provenance_note or (
        f"3D 20-node serendipity FBM single block {name!r}; "
        f"degree={deg_int}, n_nodes_per_axis={n_nodes_int}, "
        f"min(J)={min_j:.4e}, geometry_status={geom_status}."
    )

    op = SpatialOperator(
        name=name,
        dim=3,
        degree=deg_int,
        n_nodes_per_axis=n_nodes_int,
        coords=coords,
        laplacian=laplacian,
        grad_mats=(d_x, d_y, d_z),
        boundary_mask=boundary_mask,
        lgl_weights_nd=lgl_weights_nd,
        jacobian_det=j_det,
        block_ids=block_ids,
        block_shapes=block_shapes,
        interface=None,
        geometry_status=geom_status,
        is_reconstructed=is_reconstructed,
        provenance_note=note,
    )
    return op, cofactors


def build_fbm_3d_single_block(
    seeds: FloatArray,
    degree: int,
    n_nodes: int | None = None,
    name: str = "block3d",
    is_reconstructed: bool = True,
    provenance_note: str = "",
    use_sparse: bool = True,
) -> SpatialOperator:
    """Build a single-block 3D 20-node serendipity FBM ``SpatialOperator``."""
    deg_int, n_nodes_int = _validate_degree_and_nodes(degree, n_nodes)
    op, _ = _build_single_block_internal(
        seeds=seeds,
        deg_int=deg_int,
        n_nodes_int=n_nodes_int,
        name=name,
        is_reconstructed=is_reconstructed,
        provenance_note=provenance_note,
        use_sparse=use_sparse,
    )
    return op


def _block_face_definitions(
    n_nodes: int,
) -> list[tuple[IntArray, int, float]]:
    """Return the 6 reference faces ``(local_indices, ref_axis, normal_sign)``.

    Descending LGL ordering places ``+1`` at index ``0`` and ``-1`` at index ``n_nodes - 1``.
    """
    grid = np.arange(n_nodes**3, dtype=np.int64).reshape((n_nodes, n_nodes, n_nodes), order="C")
    return [
        (grid[0, :, :].ravel(order="C"), 0, 1.0),          # xi = +1
        (grid[-1, :, :].ravel(order="C"), 0, -1.0),        # xi = -1
        (grid[:, 0, :].ravel(order="C"), 1, 1.0),          # eta = +1
        (grid[:, -1, :].ravel(order="C"), 1, -1.0),        # eta = -1
        (grid[:, :, 0].ravel(order="C"), 2, 1.0),          # zeta = +1
        (grid[:, :, -1].ravel(order="C"), 2, -1.0),        # zeta = -1
    ]


def build_fbm_3d_multiblock(
    blocks_seeds: Sequence[FloatArray],
    degree: int,
    n_nodes: int | None = None,
    interface_tol: float = 1e-11,
    coupling_mode: CouplingMode = "c0_value_and_normal_flux",
    name: str = "multiblock3d",
    provenance_note: str = "",
    use_sparse: bool = True,
) -> SpatialOperator:
    """Assemble a multi-block 3D 20-node FBM ``SpatialOperator`` with interface pairing."""
    if len(blocks_seeds) < 1:
        raise ValueError("blocks_seeds must contain at least one block")
    if interface_tol <= 0.0 or not np.isfinite(interface_tol):
        raise ValueError(f"interface_tol must be finite and > 0; got {interface_tol!r}")
    if coupling_mode not in ("c0_value_and_normal_flux", "decoupled_exact_dirichlet"):
        raise ValueError(f"Unknown coupling_mode {coupling_mode!r}")

    deg_int, n_nodes_int = _validate_degree_and_nodes(degree, n_nodes)
    n_blocks = len(blocks_seeds)
    n_per_block = n_nodes_int**3

    block_ops: list[SpatialOperator] = []
    block_cofactors: list[FloatArray] = []
    for b_idx, seeds_b in enumerate(blocks_seeds):
        op_b, cof_b = _build_single_block_internal(
            seeds=seeds_b,
            deg_int=deg_int,
            n_nodes_int=n_nodes_int,
            name=f"{name}_b{b_idx}",
            is_reconstructed=True,
            provenance_note="",
            use_sparse=use_sparse,
        )
        block_ops.append(op_b)
        block_cofactors.append(cof_b)

    coords = np.vstack([op.coords for op in block_ops])
    lgl_weights_nd = np.concatenate([op.lgl_weights_nd for op in block_ops])
    j_vals: list[FloatArray] = []
    for op in block_ops:
        assert op.jacobian_det is not None
        j_vals.append(op.jacobian_det)
    jacobian_det = np.concatenate(j_vals)
    block_ids = np.concatenate(
        [np.full(n_per_block, b_idx, dtype=np.int64) for b_idx in range(n_blocks)]
    )
    block_shapes = tuple(op.block_shapes[0] for op in block_ops)

    if use_sparse:
        grad_mats: tuple[MatrixLike, ...] = tuple(
            sp.block_diag([op.grad_mats[d] for op in block_ops], format="csr")
            for d in range(3)
        )
        laplacian: MatrixLike = sp.block_diag(
            [op.laplacian for op in block_ops], format="csr"
        )
    else:
        grad_mats = tuple(
            np.asarray(
                la.block_diag(*[np.asarray(op.grad_mats[d], dtype=np.float64) for op in block_ops]),
                dtype=np.float64,
            )
            for d in range(3)
        )
        laplacian = np.asarray(
            la.block_diag(*[np.asarray(op.laplacian, dtype=np.float64) for op in block_ops]),
            dtype=np.float64,
        )

    face_defs = _block_face_definitions(n_nodes_int)

    # Pre-build KD-trees for each block's full boundary nodes
    bdry_local_idx_per_block: list[IntArray] = [
        np.flatnonzero(op.boundary_mask).astype(np.int64) for op in block_ops
    ]
    bdry_coords_per_block: list[FloatArray] = [
        block_ops[b].coords[bdry_local_idx_per_block[b]] for b in range(n_blocks)
    ]
    bdry_trees: list[cKDTree] = [
        cKDTree(bdry_coords_per_block[b]) for b in range(n_blocks)
    ]

    # Identify which faces of each block match a face of another block (interior interfaces)
    is_interior_face = np.zeros((n_blocks, 6), dtype=np.bool_)
    face_trees: list[list[cKDTree]] = [
        [cKDTree(block_ops[b].coords[f_idx]) for f_idx, _, _ in face_defs]
        for b in range(n_blocks)
    ]
    for b_a in range(n_blocks):
        for f_a, (idx_a, _, _) in enumerate(face_defs):
            pts_a = block_ops[b_a].coords[idx_a]
            for b_b in range(b_a + 1, n_blocks):
                # Quick bounding-box precheck on boundary points could be skipped; 6 faces is tiny
                for f_b, (idx_b, _, _) in enumerate(face_defs):
                    pts_b = block_ops[b_b].coords[idx_b]
                    dists_ab, _ = face_trees[b_b][f_b].query(pts_a, k=1)
                    if float(np.max(dists_ab)) <= interface_tol:
                        dists_ba, _ = face_trees[b_a][f_a].query(pts_b, k=1)
                        if float(np.max(dists_ba)) <= interface_tol:
                            is_interior_face[b_a, f_a] = True
                            is_interior_face[b_b, f_b] = True

    # Exterior boundary mask: union of faces NOT matched as interior interfaces,
    # propagated across coincident boundary nodes within interface_tol.
    ext_masks: list[BoolArray] = []
    for b_idx in range(n_blocks):
        ext_b = np.zeros(n_per_block, dtype=np.bool_)
        for f_idx, (local_f_nodes, _, _) in enumerate(face_defs):
            if not is_interior_face[b_idx, f_idx]:
                ext_b[local_f_nodes] = True
        ext_masks.append(ext_b)
    boundary_mask: BoolArray = np.concatenate(ext_masks)

    all_bdry_global: list[IntArray] = []
    for b_idx in range(n_blocks):
        offset = b_idx * n_per_block
        all_bdry_global.append(offset + bdry_local_idx_per_block[b_idx])
    global_bdry_idx = np.concatenate(all_bdry_global)
    global_bdry_coords = coords[global_bdry_idx]
    global_bdry_blocks = block_ids[global_bdry_idx]

    ext_bdry_coords = coords[boundary_mask]
    if ext_bdry_coords.shape[0] > 0:
        ext_tree = cKDTree(ext_bdry_coords)
        ext_dists, _ = ext_tree.query(global_bdry_coords, k=1)
        boundary_mask[global_bdry_idx[ext_dists <= interface_tol]] = True

    # Determine block multiplicity for every boundary node to flag junctions (>= 3 blocks)
    global_tree = cKDTree(global_bdry_coords)
    neighbors_list = global_tree.query_ball_point(global_bdry_coords, r=interface_tol)
    is_junction_global = np.zeros(coords.shape[0], dtype=np.bool_)
    for pos, nbrs in enumerate(neighbors_list):
        if len(set(int(global_bdry_blocks[j]) for j in nbrs)) >= 3:
            is_junction_global[global_bdry_idx[pos]] = True

    # Build InterfacePairs between block_a < block_b (face-sharing pairs first)
    face_pairs: list[InterfacePair] = []
    non_face_pairs: list[InterfacePair] = []
    face_node_sets: list[list[set[int]]] = [
        [set(int(v) for v in f_nodes) for f_nodes, _, _ in face_defs]
        for _ in range(n_blocks)
    ]

    for b_a in range(n_blocks):
        pts_a = bdry_coords_per_block[b_a]
        loc_a_all = bdry_local_idx_per_block[b_a]
        off_a = b_a * n_per_block
        cof_a = block_cofactors[b_a]

        for b_b in range(b_a + 1, n_blocks):
            dists, match_pos_b = bdry_trees[b_b].query(pts_a, k=1)
            hit_mask = dists <= interface_tol
            if not np.any(hit_mask):
                continue

            matched_loc_a = loc_a_all[hit_mask]
            matched_loc_b = bdry_local_idx_per_block[b_b][match_pos_b[hit_mask]]

            # Sort deterministically by local node index in block_a
            order = np.argsort(matched_loc_a, kind="mergesort")
            matched_loc_a = matched_loc_a[order]
            matched_loc_b = matched_loc_b[order]

            matched_set_a = set(int(v) for v in matched_loc_a)
            candidate_faces = [
                f_idx
                for f_idx in range(6)
                if matched_set_a.issubset(face_node_sets[b_a][f_idx])
            ]
            # Prefer interior faces containing the matched set when multiple faces share an edge/corner
            interior_candidates = [
                f_idx for f_idx in candidate_faces if is_interior_face[b_a, f_idx]
            ]
            active_faces = interior_candidates if interior_candidates else candidate_faces

            normals = np.empty((matched_loc_a.size, 3), dtype=np.float64)
            if len(active_faces) == 1:
                _, ref_axis, norm_sign = face_defs[active_faces[0]]
                raw_n = norm_sign * cof_a[matched_loc_a, :, ref_axis]
                n_norms = np.linalg.norm(raw_n, axis=1, keepdims=True)
                normals = raw_n / n_norms
            elif len(active_faces) > 1:
                raw_sum = np.zeros((matched_loc_a.size, 3), dtype=np.float64)
                for f_idx in active_faces:
                    _, ref_axis, norm_sign = face_defs[f_idx]
                    n_f = norm_sign * cof_a[matched_loc_a, :, ref_axis]
                    raw_sum += n_f / np.linalg.norm(n_f, axis=1, keepdims=True)
                n_norms = np.linalg.norm(raw_sum, axis=1, keepdims=True)
                normals = raw_sum / n_norms
            else:
                raise RuntimeError(
                    f"Matched interface nodes between blocks {b_a} and {b_b} do not lie "
                    "on a common reference face of block_a."
                )

            node_a = np.asarray(off_a + matched_loc_a, dtype=np.int64)
            node_b = np.asarray(b_b * n_per_block + matched_loc_b, dtype=np.int64)
            is_junc = np.asarray(
                is_junction_global[node_a] | is_junction_global[node_b],
                dtype=np.bool_,
            )

            pair_obj = InterfacePair(
                node_a=node_a,
                node_b=node_b,
                normal=np.asarray(normals, dtype=np.float64),
                is_junction=is_junc,
            )
            if matched_loc_a.size == n_nodes_int * n_nodes_int:
                face_pairs.append(pair_obj)
            else:
                non_face_pairs.append(pair_obj)

    pairs = face_pairs + non_face_pairs
    interface: InterfaceSpec | None = (
        None if n_blocks == 1 else InterfaceSpec(mode=coupling_mode, pairs=tuple(pairs))
    )
    note = provenance_note or (
        f"Reconstructed 3D multi-block FBM operator {name!r}: {n_blocks} blocks, "
        f"degree={deg_int}, n_nodes_per_axis={n_nodes_int}, "
        f"coupling={coupling_mode}, n_interface_pairs={len(pairs)}, "
        f"geometry_status='reconstructed_blocked'."
    )

    return SpatialOperator(
        name=name,
        dim=3,
        degree=deg_int,
        n_nodes_per_axis=n_nodes_int,
        coords=coords,
        laplacian=laplacian,
        grad_mats=grad_mats,
        boundary_mask=boundary_mask,
        lgl_weights_nd=lgl_weights_nd,
        jacobian_det=jacobian_det,
        block_ids=block_ids,
        block_shapes=block_shapes,
        interface=interface,
        geometry_status="reconstructed_blocked",
        is_reconstructed=True,
        provenance_note=note,
    )


def _extrude_2d_quad_seeds(
    seeds_2d: FloatArray,
    z0: float = 0.0,
    z1: float = 1.0,
) -> FloatArray:
    """Extrude an 8-node 2D quadratic block over ``z in [z0, z1]`` into 20-node 3D seeds."""
    z_mid = 0.5 * (z0 + z1)
    seeds_3d = np.empty((20, 3), dtype=np.float64)
    seeds_3d[0:4, :2] = seeds_2d[0:4]
    seeds_3d[0:4, 2] = z0
    seeds_3d[4:8, :2] = seeds_2d[0:4]
    seeds_3d[4:8, 2] = z1
    seeds_3d[8:12, :2] = seeds_2d[4:8]
    seeds_3d[8:12, 2] = z0
    seeds_3d[12:16, :2] = seeds_2d[0:4]
    seeds_3d[12:16, 2] = z_mid
    seeds_3d[16:20, :2] = seeds_2d[4:8]
    seeds_3d[16:20, 2] = z1
    return seeds_3d


def _midpoint_2d(p: tuple[float, float], q: tuple[float, float]) -> tuple[float, float]:
    return (0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1]))


def _polar_2d(radius: float, angle: float) -> tuple[float, float]:
    return (radius * float(np.cos(angle)), radius * float(np.sin(angle)))


def _make_7block_cubed_sphere_seeds(
    center: tuple[float, float, float] = (0.5, 0.5, 0.5),
    s_cube: float = 0.18,
    rc_outer: float = 0.265674,
    rm_outer: float = 0.375929,
) -> tuple[FloatArray, ...]:
    """Construct 7 conforming 20-node blocks (1 central cube + 6 curved frustum caps).

    The outer face parameters ``(rc_outer, rm_outer)`` minimize the L2 radial error
    against the sphere ``r = 0.5`` over the 8-node serendipity face, achieving
    volume within ~0.55% of ``pi/6`` and strictly positive Jacobian everywhere.
    """
    c_arr = np.asarray(center, dtype=np.float64)

    def _outer_pt(pc: FloatArray) -> FloatArray:
        n_ones = int(np.sum(np.abs(pc) == 1.0))
        scale = rc_outer if n_ones == 3 else rm_outer
        return c_arr + scale * pc

    cube_seeds = np.array(
        [c_arr + s_cube * pt for pt in REFERENCE_SEEDS_3D], dtype=np.float64
    )

    cap_specs = (
        (0, 1.0),
        (0, -1.0),
        (1, 1.0),
        (1, -1.0),
        (2, 1.0),
        (2, -1.0),
    )
    caps: list[FloatArray] = []
    for axis, sign in cap_specs:
        cap = np.empty((20, 3), dtype=np.float64)
        for row_idx, pt in enumerate(REFERENCE_SEEDS_3D):
            t = 0.5 * (1.0 + sign * pt[axis])
            pc = pt.copy()
            pc[axis] = sign
            p_in = c_arr + s_cube * pc
            p_out = _outer_pt(pc)
            cap[row_idx] = (1.0 - t) * p_in + t * p_out
        caps.append(cap)

    return tuple([cube_seeds, *caps])


def get_domain_3d_presets(
    domain_id: Literal[
        "omega5_solid_stated",
        "omega5_hollow_fig15_inferred",
        "omega6_single_block_inferred",
        "omega6_7block_cubed_sphere",
    ],
) -> dict[str, Any]:
    """Return an explicitly tagged reconstructed 3D domain preset.

    Every preset carries ``geometry_status="reconstructed_blocked"`` and
    ``is_reconstructed=True`` along with exact paper vs. unstated-assumption
    provenance per Requirement R4.
    """
    if domain_id == "omega5_solid_stated":
        a = 0.5
        r0 = 0.42
        o_pt = (0.0, 0.0)
        q_pt = (a, 0.0)
        p_pt = (r0, r0)
        r_pt = (0.0, a)
        a_pt = (1.0, 0.0)
        c_pt = _polar_2d(1.0, 0.25 * np.pi)
        b_pt = (0.0, 1.0)
        m_ac = _polar_2d(1.0, 0.125 * np.pi)
        m_cb = _polar_2d(1.0, 0.375 * np.pi)

        b0_2d = np.array(
            [
                o_pt,
                q_pt,
                p_pt,
                r_pt,
                _midpoint_2d(o_pt, q_pt),
                _midpoint_2d(q_pt, p_pt),
                _midpoint_2d(p_pt, r_pt),
                _midpoint_2d(r_pt, o_pt),
            ],
            dtype=np.float64,
        )
        b1_2d = np.array(
            [
                q_pt,
                a_pt,
                c_pt,
                p_pt,
                _midpoint_2d(q_pt, a_pt),
                m_ac,
                _midpoint_2d(c_pt, p_pt),
                _midpoint_2d(p_pt, q_pt),
            ],
            dtype=np.float64,
        )
        b2_2d = np.array(
            [
                p_pt,
                c_pt,
                b_pt,
                r_pt,
                _midpoint_2d(p_pt, c_pt),
                m_cb,
                _midpoint_2d(b_pt, r_pt),
                _midpoint_2d(r_pt, p_pt),
            ],
            dtype=np.float64,
        )
        blocks_seeds = tuple(_extrude_2d_quad_seeds(b2d, 0.0, 1.0) for b2d in (b0_2d, b1_2d, b2_2d))
        assumptions = (
            "3-block non-singular quarter-disk decomposition (inner kite + 2 outer 45-deg curved blocks)",
            "Inner split coordinates Q=(0.5, 0), P=(0.42, 0.42), R=(0, 0.5)",
            "Quadratic outer arc mid-edges at theta=pi/8 and 3*pi/8 on r=1",
            "Affine extrusion in z in [0, 1]",
            "C0 value + normal-flux interface coupling",
        )
        return {
            "domain_id": domain_id,
            "geometry_status": "reconstructed_blocked",
            "is_reconstructed": True,
            "n_blocks": 3,
            "blocks_seeds": blocks_seeds,
            "expected_exact_volume": float(np.pi / 4.0),
            "paper_definition": "{(x,y,z) in R_+^3 | 0 <= x^2 + y^2 <= 1, 0 <= z <= 1}",
            "provenance_note": (
                "Reconstructed 3-block quarter-disk extruded over z in [0, 1] for the "
                "paper's explicitly stated solid quarter-cylinder Omega_5 (Sec. 3.4, Fig. 4). "
                "Paper omits block count, seed points, and interface coupling (BLOCKED); "
                "also conflicts with Fig. 15 right visual hollow quarter-annulus."
            ),
            "unstated_assumptions": assumptions,
            "assumptions": assumptions,
        }

    if domain_id == "omega5_hollow_fig15_inferred":
        r_in = 1.0
        r_out = float(np.sqrt(2.0))
        p00 = _polar_2d(r_in, 0.0)
        p10 = _polar_2d(r_out, 0.0)
        p11 = _polar_2d(r_out, 0.25 * np.pi)
        p01 = _polar_2d(r_in, 0.25 * np.pi)
        p20 = _polar_2d(r_out, 0.5 * np.pi)
        p21 = _polar_2d(r_in, 0.5 * np.pi)

        hb0_2d = np.array(
            [
                p00,
                p10,
                p11,
                p01,
                _midpoint_2d(p00, p10),
                _polar_2d(r_out, 0.125 * np.pi),
                _midpoint_2d(p11, p01),
                _polar_2d(r_in, 0.125 * np.pi),
            ],
            dtype=np.float64,
        )
        hb1_2d = np.array(
            [
                p01,
                p11,
                p20,
                p21,
                _midpoint_2d(p01, p11),
                _polar_2d(r_out, 0.375 * np.pi),
                _midpoint_2d(p20, p21),
                _polar_2d(r_in, 0.375 * np.pi),
            ],
            dtype=np.float64,
        )
        blocks_seeds = tuple(_extrude_2d_quad_seeds(b2d, 0.0, 1.0) for b2d in (hb0_2d, hb1_2d))
        assumptions = (
            "Hollow quarter-annulus 1 <= x^2 + y^2 <= 2 inferred from Fig. 15 (contradicts Sec. 3.4 text)",
            "2-block split at theta = pi/4 (45-deg quadratic arcs per block)",
            "Quadratic arc mid-edges at theta=pi/8 and 3*pi/8 on r=1 and r=sqrt(2)",
            "Affine extrusion in z in [0, 1]",
            "C0 value + normal-flux interface coupling at theta = pi/4",
        )
        return {
            "domain_id": domain_id,
            "geometry_status": "reconstructed_blocked",
            "is_reconstructed": True,
            "n_blocks": 2,
            "blocks_seeds": blocks_seeds,
            "expected_exact_volume": float(np.pi / 4.0),
            "paper_definition": (
                "Fig. 15 right visual inference: {(x,y,z) in R_+^3 | 1 <= x^2 + y^2 <= 2, 0 <= z <= 1} "
                "(contradicts Sec. 3.4 / Fig. 4 solid definition)"
            ),
            "provenance_note": (
                "Reconstructed 2-block hollow quarter-annular cylinder extruded in z in [0, 1], "
                "matching Fig. 15 right visual geometry and negative colorbar [-0.8, 0.6]. "
                "Exact paper geometry, block count, seeds, and coupling are BLOCKED."
            ),
            "unstated_assumptions": assumptions,
            "assumptions": assumptions,
        }

    if domain_id == "omega6_single_block_inferred":
        radius = 0.5
        center = np.array([0.5, 0.5, 0.5], dtype=np.float64)
        norms = np.linalg.norm(REFERENCE_SEEDS_3D, axis=1, keepdims=True)
        seeds_1blk = np.asarray(center + radius * (REFERENCE_SEEDS_3D / norms), dtype=np.float64)
        assumptions = (
            "Single 20-node block inferred from Fig. 16 corner seam and bounding-box evidence",
            "8 corners radially projected onto sphere at 0.5 +/- R/sqrt(3)",
            "12 mid-edges radially projected onto sphere at 0.5 +/- R/sqrt(2)",
            "Inward quadratic face-centre bulge (~0.4184 vs R=0.5; mapped volume ~0.4093 vs pi/6)",
        )
        return {
            "domain_id": domain_id,
            "geometry_status": "reconstructed_blocked",
            "is_reconstructed": True,
            "n_blocks": 1,
            "blocks_seeds": (seeds_1blk,),
            "expected_exact_volume": float(np.pi / 6.0),
            "paper_definition": "{(x,y,z) in R^3 | (x - 1/2)^2 + (y - 1/2)^2 + (z - 1/2)^2 <= 1/4}",
            "provenance_note": (
                "Reconstructed single 20-node serendipity sphere block inferred from Fig. 16 "
                "(visible 3-edge corner seam, bounding box ~[0.0816, 0.9184], face-centre radius ~0.4184). "
                "Exact paper seed points and block topology are BLOCKED."
            ),
            "unstated_assumptions": assumptions,
            "assumptions": assumptions,
        }

    if domain_id == "omega6_7block_cubed_sphere":
        blocks_seeds = _make_7block_cubed_sphere_seeds(
            center=(0.5, 0.5, 0.5),
            s_cube=0.18,
            rc_outer=0.265674,
            rm_outer=0.375929,
        )
        assumptions = (
            "7-block cubed-sphere decomposition (central cube half-side s=0.18 + 6 frustum caps)",
            "L2-optimal outer serendipity face parameters rc=0.265674, rm=0.375929 minimizing radial error to R=0.5",
            "Straight radial mid-edges connecting inner cube corners to outer cap corners",
            "C0 value + normal-flux interface coupling across all 18 shared faces",
        )
        return {
            "domain_id": domain_id,
            "geometry_status": "reconstructed_blocked",
            "is_reconstructed": True,
            "n_blocks": 7,
            "blocks_seeds": blocks_seeds,
            "expected_exact_volume": float(np.pi / 6.0),
            "paper_definition": "{(x,y,z) in R^3 | (x - 1/2)^2 + (y - 1/2)^2 + (z - 1/2)^2 <= 1/4}",
            "provenance_note": (
                "Independent 7-block cubed-sphere reconstruction (1 central cube + 6 curved frustum caps) "
                "for Omega_6 with L2-optimal outer serendipity face fit (volume ~0.5207 vs pi/6 ~0.5236). "
                "NOT from paper.pdf; exact paper block topology and seeds are BLOCKED."
            ),
            "unstated_assumptions": assumptions,
            "assumptions": assumptions,
        }

    raise ValueError(
        f"Unknown 3D domain preset {domain_id!r}; expected one of "
        "('omega5_solid_stated', 'omega5_hollow_fig15_inferred', "
        "'omega6_single_block_inferred', 'omega6_7block_cubed_sphere')"
    )


__all__ = [
    "REFERENCE_SEEDS_3D",
    "build_fbm_3d_multiblock",
    "build_fbm_3d_single_block",
    "get_domain_3d_presets",
    "shape_functions_3d",
]
