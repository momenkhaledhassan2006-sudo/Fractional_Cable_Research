"""Module 6: Two-dimensional quadratic serendipity finite block mappings (FBM).

Implements Section 3.1 (Fig. 1, Eqs. 3.1-3.4) of ``paper.pdf``:
- 8-node quadratic serendipity reference seeds ``REFERENCE_SEEDS_2D`` and shape
  functions ``shape_functions_2d(xi, eta)`` with analytical partial derivatives.
- Single-block isoparametric spectral operator ``build_fbm_2d_single_block``
  with strict Jacobian positivity (``J > 0``), cofactor metric tensors,
  physical differentiation matrices ``D_x, D_y``, and discrete Laplacian
  ``Delta^(2) = D_x @ D_x + D_y @ D_y``.
- Conforming multi-block assembler ``build_fbm_2d_multiblock`` matching shared
  edges across blocks, computing mapped outward unit normals, identifying
  exterior ``boundary_mask`` and multi-block junction nodes, and emitting
  ``InterfaceSpec``.
- Explicitly flagged ``"reconstructed_blocked"`` domain presets for
  ``omega1``--``omega4`` via ``get_domain_2d_presets`` (exact paper seed points
  and block decompositions are missing from ``paper.pdf`` and marked BLOCKED).
"""

from __future__ import annotations

from collections.abc import Sequence
import math
from typing import Any, Literal

import numpy as np
import scipy.sparse as sp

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

# Paper Fig. 1 (p. 5) 2D reference seed ordering:
# 1..4 corners CCW from (-1, -1); 5..8 mid-edges CCW from (0, -1).
REFERENCE_SEEDS_2D: FloatArray = np.array(
    [
        [-1.0, -1.0],
        [1.0, -1.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [0.0, -1.0],
        [1.0, 0.0],
        [0.0, 1.0],
        [-1.0, 0.0],
    ],
    dtype=np.float64,
)

# Local (seed_start, seed_mid, seed_end) and reference edge predicates for the
# 4 edges of [-1, 1]^2 in CCW order: eta=-1, xi=+1, eta=+1, xi=-1.
_EDGE_SEED_TRIPLETS: tuple[tuple[int, int, int], ...] = (
    (0, 4, 1),  # edge 0: eta = -1 (j == n_nodes - 1)
    (1, 5, 2),  # edge 1: xi  = +1 (i == 0)
    (2, 6, 3),  # edge 2: eta = +1 (j == 0)
    (3, 7, 0),  # edge 3: xi  = -1 (i == n_nodes - 1)
)


def _validate_degree_and_nodes(
    degree: int,
    n_nodes: int | None,
) -> tuple[int, int]:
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


def _validate_seeds_2d(seeds: FloatArray, label: str = "seeds") -> FloatArray:
    seeds_arr = np.asarray(seeds, dtype=np.float64)
    if seeds_arr.shape != (8, 2):
        raise ValueError(f"{label} must have shape (8, 2); got {seeds_arr.shape}")
    if not np.all(np.isfinite(seeds_arr)):
        raise ValueError(f"{label} must contain only finite coordinates")
    return seeds_arr


def shape_functions_2d(
    xi: FloatArray,
    eta: FloatArray,
) -> tuple[FloatArray, FloatArray, FloatArray]:
    """Evaluate 8-node quadratic serendipity shape functions and derivatives.

    Parameters
    ----------
    xi, eta:
        Reference coordinates in ``[-1, 1]`` of matching shape.

    Returns
    -------
    psi, dpsi_dxi, dpsi_deta:
        ``float64`` arrays of shape ``(N, 8)`` ordered per ``REFERENCE_SEEDS_2D``.
    """
    xi_arr = np.asarray(xi, dtype=np.float64)
    eta_arr = np.asarray(eta, dtype=np.float64)
    if xi_arr.shape != eta_arr.shape:
        raise ValueError(
            f"xi and eta must have matching shapes; got {xi_arr.shape} and {eta_arr.shape}"
        )
    if not (np.all(np.isfinite(xi_arr)) and np.all(np.isfinite(eta_arr))):
        raise ValueError("xi and eta must contain only finite values")

    xi_flat = np.atleast_1d(xi_arr).ravel()
    eta_flat = np.atleast_1d(eta_arr).ravel()
    n_pts = xi_flat.shape[0]

    psi = np.empty((n_pts, 8), dtype=np.float64)
    dpsi_dxi = np.empty((n_pts, 8), dtype=np.float64)
    dpsi_deta = np.empty((n_pts, 8), dtype=np.float64)

    # Corners 1..4 (indices 0..3)
    for idx in range(4):
        xi_i = REFERENCE_SEEDS_2D[idx, 0]
        eta_i = REFERENCE_SEEDS_2D[idx, 1]
        a = 1.0 + xi_i * xi_flat
        b = 1.0 + eta_i * eta_flat
        c = xi_i * xi_flat + eta_i * eta_flat - 1.0
        psi[:, idx] = 0.25 * a * b * c
        dpsi_dxi[:, idx] = 0.25 * xi_i * b * (2.0 * xi_i * xi_flat + eta_i * eta_flat)
        dpsi_deta[:, idx] = 0.25 * eta_i * a * (xi_i * xi_flat + 2.0 * eta_i * eta_flat)

    # Mid-edges 5, 7 (indices 4, 6): xi_i = 0, eta_i = -1, +1
    one_minus_xi2 = 1.0 - xi_flat * xi_flat
    for idx in (4, 6):
        eta_i = REFERENCE_SEEDS_2D[idx, 1]
        b = 1.0 + eta_i * eta_flat
        psi[:, idx] = 0.5 * one_minus_xi2 * b
        dpsi_dxi[:, idx] = -xi_flat * b
        dpsi_deta[:, idx] = 0.5 * eta_i * one_minus_xi2

    # Mid-edges 6, 8 (indices 5, 7): xi_i = +1, -1, eta_i = 0
    one_minus_eta2 = 1.0 - eta_flat * eta_flat
    for idx in (5, 7):
        xi_i = REFERENCE_SEEDS_2D[idx, 0]
        a = 1.0 + xi_i * xi_flat
        psi[:, idx] = 0.5 * one_minus_eta2 * a
        dpsi_dxi[:, idx] = 0.5 * xi_i * one_minus_eta2
        dpsi_deta[:, idx] = -eta_flat * a

    return psi, dpsi_dxi, dpsi_deta


def _compute_single_block_geometry(
    seeds_arr: FloatArray,
    n_nodes_int: int,
    block_label: str,
) -> tuple[
    FloatArray,
    FloatArray,
    FloatArray,
    FloatArray,
    FloatArray,
    FloatArray,
    FloatArray,
    FloatArray,
]:
    """Compute coordinates, analytical mapping derivatives, Jacobian, and 1D LGL operators."""
    xi_1d, w_1d = lgl_nodes_weights(n_nodes_int - 1)
    d_ref = legendre_diff_matrix(xi_1d)

    xi_grid, eta_grid = np.meshgrid(xi_1d, xi_1d, indexing="ij")
    xi_flat = xi_grid.ravel(order="C")
    eta_flat = eta_grid.ravel(order="C")

    psi, dpsi_dxi, dpsi_deta = shape_functions_2d(xi_flat, eta_flat)

    x_phys = psi @ seeds_arr[:, 0]
    y_phys = psi @ seeds_arr[:, 1]
    coords = np.asarray(np.column_stack([x_phys, y_phys]), dtype=np.float64)

    x_xi = np.asarray(dpsi_dxi @ seeds_arr[:, 0], dtype=np.float64)
    x_eta = np.asarray(dpsi_deta @ seeds_arr[:, 0], dtype=np.float64)
    y_xi = np.asarray(dpsi_dxi @ seeds_arr[:, 1], dtype=np.float64)
    y_eta = np.asarray(dpsi_deta @ seeds_arr[:, 1], dtype=np.float64)

    jac = np.asarray(x_xi * y_eta - x_eta * y_xi, dtype=np.float64)
    if not np.all(np.isfinite(jac)) or not np.all(jac > 0.0):
        min_j = float(np.min(jac))
        raise ValueError(
            f"{block_label}: Jacobian determinant must be strictly positive at all "
            f"collocation nodes; got min(J)={min_j:.6e}"
        )

    return coords, x_xi, x_eta, y_xi, y_eta, jac, w_1d, d_ref


def _assemble_single_block_matrices(
    x_xi: FloatArray,
    x_eta: FloatArray,
    y_xi: FloatArray,
    y_eta: FloatArray,
    jac: FloatArray,
    d_ref: FloatArray,
    n_nodes_int: int,
    use_sparse: bool,
) -> tuple[MatrixLike, MatrixLike, MatrixLike]:
    """Assemble physical (D_x, D_y, Delta^(2)) from mapping cofactors (Eqs. 3.2-3.4)."""
    # Cofactors (Eq. 3.2): gamma_11 = y_eta, gamma_12 = -y_xi, gamma_21 = -x_eta, gamma_22 = x_xi
    b11 = y_eta / jac
    b12 = -y_xi / jac
    b21 = -x_eta / jac
    b22 = x_xi / jac

    if use_sparse:
        ident_sp = sp.eye(n_nodes_int, dtype=np.float64, format="csr")
        d_ref_sp = sp.csr_matrix(d_ref)
        d_xi = sp.kron(d_ref_sp, ident_sp, format="csr")
        d_eta = sp.kron(ident_sp, d_ref_sp, format="csr")
        d_x: MatrixLike = (
            sp.diags(b11, offsets=0, format="csr") @ d_xi
            + sp.diags(b12, offsets=0, format="csr") @ d_eta
        ).tocsr()
        d_y: MatrixLike = (
            sp.diags(b21, offsets=0, format="csr") @ d_xi
            + sp.diags(b22, offsets=0, format="csr") @ d_eta
        ).tocsr()
        laplacian: MatrixLike = (d_x @ d_x + d_y @ d_y).tocsr()
    else:
        ident_np = np.eye(n_nodes_int, dtype=np.float64)
        d_xi_np = np.kron(d_ref, ident_np)
        d_eta_np = np.kron(ident_np, d_ref)
        d_x = np.asarray(b11[:, None] * d_xi_np + b12[:, None] * d_eta_np, dtype=np.float64)
        d_y = np.asarray(b21[:, None] * d_xi_np + b22[:, None] * d_eta_np, dtype=np.float64)
        laplacian = np.asarray(d_x @ d_x + d_y @ d_y, dtype=np.float64)

    return d_x, d_y, laplacian


def build_fbm_2d_single_block(
    seeds: FloatArray,
    degree: int,
    n_nodes: int | None = None,
    name: str = "block2d",
    is_reconstructed: bool = True,
    provenance_note: str = "",
    use_sparse: bool = False,
) -> SpatialOperator:
    """Build a single-block 2D 8-node quadratic serendipity FBM ``SpatialOperator``."""
    seeds_arr = _validate_seeds_2d(seeds, label="seeds")
    deg_int, n_nodes_int = _validate_degree_and_nodes(degree, n_nodes)

    coords, x_xi, x_eta, y_xi, y_eta, jac, w_1d, d_ref = _compute_single_block_geometry(
        seeds_arr, n_nodes_int, block_label=name
    )
    d_x, d_y, laplacian = _assemble_single_block_matrices(
        x_xi, x_eta, y_xi, y_eta, jac, d_ref, n_nodes_int, use_sparse=use_sparse
    )

    n_dof = coords.shape[0]
    b1d = np.zeros(n_nodes_int, dtype=np.bool_)
    b1d[0] = True
    b1d[-1] = True
    boundary_mask: BoolArray = np.asarray(
        (b1d[:, None] | b1d[None, :]).ravel(order="C"), dtype=np.bool_
    )
    lgl_weights_nd = np.asarray(np.kron(w_1d, w_1d), dtype=np.float64)
    block_ids: IntArray = np.zeros(n_dof, dtype=np.int64)
    block_shapes = ((n_nodes_int, n_nodes_int),)
    geom_status = "reconstructed_blocked" if is_reconstructed else "exact_paper"

    note = provenance_note.strip()
    if not note:
        note = (
            f"2D 8-node serendipity FBM single block '{name}' "
            f"(degree={deg_int}, n_nodes={n_nodes_int}, "
            f"J in [{float(np.min(jac)):.6g}, {float(np.max(jac)):.6g}], "
            f"status={geom_status})."
        )

    return SpatialOperator(
        name=name,
        dim=2,
        degree=deg_int,
        n_nodes_per_axis=n_nodes_int,
        coords=coords,
        laplacian=laplacian,
        grad_mats=(d_x, d_y),
        boundary_mask=boundary_mask,
        lgl_weights_nd=lgl_weights_nd,
        jacobian_det=jac,
        block_ids=block_ids,
        block_shapes=block_shapes,
        interface=None,
        geometry_status=geom_status,  # type: ignore[arg-type]
        is_reconstructed=bool(is_reconstructed),
        provenance_note=note,
    )


def _edge_local_indices(edge_idx: int, n_nodes: int) -> IntArray:
    """Return local C-order node indices along reference edge ``edge_idx`` (0..3)."""
    if edge_idx == 0:  # eta = -1 (j == n_nodes - 1), i: n-1 -> 0 (xi: -1 -> +1)
        i_idx = np.arange(n_nodes - 1, -1, -1, dtype=np.int64)
        j_idx = np.full(n_nodes, n_nodes - 1, dtype=np.int64)
    elif edge_idx == 1:  # xi = +1 (i == 0), j: n-1 -> 0 (eta: -1 -> +1)
        i_idx = np.zeros(n_nodes, dtype=np.int64)
        j_idx = np.arange(n_nodes - 1, -1, -1, dtype=np.int64)
    elif edge_idx == 2:  # eta = +1 (j == 0), i: 0 -> n-1 (xi: +1 -> -1)
        i_idx = np.arange(0, n_nodes, dtype=np.int64)
        j_idx = np.zeros(n_nodes, dtype=np.int64)
    elif edge_idx == 3:  # xi = -1 (i == n_nodes - 1), j: 0 -> n-1 (eta: +1 -> -1)
        i_idx = np.full(n_nodes, n_nodes - 1, dtype=np.int64)
        j_idx = np.arange(0, n_nodes, dtype=np.int64)
    else:
        raise ValueError(f"Invalid edge_idx {edge_idx!r}")
    return np.asarray(i_idx * n_nodes + j_idx, dtype=np.int64)


def _edge_outward_normals(
    edge_idx: int,
    local_indices: IntArray,
    x_xi: FloatArray,
    x_eta: FloatArray,
    y_xi: FloatArray,
    y_eta: FloatArray,
) -> FloatArray:
    """Compute outward unit normals on ``edge_idx`` using positive-J mapped tangents."""
    if edge_idx == 0:  # eta = -1: tangent +xi=(x_xi, y_xi) rotated outward -> (y_xi, -x_xi)
        nx = y_xi[local_indices]
        ny = -x_xi[local_indices]
    elif edge_idx == 1:  # xi = +1: tangent +eta=(x_eta, y_eta) rotated outward -> (y_eta, -x_eta)
        nx = y_eta[local_indices]
        ny = -x_eta[local_indices]
    elif edge_idx == 2:  # eta = +1: tangent +xi=(x_xi, y_xi) rotated outward -> (-y_xi, x_xi)
        nx = -y_xi[local_indices]
        ny = x_xi[local_indices]
    elif edge_idx == 3:  # xi = -1: tangent +eta=(x_eta, y_eta) rotated outward -> (-y_eta, x_eta)
        nx = -y_eta[local_indices]
        ny = x_eta[local_indices]
    else:
        raise ValueError(f"Invalid edge_idx {edge_idx!r}")

    norms = np.hypot(nx, ny)
    if np.any(norms <= 0.0) or not np.all(np.isfinite(norms)):
        raise ValueError("Degenerate edge tangent encountered while computing outward normal")
    return np.asarray(np.column_stack([nx / norms, ny / norms]), dtype=np.float64)


def _edges_match(
    seeds_a: FloatArray,
    edge_a: int,
    seeds_b: FloatArray,
    edge_b: int,
    tol: float,
) -> bool:
    """Check whether two quadratic block edges share the same physical curve."""
    ia0, iam, ia1 = _EDGE_SEED_TRIPLETS[edge_a]
    ib0, ibm, ib1 = _EDGE_SEED_TRIPLETS[edge_b]
    if np.linalg.norm(seeds_a[iam] - seeds_b[ibm]) > tol:
        return False
    same_dir = (
        np.linalg.norm(seeds_a[ia0] - seeds_b[ib0]) <= tol
        and np.linalg.norm(seeds_a[ia1] - seeds_b[ib1]) <= tol
    )
    rev_dir = (
        np.linalg.norm(seeds_a[ia0] - seeds_b[ib1]) <= tol
        and np.linalg.norm(seeds_a[ia1] - seeds_b[ib0]) <= tol
    )
    return bool(same_dir or rev_dir)


def build_fbm_2d_multiblock(
    blocks_seeds: Sequence[FloatArray],
    degree: int,
    n_nodes: int | None = None,
    interface_tol: float = 1e-11,
    coupling_mode: CouplingMode = "c0_value_and_normal_flux",
    name: str = "multiblock2d",
    provenance_note: str = "",
    use_sparse: bool = False,
) -> SpatialOperator:
    """Assemble a conforming multi-block 2D FBM ``SpatialOperator``."""
    if len(blocks_seeds) == 0:
        raise ValueError("blocks_seeds must contain at least 1 block")
    if interface_tol <= 0.0 or not np.isfinite(interface_tol):
        raise ValueError(f"interface_tol must be finite and > 0; got {interface_tol!r}")
    if coupling_mode not in ("c0_value_and_normal_flux", "decoupled_exact_dirichlet"):
        raise ValueError(f"Unsupported coupling_mode {coupling_mode!r}")

    deg_int, n_nodes_int = _validate_degree_and_nodes(degree, n_nodes)
    n_blocks = len(blocks_seeds)
    parsed_seeds = [
        _validate_seeds_2d(s, label=f"blocks_seeds[{b_idx}]")
        for b_idx, s in enumerate(blocks_seeds)
    ]

    geom_list: list[
        tuple[
            FloatArray,
            FloatArray,
            FloatArray,
            FloatArray,
            FloatArray,
            FloatArray,
            FloatArray,
            FloatArray,
        ]
    ] = []
    dx_blocks: list[MatrixLike] = []
    dy_blocks: list[MatrixLike] = []
    lap_blocks: list[MatrixLike] = []

    for b_idx, seeds_b in enumerate(parsed_seeds):
        geom = _compute_single_block_geometry(
            seeds_b, n_nodes_int, block_label=f"{name}[block_{b_idx}]"
        )
        coords_b, x_xi, x_eta, y_xi, y_eta, jac, w_1d, d_ref = geom
        d_x_b, d_y_b, lap_b = _assemble_single_block_matrices(
            x_xi, x_eta, y_xi, y_eta, jac, d_ref, n_nodes_int, use_sparse=use_sparse
        )
        geom_list.append(geom)
        dx_blocks.append(d_x_b)
        dy_blocks.append(d_y_b)
        lap_blocks.append(lap_b)

    n_per = n_nodes_int * n_nodes_int
    n_dof = n_blocks * n_per
    coords = np.asarray(np.vstack([g[0] for g in geom_list]), dtype=np.float64)
    jac_det = np.asarray(np.concatenate([g[5] for g in geom_list]), dtype=np.float64)
    w_nd_single = np.asarray(np.kron(geom_list[0][6], geom_list[0][6]), dtype=np.float64)
    lgl_weights_nd = np.asarray(np.tile(w_nd_single, n_blocks), dtype=np.float64)
    block_ids = np.asarray(
        np.concatenate([np.full(n_per, b_idx, dtype=np.int64) for b_idx in range(n_blocks)]),
        dtype=np.int64,
    )
    block_shapes = tuple((n_nodes_int, n_nodes_int) for _ in range(n_blocks))

    if use_sparse:
        dx_global: MatrixLike = sp.block_diag(dx_blocks, format="csr")
        dy_global: MatrixLike = sp.block_diag(dy_blocks, format="csr")
        lap_global: MatrixLike = sp.block_diag(lap_blocks, format="csr")
    else:
        dx_arr = np.zeros((n_dof, n_dof), dtype=np.float64)
        dy_arr = np.zeros((n_dof, n_dof), dtype=np.float64)
        lap_arr = np.zeros((n_dof, n_dof), dtype=np.float64)
        for b_idx in range(n_blocks):
            sl = slice(b_idx * n_per, (b_idx + 1) * n_per)
            dx_arr[sl, sl] = np.asarray(dx_blocks[b_idx], dtype=np.float64)
            dy_arr[sl, sl] = np.asarray(dy_blocks[b_idx], dtype=np.float64)
            lap_arr[sl, sl] = np.asarray(lap_blocks[b_idx], dtype=np.float64)
        dx_global, dy_global, lap_global = dx_arr, dy_arr, lap_arr

    # Identify matched block edges and unshared exterior boundary edges
    shared_edges: set[tuple[int, int]] = set()
    matched_edge_pairs: list[tuple[int, int, int, int]] = []
    for ba in range(n_blocks):
        for ea in range(4):
            for bb in range(ba + 1, n_blocks):
                for eb in range(4):
                    if _edges_match(parsed_seeds[ba], ea, parsed_seeds[bb], eb, interface_tol):
                        shared_edges.add((ba, ea))
                        shared_edges.add((bb, eb))
                        matched_edge_pairs.append((ba, ea, bb, eb))

    # Exterior boundary points = all points on unshared edges, propagated across
    # coincident nodes (e.g. shared corners that touch an exterior boundary).
    ext_seed_global: list[int] = []
    for b_idx in range(n_blocks):
        offset = b_idx * n_per
        for edge_idx in range(4):
            if (b_idx, edge_idx) not in shared_edges:
                local_edge = _edge_local_indices(edge_idx, n_nodes_int)
                ext_seed_global.extend((offset + local_edge).tolist())

    b1d = np.zeros(n_nodes_int, dtype=np.bool_)
    b1d[0] = True
    b1d[-1] = True
    single_block_bdry = (b1d[:, None] | b1d[None, :]).ravel(order="C")
    all_block_bdry = np.tile(single_block_bdry, n_blocks)
    all_bdry_idx = np.flatnonzero(all_block_bdry)

    boundary_mask: BoolArray = np.zeros(n_dof, dtype=np.bool_)
    if ext_seed_global:
        ext_coords = coords[np.asarray(ext_seed_global, dtype=np.int64)]
        bdry_coords = coords[all_bdry_idx]
        dists_ext = np.linalg.norm(
            bdry_coords[:, None, :] - ext_coords[None, :, :], axis=2
        )
        is_ext = np.min(dists_ext, axis=1) <= interface_tol
        boundary_mask[all_bdry_idx[is_ext]] = True

    # Count how many distinct blocks touch each boundary-layer coordinate (for junction detection)
    block_counts_per_node = np.ones(n_dof, dtype=np.int64)
    if n_blocks > 1:
        bdry_coords = coords[all_bdry_idx]
        bdry_blocks = block_ids[all_bdry_idx]
        dist_mat = np.linalg.norm(
            bdry_coords[:, None, :] - bdry_coords[None, :, :], axis=2
        )
        coincident = dist_mat <= interface_tol
        for k_pos, g_idx in enumerate(all_bdry_idx):
            coinc_blocks = np.unique(bdry_blocks[coincident[k_pos]])
            block_counts_per_node[g_idx] = int(coinc_blocks.shape[0])

    # Build InterfacePair for every matched edge pair (ba, ea) <-> (bb, eb)
    pairs: list[InterfacePair] = []
    for ba, ea, bb, eb in matched_edge_pairs:
        local_a = _edge_local_indices(ea, n_nodes_int)
        local_b = _edge_local_indices(eb, n_nodes_int)
        coords_a_edge = geom_list[ba][0][local_a]
        coords_b_edge = geom_list[bb][0][local_b]

        dist_ab = np.linalg.norm(
            coords_a_edge[:, None, :] - coords_b_edge[None, :, :], axis=2
        )
        match_b_pos = np.argmin(dist_ab, axis=1)
        min_dists = dist_ab[np.arange(n_nodes_int), match_b_pos]
        if not np.all(min_dists <= interface_tol):
            raise ValueError(
                f"{name}: non-conforming interface nodes between block {ba} edge {ea} "
                f"and block {bb} edge {eb}; max mismatch={float(np.max(min_dists)):.3e}"
            )

        global_a = ba * n_per + local_a
        global_b = bb * n_per + local_b[match_b_pos]
        _, x_xi_a, x_eta_a, y_xi_a, y_eta_a, _, _, _ = geom_list[ba]
        normals = _edge_outward_normals(ea, local_a, x_xi_a, x_eta_a, y_xi_a, y_eta_a)
        is_junc = (
            (block_counts_per_node[global_a] >= 3)
            | boundary_mask[global_a]
            | boundary_mask[global_b]
        )

        pairs.append(
            InterfacePair(
                node_a=np.asarray(global_a, dtype=np.int64),
                node_b=np.asarray(global_b, dtype=np.int64),
                normal=normals,
                is_junction=np.asarray(is_junc, dtype=np.bool_),
            )
        )

    interface: InterfaceSpec | None = (
        None if n_blocks == 1 else InterfaceSpec(mode=coupling_mode, pairs=tuple(pairs))
    )

    note = provenance_note.strip()
    if not note:
        note = (
            f"Reconstructed {n_blocks}-block 2D FBM operator '{name}' "
            f"(degree={deg_int}, n_nodes={n_nodes_int}, coupling={coupling_mode}, "
            f"n_pairs={len(pairs)}, J in [{float(np.min(jac_det)):.6g}, "
            f"{float(np.max(jac_det)):.6g}], status=reconstructed_blocked)."
        )

    return SpatialOperator(
        name=name,
        dim=2,
        degree=deg_int,
        n_nodes_per_axis=n_nodes_int,
        coords=coords,
        laplacian=lap_global,
        grad_mats=(dx_global, dy_global),
        boundary_mask=boundary_mask,
        lgl_weights_nd=lgl_weights_nd,
        jacobian_det=jac_det,
        block_ids=block_ids,
        block_shapes=block_shapes,
        interface=interface,
        geometry_status="reconstructed_blocked",
        is_reconstructed=True,
        provenance_note=note,
    )


def _quad_seeds_from_corners(
    c0: tuple[float, float],
    c1: tuple[float, float],
    c2: tuple[float, float],
    c3: tuple[float, float],
) -> FloatArray:
    """Build straight-sided 8-node seeds from 4 CCW corner coordinates."""
    corners = np.array([c0, c1, c2, c3], dtype=np.float64)
    mids = np.array(
        [
            0.5 * (corners[0] + corners[1]),
            0.5 * (corners[1] + corners[2]),
            0.5 * (corners[2] + corners[3]),
            0.5 * (corners[3] + corners[0]),
        ],
        dtype=np.float64,
    )
    return np.vstack([corners, mids]).astype(np.float64)


def _annular_sector_seeds(
    r_in: float,
    r_out: float,
    theta_0: float,
    theta_1: float,
) -> FloatArray:
    """Build 8-node quadratic serendipity seeds for an annular sector."""
    r_mid = 0.5 * (r_in + r_out)
    theta_mid = 0.5 * (theta_0 + theta_1)
    c0, s0 = math.cos(theta_0), math.sin(theta_0)
    c1, s1 = math.cos(theta_1), math.sin(theta_1)
    cm, sm = math.cos(theta_mid), math.sin(theta_mid)
    return np.array(
        [
            [r_in * c0, r_in * s0],
            [r_out * c0, r_out * s0],
            [r_out * c1, r_out * s1],
            [r_in * c1, r_in * s1],
            [r_mid * c0, r_mid * s0],
            [r_out * cm, r_out * sm],
            [r_mid * c1, r_mid * s1],
            [r_in * cm, r_in * sm],
        ],
        dtype=np.float64,
    )


def get_domain_2d_presets(
    domain_id: Literal["omega1", "omega2", "omega3", "omega4"],
    variant: str = "default_reconstructed",
) -> dict[str, Any]:
    """Return reconstructed 2D FBM block seed presets and provenance metadata.

    Exact seed points, block counts, and interface equations for Omega_1--Omega_4
    are omitted from ``paper.pdf`` and marked ``BLOCKED`` for exact reproduction.
    """
    if domain_id == "omega1":
        if variant == "default_reconstructed":
            blocks = (
                _quad_seeds_from_corners((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.25, 1.0)),
                _quad_seeds_from_corners((1.0, 0.0), (2.0, 0.0), (1.75, 1.0), (1.0, 1.0)),
                _quad_seeds_from_corners((0.25, 1.0), (1.0, 1.0), (1.0, 2.0), (0.5, 2.0)),
                _quad_seeds_from_corners((1.0, 1.0), (1.75, 1.0), (1.5, 2.0), (1.0, 2.0)),
            )
            assumptions = (
                "Reconstructed 2x2 4-block trapezoid split meeting at (1.0, 1.0) matching "
                "Fig. 11's cross pattern (also coinciding with sin(pi*x)*sin(pi*y)=0 lines).",
                "Straight-edge midpoints along y=0, y=2, x=y/4, x=-y/4+2, x=1, y=1.",
                "Conforming C0 value and normal-flux interface coupling assumed.",
            )
            note = (
                "BLOCKED for exact paper reproduction (seed points and block count omitted "
                "from paper.pdf). Reconstructed 4-block 2x2 trapezoid Omega_1."
            )
        elif variant == "single_block":
            blocks = (
                _quad_seeds_from_corners((0.0, 0.0), (2.0, 0.0), (1.5, 2.0), (0.5, 2.0)),
            )
            assumptions = (
                "Single natural 8-node quadratic block on trapezoid vertices "
                "(0,0), (2,0), (1.5,2), (0.5,2) with straight mid-edges.",
            )
            note = (
                "BLOCKED for exact paper reproduction. Reconstructed 1-block baseline for Omega_1."
            )
        else:
            raise ValueError(f"Unknown variant {variant!r} for domain_id='omega1'")

    elif domain_id == "omega2":
        # Exact intersections of x = y^2/8 + {1, 2} with y = -4/25*x + 57/50
        y_left = -25.0 + math.sqrt(674.0)
        x_left = 1.0 + (y_left * y_left) / 8.0
        y_right = -25.0 + math.sqrt(666.0)
        x_right = 2.0 + (y_right * y_right) / 8.0

        if variant == "default_reconstructed":
            y_mid_bot = -0.5
            b0 = np.array(
                [
                    [1.125, -1.0],
                    [2.125, -1.0],
                    [2.0, 0.0],
                    [1.0, 0.0],
                    [1.625, -1.0],
                    [2.0 + (y_mid_bot * y_mid_bot) / 8.0, y_mid_bot],
                    [1.5, 0.0],
                    [1.0 + (y_mid_bot * y_mid_bot) / 8.0, y_mid_bot],
                ],
                dtype=np.float64,
            )
            y_mid_top_l = 0.5 * y_left
            y_mid_top_r = 0.5 * y_right
            b1 = np.array(
                [
                    [1.0, 0.0],
                    [2.0, 0.0],
                    [x_right, y_right],
                    [x_left, y_left],
                    [1.5, 0.0],
                    [2.0 + (y_mid_top_r * y_mid_top_r) / 8.0, y_mid_top_r],
                    [0.5 * (x_left + x_right), 0.5 * (y_left + y_right)],
                    [1.0 + (y_mid_top_l * y_mid_top_l) / 8.0, y_mid_top_l],
                ],
                dtype=np.float64,
            )
            blocks = (b0, b1)
            assumptions = (
                "Reconstructed 2-block horizontal split along y=0 matching Fig. 12's band.",
                "Exact parabolic mid-edge coordinates x = y^2/8 + {1, 2} at linear y midpoints.",
                "Exact boundary corners computed by quadratic intersection with y=-4x/25+57/50.",
            )
            note = (
                "BLOCKED for exact paper reproduction (corners, block count, and seeds omitted "
                "from paper.pdf). Reconstructed 2-block curvilinear quad Omega_2."
            )
        elif variant == "single_block":
            y_mid_l = 0.5 * (-1.0 + y_left)
            y_mid_r = 0.5 * (-1.0 + y_right)
            b0 = np.array(
                [
                    [1.125, -1.0],
                    [2.125, -1.0],
                    [x_right, y_right],
                    [x_left, y_left],
                    [1.625, -1.0],
                    [2.0 + (y_mid_r * y_mid_r) / 8.0, y_mid_r],
                    [0.5 * (x_left + x_right), 0.5 * (y_left + y_right)],
                    [1.0 + (y_mid_l * y_mid_l) / 8.0, y_mid_l],
                ],
                dtype=np.float64,
            )
            blocks = (b0,)
            assumptions = (
                "Single 8-node block on exact Omega_2 corners with exact parabolic mid-edges.",
            )
            note = (
                "BLOCKED for exact paper reproduction. Reconstructed 1-block baseline for Omega_2."
            )
        else:
            raise ValueError(f"Unknown variant {variant!r} for domain_id='omega2'")

    elif domain_id == "omega3":
        if variant == "default_reconstructed":
            blocks = (
                _quad_seeds_from_corners((0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (0.0, 0.5)),
                _quad_seeds_from_corners((0.5, 0.0), (1.0, 0.0), (1.0, 0.5), (0.5, 0.5)),
                _quad_seeds_from_corners((0.5, 0.5), (1.0, 0.5), (1.0, 1.0), (0.5, 1.0)),
            )
            assumptions = (
                "Reconstructed 3-block 0.5x0.5 square partition of [0,1]^2 \\ ([0,0.5]x[0.5,1]) "
                "matching Fig. 13 internal interface lines at x=0.5 and y=0.5.",
                "Conforming C0 value and normal-flux coupling assumed (decoupled internal "
                "Dirichlet remains a separate diagnostic solver option).",
            )
            note = (
                "BLOCKED for exact paper reproduction (seed points and coupling scheme omitted "
                "from paper.pdf). Reconstructed 3-block L-shaped domain Omega_3."
            )
        else:
            raise ValueError(f"Unknown variant {variant!r} for domain_id='omega3'")

    elif domain_id == "omega4":
        r_in = 1.0
        r_out = math.sqrt(2.0)
        if variant in ("default_reconstructed", "8_block_octant"):
            n_sec = 8
            d_theta = 2.0 * math.pi / n_sec
            blocks = tuple(
                _annular_sector_seeds(r_in, r_out, k * d_theta, (k + 1) * d_theta)
                for k in range(n_sec)
            )
            assumptions = (
                "Reconstructed 8-block octant annular ring (45 deg sectors) matching Fig. 14's "
                "8-lobe symmetry across axes and diagonals.",
                "Quadratic isoparametric arc approximation using exact endpoints and arc midpoints "
                "on r_in=1 and r_out=sqrt(2).",
            )
            note = (
                "BLOCKED for exact paper reproduction (block count, seed points, and coupling "
                "omitted from paper.pdf). Reconstructed 8-block annular ring Omega_4."
            )
        elif variant == "4_block_quadrant":
            n_sec = 4
            d_theta = 2.0 * math.pi / n_sec
            blocks = tuple(
                _annular_sector_seeds(r_in, r_out, k * d_theta, (k + 1) * d_theta)
                for k in range(n_sec)
            )
            assumptions = (
                "Reconstructed 4-block quadrant annular ring (90 deg sectors) along x=0, y=0.",
                "Quadratic isoparametric arc approximation on r_in=1 and r_out=sqrt(2).",
            )
            note = (
                "BLOCKED for exact paper reproduction. Reconstructed 4-block quadrant variant for Omega_4."
            )
        else:
            raise ValueError(f"Unknown variant {variant!r} for domain_id='omega4'")

    else:
        raise ValueError(f"Unknown domain_id {domain_id!r}; expected 'omega1'..'omega4'")

    return {
        "domain_id": domain_id,
        "variant": variant,
        "blocks_seeds": blocks,
        "geometry_status": "reconstructed_blocked",
        "is_reconstructed": True,
        "provenance_note": note,
        "assumptions": assumptions,
    }


__all__ = [
    "REFERENCE_SEEDS_2D",
    "build_fbm_2d_multiblock",
    "build_fbm_2d_single_block",
    "get_domain_2d_presets",
    "shape_functions_2d",
]
