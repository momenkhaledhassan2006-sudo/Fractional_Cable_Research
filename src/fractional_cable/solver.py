"""Module 8: BDF2-WSGD time-stepping solver, BC/interface enforcement, and Newton loop.

Implements:
- ``apply_dirichlet_and_interface_rows``: enforces exterior Dirichlet boundary rows
  and multi-block interface continuity (``c0_value_and_normal_flux`` or
  ``decoupled_exact_dirichlet``) for both linear solves and Newton Jacobians,
  supporting dense ``np.ndarray`` and SciPy sparse matrices/arrays.
- ``solve_fractional_cable``: full time-marching solver using separate Step 1
  procedures (``bdf2.build_step1_system``) followed by BDF2-WSGD steps ``n >= 2``
  with static boundary/interface pre-condensation, one-time factorization of
  ``A_free`` (dense BLAS3 LU for ``n_free <= 23000`` and SuperLU
  ``MMD_AT_PLUS_A`` otherwise), and preconditioned GMRES with direct LU
  fallback for Algorithm 1 Newton-Raphson nonlinear solves.
"""

from __future__ import annotations

from dataclasses import dataclass
import time
from collections.abc import Sequence

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .bdf2 import bdf2_history_rhs, build_bdf2_lhs_matrix, build_step1_system
from .manufactured import eval_forcing
from .types import (
    BoolArray,
    FloatArray,
    IntArray,
    MatrixLike,
    ProblemSpec,
    SolveResult,
    SolverConfig,
    SpatialOperator,
)
from .wsgd import wsgd_history_convolution, wsgd_weights

# Condensed free-system size threshold below which multi-threaded BLAS3
# scipy.linalg.lu_factor outperforms single-threaded sparse SuperLU on dense
# spectral blocks and 3D multi-block Laplacians (see D-006 in decision_log.md).
_DENSE_FREE_THRESHOLD = 23000
_GMRES_FREE_THRESHOLD = 300


def _extract_row_dense(mat: MatrixLike, row_idx: int) -> FloatArray:
    """Return a dense 1D float64 copy of row ``row_idx`` from a dense or sparse matrix."""
    if sp.issparse(mat):
        return np.asarray(mat[row_idx, :].toarray(), dtype=np.float64).ravel()
    return np.asarray(mat[row_idx, :], dtype=np.float64).copy()


def _plan_interface_assignments(
    spatial: SpatialOperator,
) -> tuple[
    list[tuple[int, int]],
    list[tuple[int, int, int, FloatArray]],
    list[int],
]:
    """Determine conflict-free row assignments for multi-block interfaces.

    Returns
    -------
    value_rows:
        List of ``(row_idx, other_idx)`` enforcing ``V[row_idx] - V[other_idx] = 0``.
    flux_rows:
        List of ``(row_idx, node_a, node_b, normal)`` enforcing
        ``normal . (grad V[node_a] - grad V[node_b]) = 0``.
    decoupled_rows:
        List of non-boundary interface row indices for ``decoupled_exact_dirichlet``.
    """
    if spatial.interface is None:
        return [], [], []

    boundary_mask = spatial.boundary_mask
    mode = spatial.interface.mode
    pairs = spatial.interface.pairs

    if mode == "decoupled_exact_dirichlet":
        seen: set[int] = set()
        decoupled_rows: list[int] = []
        for pair in pairs:
            for idx_arr in (pair.node_a, pair.node_b):
                for raw_idx in idx_arr:
                    idx = int(raw_idx)
                    if not boundary_mask[idx] and idx not in seen:
                        seen.add(idx)
                        decoupled_rows.append(idx)
        return [], [], decoupled_rows

    if mode != "c0_value_and_normal_flux":
        raise ValueError(f"Unknown CouplingMode {mode!r}")

    # Union-find prevents redundant/cyclic value rows at multi-block corner junctions.
    # Maintain the invariant that each component's root is its unique unassigned node.
    parent: dict[int, int] = {}

    def find(u: int) -> int:
        root = u
        while parent.get(root, root) != root:
            root = parent.get(root, root)
        curr = u
        while parent.get(curr, curr) != curr:
            nxt = parent[curr]
            parent[curr] = root
            curr = nxt
        return root

    assigned_value: set[int] = set()
    assigned_flux: set[int] = set()
    value_rows: list[tuple[int, int]] = []
    flux_rows: list[tuple[int, int, int, FloatArray]] = []

    # Pass 1: assign C0 value continuity rows (never touching exterior boundary nodes).
    for pair in pairs:
        n_iface = pair.node_a.shape[0]
        for k in range(n_iface):
            a = int(pair.node_a[k])
            b = int(pair.node_b[k])
            if boundary_mask[a] or boundary_mask[b]:
                continue
            ra, rb = find(a), find(b)
            if ra != rb:
                assigned_value.add(ra)
                parent[ra] = rb
                value_rows.append((ra, rb))

    # Pass 2: assign normal flux continuity rows to remaining unassigned interface nodes,
    # guaranteeing multi-block corner junctions never overwrite an assigned value row.
    for pair in pairs:
        n_iface = pair.node_a.shape[0]
        for k in range(n_iface):
            a = int(pair.node_a[k])
            b = int(pair.node_b[k])
            if boundary_mask[a] or boundary_mask[b]:
                continue
            normal_k = np.asarray(pair.normal[k], dtype=np.float64)
            if b not in assigned_value and b not in assigned_flux:
                assigned_flux.add(b)
                flux_rows.append((b, a, b, normal_k))
            elif a not in assigned_value and a not in assigned_flux:
                assigned_flux.add(a)
                flux_rows.append((a, a, b, normal_k))

    return value_rows, flux_rows, []


def _compute_flux_matrix(
    spatial: SpatialOperator,
    flux_rows: list[tuple[int, int, int, FloatArray]],
    n_dof: int,
    *,
    prefer_sparse: bool,
) -> MatrixLike | None:
    """Vectorized assembly of ``normal . (grad[node_a] - grad[node_b])`` rows."""
    if not flux_rows:
        return None
    grad_mats = spatial.grad_mats
    if len(grad_mats) != spatial.dim:
        raise ValueError(
            f"Expected {spatial.dim} gradient matrices; got {len(grad_mats)}"
        )

    nodes_a = np.array([r[1] for r in flux_rows], dtype=np.int64)
    nodes_b = np.array([r[2] for r in flux_rows], dtype=np.int64)
    normals = np.array([r[3] for r in flux_rows], dtype=np.float64)
    n_flux = len(flux_rows)

    use_sp = prefer_sparse or any(sp.issparse(g) for g in grad_mats)
    if use_sp:
        flux_sp: sp.csr_matrix | None = None
        for d_idx in range(spatial.dim):
            n_col = normals[:, d_idx]
            if not np.any(n_col != 0.0):
                continue
            d_mat = grad_mats[d_idx]
            if sp.issparse(d_mat):
                d_csr = d_mat.tocsr()
                diff_d = sp.csr_matrix(d_csr[nodes_a, :] - d_csr[nodes_b, :])
            else:
                d_arr = np.asarray(d_mat, dtype=np.float64)
                diff_d = sp.csr_matrix(d_arr[nodes_a, :] - d_arr[nodes_b, :])
            scaled = sp.diags(n_col, offsets=0, format="csr") @ diff_d
            flux_sp = scaled if flux_sp is None else (flux_sp + scaled)
        if flux_sp is None:
            return sp.csr_matrix((n_flux, n_dof), dtype=np.float64)
        return flux_sp.tocsr()

    flux_dense = np.zeros((n_flux, n_dof), dtype=np.float64)
    for d_idx in range(spatial.dim):
        n_col = normals[:, d_idx]
        if not np.any(n_col != 0.0):
            continue
        d_arr = np.asarray(grad_mats[d_idx], dtype=np.float64)
        flux_dense += n_col[:, None] * (d_arr[nodes_a, :] - d_arr[nodes_b, :])
    return flux_dense


def apply_dirichlet_and_interface_rows(
    A: MatrixLike,
    rhs: FloatArray,
    spatial: SpatialOperator,
    bc_values: FloatArray,
    exact_values_for_decoupled: FloatArray | None = None,
    *,
    v_current: FloatArray | None = None,
) -> tuple[MatrixLike, FloatArray]:
    """Enforce exterior Dirichlet BCs and optional multi-block interface rows.

    Parameters
    ----------
    A:
        Linear operator or Newton Jacobian of shape ``(n_dof, n_dof)``.
        May be dense ``np.ndarray`` or SciPy sparse ``spmatrix``/``sparray``.
    rhs:
        Right-hand side vector (or negative Newton residual) of shape ``(n_dof,)``.
    spatial:
        ``SpatialOperator`` providing ``boundary_mask``, ``grad_mats``, and ``interface``.
    bc_values:
        Target Dirichlet boundary values of shape ``(n_dof,)`` (used on ``boundary_mask``).
    exact_values_for_decoupled:
        Target Dirichlet values on interface nodes when
        ``spatial.interface.mode == "decoupled_exact_dirichlet"``.
    v_current:
        When provided (Newton-Raphson mode), sets boundary/interface RHS entries to
        the negative constraint residuals ``bc - v_current``, ``-(v_a - v_b)``, and
        ``-n . (grad v_a - grad v_b)``. When ``None`` (linear solve mode), sets
        boundary RHS to ``bc_values`` and homogeneous interface RHS entries to ``0.0``.
    """
    n_dof = spatial.coords.shape[0]
    if A.shape != (n_dof, n_dof):
        raise ValueError(f"A must have shape ({n_dof}, {n_dof}); got {A.shape}")

    rhs_arr = np.asarray(rhs, dtype=np.float64)
    bc_arr = np.asarray(bc_values, dtype=np.float64)
    if rhs_arr.shape != (n_dof,):
        raise ValueError(f"rhs must have shape ({n_dof},); got {rhs_arr.shape}")
    if bc_arr.shape != (n_dof,):
        raise ValueError(f"bc_values must have shape ({n_dof},); got {bc_arr.shape}")

    exact_arr: FloatArray | None = None
    if exact_values_for_decoupled is not None:
        exact_arr = np.asarray(exact_values_for_decoupled, dtype=np.float64)
        if exact_arr.shape != (n_dof,):
            raise ValueError(
                f"exact_values_for_decoupled must have shape ({n_dof},); got {exact_arr.shape}"
            )

    v_curr_arr: FloatArray | None = None
    if v_current is not None:
        v_curr_arr = np.asarray(v_current, dtype=np.float64)
        if v_curr_arr.shape != (n_dof,):
            raise ValueError(
                f"v_current must have shape ({n_dof},); got {v_curr_arr.shape}"
            )

    mask = np.asarray(spatial.boundary_mask, dtype=np.bool_)
    if mask.shape != (n_dof,):
        raise ValueError(
            f"spatial.boundary_mask must have shape ({n_dof},); got {mask.shape}"
        )

    rhs_out = rhs_arr.copy()
    bdry_indices = np.flatnonzero(mask)

    value_rows, flux_rows, decoupled_rows = _plan_interface_assignments(spatial)
    if decoupled_rows and exact_arr is None:
        raise ValueError(
            "exact_values_for_decoupled must be provided when interface mode is "
            "'decoupled_exact_dirichlet'"
        )

    flux_mat = _compute_flux_matrix(
        spatial, flux_rows, n_dof, prefer_sparse=sp.issparse(A)
    )

    # Update RHS entries
    if bdry_indices.size > 0:
        if v_curr_arr is None:
            rhs_out[bdry_indices] = bc_arr[bdry_indices]
        else:
            rhs_out[bdry_indices] = bc_arr[bdry_indices] - v_curr_arr[bdry_indices]

    if decoupled_rows:
        assert exact_arr is not None
        dec_idx = np.asarray(decoupled_rows, dtype=np.int64)
        if v_curr_arr is None:
            rhs_out[dec_idx] = exact_arr[dec_idx]
        else:
            rhs_out[dec_idx] = exact_arr[dec_idx] - v_curr_arr[dec_idx]

    if value_rows:
        vr_arr = np.array([r[0] for r in value_rows], dtype=np.int64)
        vo_arr = np.array([r[1] for r in value_rows], dtype=np.int64)
        if v_curr_arr is None:
            rhs_out[vr_arr] = 0.0
        else:
            rhs_out[vr_arr] = -(v_curr_arr[vr_arr] - v_curr_arr[vo_arr])

    if flux_rows:
        assert flux_mat is not None
        fr_arr = np.array([r[0] for r in flux_rows], dtype=np.int64)
        if v_curr_arr is None:
            rhs_out[fr_arr] = 0.0
        else:
            rhs_out[fr_arr] = -np.asarray(flux_mat @ v_curr_arr, dtype=np.float64)

    # Update Matrix rows
    if sp.issparse(A):
        is_sparray = isinstance(A, sp.sparray)
        a_csr = A.tocsr(copy=True)
        keep_mask = np.ones(n_dof, dtype=np.bool_)
        if bdry_indices.size > 0:
            keep_mask[bdry_indices] = False
        if decoupled_rows:
            keep_mask[np.asarray(decoupled_rows, dtype=np.int64)] = False
        if value_rows:
            keep_mask[np.array([r[0] for r in value_rows], dtype=np.int64)] = False
        if flux_rows:
            keep_mask[np.array([r[0] for r in flux_rows], dtype=np.int64)] = False

        row_ptr = a_csr.indptr
        row_ids = np.repeat(np.arange(n_dof, dtype=np.int64), np.diff(row_ptr))
        a_csr.data[~keep_mask[row_ids]] = 0.0
        a_csr.eliminate_zeros()

        repl_rows: list[IntArray] = []
        repl_cols: list[IntArray] = []
        repl_data: list[FloatArray] = []

        if bdry_indices.size > 0:
            repl_rows.append(bdry_indices)
            repl_cols.append(bdry_indices)
            repl_data.append(np.ones(bdry_indices.size, dtype=np.float64))

        if decoupled_rows:
            dec_idx = np.asarray(decoupled_rows, dtype=np.int64)
            repl_rows.append(dec_idx)
            repl_cols.append(dec_idx)
            repl_data.append(np.ones(dec_idx.size, dtype=np.float64))

        if value_rows:
            vr_arr = np.array([r[0] for r in value_rows], dtype=np.int64)
            vo_arr = np.array([r[1] for r in value_rows], dtype=np.int64)
            repl_rows.extend([vr_arr, vr_arr])
            repl_cols.extend([vr_arr, vo_arr])
            repl_data.extend(
                [
                    np.ones(vr_arr.size, dtype=np.float64),
                    -np.ones(vr_arr.size, dtype=np.float64),
                ]
            )

        if flux_rows:
            assert flux_mat is not None
            fr_arr = np.array([r[0] for r in flux_rows], dtype=np.int64)
            flux_coo = (
                flux_mat.tocoo()
                if sp.issparse(flux_mat)
                else sp.coo_matrix(flux_mat)
            )
            repl_rows.append(fr_arr[flux_coo.row])
            repl_cols.append(flux_coo.col.astype(np.int64, copy=False))
            repl_data.append(flux_coo.data.astype(np.float64, copy=False))

        if repl_rows:
            r_cat = np.concatenate(repl_rows)
            c_cat = np.concatenate(repl_cols)
            d_cat = np.concatenate(repl_data)
            repl_mat = (
                sp.coo_array((d_cat, (r_cat, c_cat)), shape=(n_dof, n_dof), dtype=np.float64).tocsr()
                if is_sparray
                else sp.coo_matrix((d_cat, (r_cat, c_cat)), shape=(n_dof, n_dof), dtype=np.float64).tocsr()
            )
            return (a_csr + repl_mat).tocsr(), rhs_out
        return a_csr, rhs_out

    mat_out = np.array(A, dtype=np.float64, copy=True)
    if bdry_indices.size > 0:
        mat_out[bdry_indices, :] = 0.0
        mat_out[bdry_indices, bdry_indices] = 1.0

    if decoupled_rows:
        dec_idx = np.asarray(decoupled_rows, dtype=np.int64)
        mat_out[dec_idx, :] = 0.0
        mat_out[dec_idx, dec_idx] = 1.0

    if value_rows:
        vr_arr = np.array([r[0] for r in value_rows], dtype=np.int64)
        vo_arr = np.array([r[1] for r in value_rows], dtype=np.int64)
        mat_out[vr_arr, :] = 0.0
        mat_out[vr_arr, vr_arr] = 1.0
        mat_out[vr_arr, vo_arr] = -1.0

    if flux_rows:
        assert flux_mat is not None
        fr_arr = np.array([r[0] for r in flux_rows], dtype=np.int64)
        mat_out[fr_arr, :] = (
            flux_mat.toarray() if sp.issparse(flux_mat) else np.asarray(flux_mat, dtype=np.float64)
        )

    return mat_out, rhs_out


@dataclass(frozen=True)
class _PreparedSystem:
    """Static BC/interface pre-condensed system and cached LU factorization."""

    n_dof: int
    n_free: int
    free_idx: IntArray
    bdry_idx: IntArray
    free_noniface_mask: BoolArray
    noniface_local: IntArray
    noniface_global: IntArray
    a_fb: MatrixLike | None
    value_row_local: IntArray
    value_row_global: IntArray
    value_other_global: IntArray
    decoupled_local: IntArray
    decoupled_global: IntArray
    flux_local: IntArray
    flux_mat_full: MatrixLike | None
    flux_mat_bdry: MatrixLike | None
    a_free_dense: FloatArray | None
    a_free_csr: sp.csr_matrix | None
    lu_dense: tuple[FloatArray, np.ndarray] | None
    lu_sparse: spla.SuperLU | None
    lu_op: spla.LinearOperator | None


def _prepare_system(
    a_base: MatrixLike,
    spatial: SpatialOperator,
    *,
    dense_free_threshold: int = _DENSE_FREE_THRESHOLD,
) -> _PreparedSystem:
    """Pre-condense static exterior Dirichlet BCs and interface rows once."""
    n_dof = spatial.coords.shape[0]
    mask = np.asarray(spatial.boundary_mask, dtype=np.bool_)
    bdry_idx = np.flatnonzero(mask)
    free_idx = np.flatnonzero(~mask)
    n_free = int(free_idx.size)

    value_rows, flux_rows, decoupled_rows = _plan_interface_assignments(spatial)

    g2f = np.full(n_dof, -1, dtype=np.int64)
    g2f[free_idx] = np.arange(n_free, dtype=np.int64)

    free_noniface_mask = np.ones(n_free, dtype=np.bool_)

    if value_rows:
        vr_g = np.array([r[0] for r in value_rows], dtype=np.int64)
        vo_g = np.array([r[1] for r in value_rows], dtype=np.int64)
        vr_l = g2f[vr_g]
        vo_l = g2f[vo_g]
        free_noniface_mask[vr_l] = False
    else:
        vr_g = np.empty(0, dtype=np.int64)
        vo_g = np.empty(0, dtype=np.int64)
        vr_l = np.empty(0, dtype=np.int64)
        vo_l = np.empty(0, dtype=np.int64)

    if decoupled_rows:
        dec_g = np.asarray(decoupled_rows, dtype=np.int64)
        dec_l = g2f[dec_g]
        free_noniface_mask[dec_l] = False
    else:
        dec_g = np.empty(0, dtype=np.int64)
        dec_l = np.empty(0, dtype=np.int64)

    if flux_rows:
        fr_g = np.array([r[0] for r in flux_rows], dtype=np.int64)
        fr_l = g2f[fr_g]
        free_noniface_mask[fr_l] = False
    else:
        fr_l = np.empty(0, dtype=np.int64)

    noniface_local = np.flatnonzero(free_noniface_mask)
    noniface_global = free_idx[noniface_local]

    if n_free == 0:
        return _PreparedSystem(
            n_dof=n_dof,
            n_free=0,
            free_idx=free_idx,
            bdry_idx=bdry_idx,
            free_noniface_mask=free_noniface_mask,
            noniface_local=noniface_local,
            noniface_global=noniface_global,
            a_fb=None,
            value_row_local=vr_l,
            value_row_global=vr_g,
            value_other_global=vo_g,
            decoupled_local=dec_l,
            decoupled_global=dec_g,
            flux_local=fr_l,
            flux_mat_full=None,
            flux_mat_bdry=None,
            a_free_dense=None,
            a_free_csr=None,
            lu_dense=None,
            lu_sparse=None,
            lu_op=None,
        )

    is_sparse_base = sp.issparse(a_base)
    flux_mat_full = _compute_flux_matrix(
        spatial, flux_rows, n_dof, prefer_sparse=is_sparse_base
    )
    if flux_mat_full is not None and bdry_idx.size > 0:
        if sp.issparse(flux_mat_full):
            flux_mat_bdry: MatrixLike | None = flux_mat_full.tocsr()[:, bdry_idx]
        else:
            flux_mat_bdry = np.asarray(flux_mat_full, dtype=np.float64)[:, bdry_idx]
    else:
        flux_mat_bdry = None

    use_dense_free = n_free <= dense_free_threshold

    if is_sparse_base:
        a_csr = a_base.tocsr()
        a_ni_rows = a_csr[noniface_global, :]
        a_fb: MatrixLike | None = (
            a_ni_rows[:, bdry_idx].tocsr() if bdry_idx.size > 0 else None
        )

        a_ni_free_coo = a_ni_rows[:, free_idx].tocoo()
        r_parts: list[IntArray] = [noniface_local[a_ni_free_coo.row]]
        c_parts: list[IntArray] = [a_ni_free_coo.col.astype(np.int64, copy=False)]
        d_parts: list[FloatArray] = [a_ni_free_coo.data.astype(np.float64, copy=False)]

        if vr_l.size > 0:
            r_parts.extend([vr_l, vr_l])
            c_parts.extend([vr_l, vo_l])
            d_parts.extend(
                [
                    np.ones(vr_l.size, dtype=np.float64),
                    -np.ones(vr_l.size, dtype=np.float64),
                ]
            )
        if dec_l.size > 0:
            r_parts.append(dec_l)
            c_parts.append(dec_l)
            d_parts.append(np.ones(dec_l.size, dtype=np.float64))
        if fr_l.size > 0:
            assert flux_mat_full is not None
            f_free = (
                flux_mat_full.tocsr()[:, free_idx]
                if sp.issparse(flux_mat_full)
                else sp.csr_matrix(np.asarray(flux_mat_full, dtype=np.float64)[:, free_idx])
            ).tocoo()
            r_parts.append(fr_l[f_free.row])
            c_parts.append(f_free.col.astype(np.int64, copy=False))
            d_parts.append(f_free.data.astype(np.float64, copy=False))

        a_free_csr = sp.coo_matrix(
            (np.concatenate(d_parts), (np.concatenate(r_parts), np.concatenate(c_parts))),
            shape=(n_free, n_free),
            dtype=np.float64,
        ).tocsr()

        if use_dense_free:
            a_free_dense = a_free_csr.toarray()
            a_free_csr_out: sp.csr_matrix | None = (
                a_free_csr if n_free > _GMRES_FREE_THRESHOLD else None
            )
        else:
            a_free_dense = None
            a_free_csr_out = a_free_csr
    else:
        a_arr = np.asarray(a_base, dtype=np.float64)
        a_ni_rows_dn = a_arr[noniface_global, :]
        a_fb = a_ni_rows_dn[:, bdry_idx].copy() if bdry_idx.size > 0 else None

        a_free_mat = np.zeros((n_free, n_free), dtype=np.float64)
        a_free_mat[noniface_local, :] = a_ni_rows_dn[:, free_idx]
        if vr_l.size > 0:
            a_free_mat[vr_l, vr_l] = 1.0
            a_free_mat[vr_l, vo_l] = -1.0
        if dec_l.size > 0:
            a_free_mat[dec_l, dec_l] = 1.0
        if fr_l.size > 0:
            assert flux_mat_full is not None
            f_free_dn = (
                flux_mat_full.tocsr()[:, free_idx].toarray()
                if sp.issparse(flux_mat_full)
                else np.asarray(flux_mat_full, dtype=np.float64)[:, free_idx]
            )
            a_free_mat[fr_l, :] = f_free_dn

        if use_dense_free:
            a_free_dense = a_free_mat
            a_free_csr_out = None
        else:
            a_free_dense = None
            a_free_csr_out = sp.csr_matrix(a_free_mat)

    if use_dense_free:
        assert a_free_dense is not None
        if is_sparse_base and n_free > _GMRES_FREE_THRESHOLD:
            # Right-preconditioned GMRES does not need a_free_dense; overwrite in-place
            # to halve peak RAM (e.g. saving ~3.9 GiB at M=20 on 3D multi-block).
            lu_dense = la.lu_factor(a_free_dense, overwrite_a=True)
            a_free_dense = None
        else:
            lu_dense = la.lu_factor(a_free_dense)
        lu_sparse = None
        lu_op = spla.LinearOperator(
            (n_free, n_free),
            matvec=lambda x: la.lu_solve(lu_dense, x),
            dtype=np.float64,
        )
    else:
        assert a_free_csr_out is not None
        lu_dense = None
        lu_sparse = spla.splu(a_free_csr_out.tocsc(), permc_spec="MMD_AT_PLUS_A")
        lu_op = spla.LinearOperator(
            (n_free, n_free),
            matvec=lu_sparse.solve,
            dtype=np.float64,
        )

    return _PreparedSystem(
        n_dof=n_dof,
        n_free=n_free,
        free_idx=free_idx,
        bdry_idx=bdry_idx,
        free_noniface_mask=free_noniface_mask,
        noniface_local=noniface_local,
        noniface_global=noniface_global,
        a_fb=a_fb,
        value_row_local=vr_l,
        value_row_global=vr_g,
        value_other_global=vo_g,
        decoupled_local=dec_l,
        decoupled_global=dec_g,
        flux_local=fr_l,
        flux_mat_full=flux_mat_full,
        flux_mat_bdry=flux_mat_bdry,
        a_free_dense=a_free_dense,
        a_free_csr=a_free_csr_out,
        lu_dense=lu_dense,
        lu_sparse=lu_sparse,
        lu_op=lu_op,
    )


def _solve_prepared_linear(
    prep: _PreparedSystem,
    b_rhs: FloatArray,
    bc_values: FloatArray,
    exact_values_for_decoupled: FloatArray,
) -> FloatArray:
    """Solve pre-condensed linear system ``A_free V_free = b_free``."""
    v_out = np.empty(prep.n_dof, dtype=np.float64)
    if prep.bdry_idx.size > 0:
        v_out[prep.bdry_idx] = bc_values[prep.bdry_idx]
    if prep.n_free == 0:
        return v_out

    rhs_free = np.zeros(prep.n_free, dtype=np.float64)
    rhs_ni = b_rhs[prep.noniface_global].copy()
    if prep.a_fb is not None and prep.bdry_idx.size > 0:
        rhs_ni = rhs_ni - np.asarray(
            prep.a_fb @ bc_values[prep.bdry_idx], dtype=np.float64
        )
    rhs_free[prep.noniface_local] = rhs_ni

    if prep.decoupled_local.size > 0:
        rhs_free[prep.decoupled_local] = exact_values_for_decoupled[prep.decoupled_global]

    if prep.flux_local.size > 0 and prep.flux_mat_bdry is not None and prep.bdry_idx.size > 0:
        rhs_free[prep.flux_local] = -np.asarray(
            prep.flux_mat_bdry @ bc_values[prep.bdry_idx], dtype=np.float64
        )

    if prep.lu_dense is not None:
        v_free = np.asarray(la.lu_solve(prep.lu_dense, rhs_free), dtype=np.float64)
    else:
        assert prep.lu_sparse is not None
        v_free = np.asarray(prep.lu_sparse.solve(rhs_free), dtype=np.float64)

    v_out[prep.free_idx] = v_free
    return v_out


def _solve_linear_system(A: MatrixLike, rhs: FloatArray, use_sparse: bool) -> FloatArray:
    """Solve ``A x = rhs`` via dense NumPy/SciPy or sparse SciPy solver."""
    if use_sparse or sp.issparse(A):
        a_csc = A.tocsc() if sp.issparse(A) else sp.csc_matrix(A)
        return np.asarray(
            spla.spsolve(a_csc, rhs, permc_spec="MMD_AT_PLUS_A"), dtype=np.float64
        )
    return np.asarray(np.linalg.solve(np.asarray(A, dtype=np.float64), rhs), dtype=np.float64)


def _run_newton_step_prepared(
    prep: _PreparedSystem,
    a_base: MatrixLike,
    b_rhs: FloatArray,
    v_init: FloatArray,
    problem: ProblemSpec,
    tau: float,
    phi_sign: float,
    bc_values: FloatArray,
    config: SolverConfig,
) -> tuple[FloatArray, int, float]:
    """Run Algorithm 1 Newton-Raphson on the pre-condensed free system."""
    n_free = prep.n_free
    v_curr = v_init.copy()
    if prep.bdry_idx.size > 0:
        v_curr[prep.bdry_idx] = bc_values[prep.bdry_idx]
    if prep.decoupled_global.size > 0:
        v_curr[prep.decoupled_global] = bc_values[prep.decoupled_global]

    free_diag_idx = np.diag_indices(n_free) if n_free > 0 else None
    iters_used = 0
    last_corr = 0.0

    for it in range(1, config.newton_max_iter + 1):
        if n_free == 0:
            corr_norm = 0.0
            iters_used = it
            last_corr = corr_norm
            if corr_norm < config.newton_tol:
                break
            continue

        phi_v = np.asarray(problem.phi_fn(v_curr), dtype=np.float64)
        phi_p = np.asarray(problem.phi_prime_fn(v_curr), dtype=np.float64)

        res_full = np.asarray(a_base @ v_curr, dtype=np.float64) + phi_sign * tau * phi_v - b_rhs
        neg_res_free = np.zeros(n_free, dtype=np.float64)
        neg_res_free[prep.noniface_local] = -res_full[prep.noniface_global]

        if prep.value_row_local.size > 0:
            neg_res_free[prep.value_row_local] = -(
                v_curr[prep.value_row_global] - v_curr[prep.value_other_global]
            )
        if prep.flux_local.size > 0:
            assert prep.flux_mat_full is not None
            neg_res_free[prep.flux_local] = -np.asarray(
                prep.flux_mat_full @ v_curr, dtype=np.float64
            )
        if prep.decoupled_local.size > 0:
            neg_res_free[prep.decoupled_local] = (
                bc_values[prep.decoupled_global] - v_curr[prep.decoupled_global]
            )

        diag_add_free = np.zeros(n_free, dtype=np.float64)
        diag_add_free[prep.noniface_local] = phi_sign * tau * phi_p[prep.noniface_global]

        if not (
            np.all(np.isfinite(neg_res_free)) and np.all(np.isfinite(diag_add_free))
        ):
            raise FloatingPointError(
                "Non-finite Newton residual or Jacobian diagonal encountered"
            )

        if n_free <= _GMRES_FREE_THRESHOLD and prep.a_free_dense is not None:
            assert free_diag_idx is not None
            jac_free = prep.a_free_dense.copy()
            jac_free[free_diag_idx] += diag_add_free
            delta_free = np.asarray(
                np.linalg.solve(jac_free, neg_res_free), dtype=np.float64
            )
        else:
            # Right-preconditioned GMRES: (A_free + D) A_free^{-1} y = neg_res_free,
            # delta_free = A_free^{-1} y. Clusters eigenvalues near 1 without O(M^4*eps)
            # matrix-vector roundoff on flux rows.
            if prep.lu_dense is not None:
                lu_dn = prep.lu_dense

                def _solve_lu(v: FloatArray) -> FloatArray:
                    return np.asarray(la.lu_solve(lu_dn, v), dtype=np.float64)
            else:
                assert prep.lu_sparse is not None
                lu_sp = prep.lu_sparse

                def _solve_lu(v: FloatArray) -> FloatArray:
                    return np.asarray(lu_sp.solve(v), dtype=np.float64)

            def _r_matvec(y: FloatArray) -> FloatArray:
                return y + diag_add_free * _solve_lu(y)

            r_op = spla.LinearOperator(
                (n_free, n_free), matvec=_r_matvec, dtype=np.float64
            )
            y_sol, info = spla.gmres(
                r_op,
                neg_res_free,
                rtol=1e-13,
                atol=1e-14,
                restart=30,
                maxiter=4,
            )
            if info == 0:
                delta_free = _solve_lu(y_sol)
            elif prep.a_free_dense is not None:
                assert free_diag_idx is not None
                jac_free = prep.a_free_dense.copy()
                jac_free[free_diag_idx] += diag_add_free
                delta_free = np.asarray(
                    np.linalg.solve(jac_free, neg_res_free), dtype=np.float64
                )
            else:
                assert prep.a_free_csr is not None
                jac_csc = (
                    prep.a_free_csr
                    + sp.diags(diag_add_free, offsets=0, format="csr")
                ).tocsc()
                delta_free = np.asarray(
                    spla.spsolve(jac_csc, neg_res_free, permc_spec="MMD_AT_PLUS_A"),
                    dtype=np.float64,
                )

        v_curr[prep.free_idx] += delta_free

        if config.newton_norm == "inf_abs":
            corr_norm = float(np.max(np.abs(delta_free)))
        elif config.newton_norm == "inf_rel":
            denom = max(1.0, float(np.max(np.abs(v_curr))))
            corr_norm = float(np.max(np.abs(delta_free)) / denom)
        else:
            raise ValueError(f"Unknown newton_norm {config.newton_norm!r}")

        iters_used = it
        last_corr = corr_norm
        if corr_norm < config.newton_tol:
            break

    return v_curr, iters_used, last_corr


def solve_fractional_cable(
    problem: ProblemSpec,
    spatial: SpatialOperator,
    n_steps: int,
    config: SolverConfig | None = None,
    snapshot_steps: Sequence[int] = (),
) -> SolveResult:
    """Solve the time-fractional cable equation on ``spatial`` over ``n_steps`` time steps."""
    if isinstance(n_steps, bool) or not isinstance(n_steps, (int, np.integer)):
        raise TypeError(f"n_steps must be an integer >= 1; got {type(n_steps).__name__}")
    n_steps_int = int(n_steps)
    if n_steps_int < 1:
        raise ValueError(f"n_steps must be >= 1; got {n_steps!r}")

    if problem.dim != spatial.dim:
        raise ValueError(
            f"problem.dim ({problem.dim}) does not match spatial.dim ({spatial.dim})"
        )

    cfg = SolverConfig() if config is None else config
    if cfg.newton_tol <= 0.0 or not np.isfinite(cfg.newton_tol):
        raise ValueError(f"newton_tol must be finite and > 0; got {cfg.newton_tol!r}")
    if cfg.newton_max_iter < 1:
        raise ValueError(f"newton_max_iter must be >= 1; got {cfg.newton_max_iter!r}")

    snapshot_set: set[int] = set()
    for step in snapshot_steps:
        if isinstance(step, bool) or not isinstance(step, (int, np.integer)):
            raise TypeError(f"snapshot step must be an integer; got {type(step).__name__}")
        step_int = int(step)
        if step_int < 0 or step_int > n_steps_int:
            raise ValueError(
                f"snapshot step {step_int} out of range [0, {n_steps_int}]"
            )
        snapshot_set.add(step_int)

    t_start = time.perf_counter()

    n_dof = spatial.coords.shape[0]
    if np.asarray(spatial.boundary_mask).shape != (n_dof,):
        raise ValueError(
            f"spatial.boundary_mask must have shape ({n_dof},); "
            f"got {np.asarray(spatial.boundary_mask).shape}"
        )
    tau = float(problem.t_final) / float(n_steps_int)

    # Align Laplacian matrix representation with cfg.use_sparse
    if cfg.use_sparse:
        laplacian: MatrixLike = (
            spatial.laplacian.tocsr()
            if sp.issparse(spatial.laplacian)
            else sp.csr_matrix(spatial.laplacian, dtype=np.float64)
        )
    else:
        laplacian = (
            np.asarray(spatial.laplacian.toarray(), dtype=np.float64)
            if sp.issparse(spatial.laplacian)
            else np.asarray(spatial.laplacian, dtype=np.float64)
        )

    v0 = np.asarray(problem.initial_fn(spatial.coords), dtype=np.float64)
    if v0.shape != (n_dof,):
        raise ValueError(f"initial_fn returned shape {v0.shape}; expected ({n_dof},)")

    v_history: list[FloatArray] = [v0]
    lap_v_history: list[FloatArray] = [np.asarray(laplacian @ v0, dtype=np.float64)]

    snapshots: dict[int, FloatArray] = {}
    if 0 in snapshot_set:
        snapshots[0] = v0.copy()

    w_alpha = wsgd_weights(1.0 - problem.alpha, n_steps_int)
    w_beta = wsgd_weights(1.0 - problem.beta, n_steps_int)

    phi_placement = "lhs" if cfg.forcing_convention == "lhs_phi" else "rhs"
    phi_sign = 1.0 if cfg.forcing_convention == "lhs_phi" else -1.0

    newton_iters_per_step: list[int] = []
    max_newton_corr = 0.0

    # --- Step 1 (n = 1): strictly separate from BDF2 ---
    f0 = eval_forcing(problem, spatial.coords, 0.0, cfg.forcing_convention)
    f_half = eval_forcing(problem, spatial.coords, 0.5 * tau, cfg.forcing_convention)
    f1 = eval_forcing(problem, spatial.coords, tau, cfg.forcing_convention)
    phi_v0 = np.asarray(problem.phi_fn(v0), dtype=np.float64)

    a1, b1 = build_step1_system(
        scheme=cfg.step1_scheme,
        tau=tau,
        alpha=problem.alpha,
        beta=problem.beta,
        w0_alpha=float(w_alpha[0]),
        w1_alpha=float(w_alpha[1]),
        w0_beta=float(w_beta[0]),
        w1_beta=float(w_beta[1]),
        laplacian=laplacian,
        v0=v0,
        f0=f0,
        f_half=f_half,
        f1=f1,
        phi_v0=phi_v0,
        phi_placement=phi_placement,  # type: ignore[arg-type]
    )

    exact1 = np.asarray(problem.exact_fn(spatial.coords, tau), dtype=np.float64)
    prep1 = _prepare_system(a1, spatial)
    if cfg.step1_scheme == "implicit_newton_full_weight" and not problem.is_linear:
        v1, iters1, corr1 = _run_newton_step_prepared(
            prep1, a1, b1, v0, problem, tau, phi_sign, exact1, cfg
        )
        newton_iters_per_step.append(iters1)
        max_newton_corr = max(max_newton_corr, corr1)
    else:
        v1 = _solve_prepared_linear(prep1, b1, exact1, exact1)
        newton_iters_per_step.append(0)

    del prep1, a1, b1
    v_history.append(v1)
    lap_v_history.append(np.asarray(laplacian @ v1, dtype=np.float64))
    if 1 in snapshot_set:
        snapshots[1] = v1.copy()

    # --- Steps n = 2 .. n_steps: BDF2-WSGD ---
    if n_steps_int >= 2:
        a_bdf2 = build_bdf2_lhs_matrix(
            n_dof=n_dof,
            tau=tau,
            alpha=problem.alpha,
            beta=problem.beta,
            w0_alpha=float(w_alpha[0]),
            w0_beta=float(w_beta[0]),
            laplacian=laplacian,
        )
        prep2 = _prepare_system(a_bdf2, spatial)

        tau_alpha = tau ** problem.alpha
        tau_beta = tau ** problem.beta

        for n in range(2, n_steps_int + 1):
            t_n = n * tau
            hist_alpha = wsgd_history_convolution(w_alpha, lap_v_history, n)
            hist_beta = wsgd_history_convolution(w_beta, v_history, n)
            f_n = eval_forcing(problem, spatial.coords, t_n, cfg.forcing_convention)
            b_n = (
                bdf2_history_rhs(v_history[n - 1], v_history[n - 2])
                + tau_alpha * hist_alpha
                - tau_beta * hist_beta
                + tau * f_n
            )
            exact_n = np.asarray(problem.exact_fn(spatial.coords, t_n), dtype=np.float64)

            if problem.is_linear:
                v_n = _solve_prepared_linear(prep2, b_n, exact_n, exact_n)
                newton_iters_per_step.append(0)
            else:
                v_n, iters_n, corr_n = _run_newton_step_prepared(
                    prep2,
                    a_bdf2,
                    b_n,
                    v_history[n - 1],
                    problem,
                    tau,
                    phi_sign,
                    exact_n,
                    cfg,
                )
                newton_iters_per_step.append(iters_n)
                max_newton_corr = max(max_newton_corr, corr_n)

            v_history.append(v_n)
            lap_v_history.append(np.asarray(laplacian @ v_n, dtype=np.float64))
            if n in snapshot_set:
                snapshots[n] = v_n.copy()

    cpu_seconds = time.perf_counter() - t_start

    return SolveResult(
        v_final=v_history[-1].copy(),
        cpu_seconds=float(cpu_seconds),
        n_steps=n_steps_int,
        tau=tau,
        newton_iters_per_step=newton_iters_per_step,
        max_newton_corr=float(max_newton_corr),
        config=cfg,
        snapshots=snapshots,
    )


__all__ = [
    "apply_dirichlet_and_interface_rows",
    "solve_fractional_cable",
]
