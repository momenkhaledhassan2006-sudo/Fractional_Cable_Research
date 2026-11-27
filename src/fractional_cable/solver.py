"""Module 8: BDF2-WSGD time-stepping solver, BC/interface enforcement, and Newton loop.

Implements:
- ``apply_dirichlet_and_interface_rows``: enforces exterior Dirichlet boundary rows
  and multi-block interface continuity (``c0_value_and_normal_flux`` or
  ``decoupled_exact_dirichlet``) for both linear solves and Newton Jacobians,
  supporting dense ``np.ndarray`` and SciPy sparse matrices/arrays.
- ``solve_fractional_cable``: full time-marching solver using separate Step 1
  procedures (``bdf2.build_step1_system``) followed by BDF2-WSGD steps ``n >= 2``
  with LU factorization reuse for linear problems and Algorithm 1 Newton-Raphson
  for nonlinear problems.
"""

from __future__ import annotations

import time
from collections.abc import Sequence

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .bdf2 import bdf2_history_rhs, build_bdf2_lhs_matrix, build_step1_system
from .manufactured import eval_forcing
from .types import (
    FloatArray,
    MatrixLike,
    ProblemSpec,
    SolveResult,
    SolverConfig,
    SpatialOperator,
)
from .wsgd import wsgd_history_convolution, wsgd_weights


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

    rhs_out = rhs_arr.copy()
    mask = np.asarray(spatial.boundary_mask, dtype=np.bool_)
    bdry_indices = np.flatnonzero(mask)

    value_rows, flux_rows, decoupled_rows = _plan_interface_assignments(spatial)
    if decoupled_rows and exact_arr is None:
        raise ValueError(
            "exact_values_for_decoupled must be provided when interface mode is "
            "'decoupled_exact_dirichlet'"
        )

    # Precompute flux row vectors if needed
    flux_row_vecs: list[tuple[int, FloatArray]] = []
    if flux_rows:
        grad_mats = spatial.grad_mats
        if len(grad_mats) != spatial.dim:
            raise ValueError(
                f"Expected {spatial.dim} gradient matrices; got {len(grad_mats)}"
            )
        for row_idx, node_a, node_b, normal_k in flux_rows:
            row_vec = np.zeros(n_dof, dtype=np.float64)
            for d_idx in range(spatial.dim):
                n_comp = float(normal_k[d_idx])
                if n_comp != 0.0:
                    d_mat = grad_mats[d_idx]
                    row_vec += n_comp * (
                        _extract_row_dense(d_mat, node_a)
                        - _extract_row_dense(d_mat, node_b)
                    )
            flux_row_vecs.append((row_idx, row_vec))

    # Update RHS entries
    if bdry_indices.size > 0:
        if v_curr_arr is None:
            rhs_out[bdry_indices] = bc_arr[bdry_indices]
        else:
            rhs_out[bdry_indices] = bc_arr[bdry_indices] - v_curr_arr[bdry_indices]

    for row_idx in decoupled_rows:
        assert exact_arr is not None
        if v_curr_arr is None:
            rhs_out[row_idx] = exact_arr[row_idx]
        else:
            rhs_out[row_idx] = exact_arr[row_idx] - v_curr_arr[row_idx]

    for row_idx, other_idx in value_rows:
        if v_curr_arr is None:
            rhs_out[row_idx] = 0.0
        else:
            rhs_out[row_idx] = -(v_curr_arr[row_idx] - v_curr_arr[other_idx])

    for row_idx, row_vec in flux_row_vecs:
        if v_curr_arr is None:
            rhs_out[row_idx] = 0.0
        else:
            rhs_out[row_idx] = -float(np.dot(row_vec, v_curr_arr))

    # Update Matrix rows
    if sp.issparse(A):
        is_sparray = isinstance(A, sp.sparray)
        lil = sp.lil_array(A, dtype=np.float64) if is_sparray else sp.lil_matrix(A, dtype=np.float64)

        for idx in bdry_indices:
            i_int = int(idx)
            lil.rows[i_int] = [i_int]
            lil.data[i_int] = [1.0]

        for row_idx in decoupled_rows:
            lil.rows[row_idx] = [row_idx]
            lil.data[row_idx] = [1.0]

        for row_idx, other_idx in value_rows:
            if row_idx < other_idx:
                lil.rows[row_idx] = [row_idx, other_idx]
                lil.data[row_idx] = [1.0, -1.0]
            else:
                lil.rows[row_idx] = [other_idx, row_idx]
                lil.data[row_idx] = [-1.0, 1.0]

        for row_idx, row_vec in flux_row_vecs:
            nz = np.flatnonzero(row_vec)
            lil.rows[row_idx] = nz.tolist()
            lil.data[row_idx] = row_vec[nz].tolist()

        return lil.tocsr(), rhs_out

    mat_out = np.array(A, dtype=np.float64, copy=True)
    if bdry_indices.size > 0:
        mat_out[bdry_indices, :] = 0.0
        mat_out[bdry_indices, bdry_indices] = 1.0

    if decoupled_rows:
        dec_idx = np.asarray(decoupled_rows, dtype=np.int64)
        mat_out[dec_idx, :] = 0.0
        mat_out[dec_idx, dec_idx] = 1.0

    for row_idx, other_idx in value_rows:
        mat_out[row_idx, :] = 0.0
        mat_out[row_idx, row_idx] = 1.0
        mat_out[row_idx, other_idx] = -1.0

    for row_idx, row_vec in flux_row_vecs:
        mat_out[row_idx, :] = row_vec

    return mat_out, rhs_out


def _apply_rhs_only_bc_and_interface(
    rhs: FloatArray,
    spatial: SpatialOperator,
    bc_values: FloatArray,
    exact_values_for_decoupled: FloatArray | None,
    value_rows: list[tuple[int, int]],
    flux_rows: list[tuple[int, int, int, FloatArray]],
    decoupled_rows: list[int],
) -> FloatArray:
    """Fast RHS-only boundary/interface update when LHS matrix is pre-factorized."""
    rhs_out = rhs.copy()
    bdry_indices = np.flatnonzero(spatial.boundary_mask)
    if bdry_indices.size > 0:
        rhs_out[bdry_indices] = bc_values[bdry_indices]
    if decoupled_rows:
        if exact_values_for_decoupled is None:
            raise ValueError(
                "exact_values_for_decoupled must be provided for 'decoupled_exact_dirichlet'"
            )
        for row_idx in decoupled_rows:
            rhs_out[row_idx] = exact_values_for_decoupled[row_idx]
    for row_idx, _ in value_rows:
        rhs_out[row_idx] = 0.0
    for row_idx, _, _, _ in flux_rows:
        rhs_out[row_idx] = 0.0
    return rhs_out


def _solve_linear_system(A: MatrixLike, rhs: FloatArray, use_sparse: bool) -> FloatArray:
    """Solve ``A x = rhs`` via dense NumPy/SciPy or sparse SciPy solver."""
    if use_sparse or sp.issparse(A):
        a_csc = A.tocsc() if sp.issparse(A) else sp.csc_matrix(A)
        return np.asarray(spla.spsolve(a_csc, rhs), dtype=np.float64)
    return np.asarray(np.linalg.solve(np.asarray(A, dtype=np.float64), rhs), dtype=np.float64)


def _run_newton_step(
    a_base: MatrixLike,
    b_rhs: FloatArray,
    v_init: FloatArray,
    problem: ProblemSpec,
    spatial: SpatialOperator,
    tau: float,
    phi_sign: float,
    bc_values: FloatArray,
    config: SolverConfig,
) -> tuple[FloatArray, int, float]:
    """Run Algorithm 1 Newton-Raphson iteration for ``A V + phi_sign * tau * Phi(V) = B``."""
    n_dof = spatial.coords.shape[0]
    v_curr = v_init.copy()
    v_curr[spatial.boundary_mask] = bc_values[spatial.boundary_mask]
    if (
        spatial.interface is not None
        and spatial.interface.mode == "decoupled_exact_dirichlet"
    ):
        for pair in spatial.interface.pairs:
            for idx_arr in (pair.node_a, pair.node_b):
                for raw_idx in idx_arr:
                    idx = int(raw_idx)
                    if not spatial.boundary_mask[idx]:
                        v_curr[idx] = bc_values[idx]

    diag_idx = np.diag_indices(n_dof)
    is_sparse = sp.issparse(a_base)
    is_sparray = isinstance(a_base, sp.sparray)
    use_interior_condensation = (
        spatial.interface is None and not is_sparse and not config.use_sparse
    )
    if use_interior_condensation:
        int_idx = np.flatnonzero(~spatial.boundary_mask)
        a_int = np.asarray(a_base, dtype=np.float64)[np.ix_(int_idx, int_idx)]
        int_diag_idx = np.diag_indices(int_idx.shape[0])

    iters_used = 0
    last_corr = 0.0

    for it in range(1, config.newton_max_iter + 1):
        phi_v = np.asarray(problem.phi_fn(v_curr), dtype=np.float64)
        phi_p = np.asarray(problem.phi_prime_fn(v_curr), dtype=np.float64)

        res = np.asarray(a_base @ v_curr, dtype=np.float64) + phi_sign * tau * phi_v - b_rhs
        diag_add = phi_sign * tau * phi_p

        if use_interior_condensation:
            if int_idx.size == 0:
                delta = np.zeros(n_dof, dtype=np.float64)
            else:
                jac_int = a_int.copy()
                jac_int[int_diag_idx] += diag_add[int_idx]
                delta_int = np.linalg.solve(jac_int, -res[int_idx])
                delta = np.zeros(n_dof, dtype=np.float64)
                delta[int_idx] = delta_int
        else:
            if is_sparse:
                diag_mat = (
                    sp.diags_array(diag_add, offsets=0, format="csr")
                    if is_sparray
                    else sp.diags(diag_add, offsets=0, format="csr")
                )
                jac: MatrixLike = a_base + diag_mat
            else:
                jac = np.array(a_base, dtype=np.float64, copy=True)
                jac[diag_idx] += diag_add

            jac_bc, neg_res_bc = apply_dirichlet_and_interface_rows(
                jac,
                -res,
                spatial,
                bc_values,
                exact_values_for_decoupled=bc_values,
                v_current=v_curr,
            )
            delta = _solve_linear_system(jac_bc, neg_res_bc, config.use_sparse)
        v_curr = v_curr + delta

        if config.newton_norm == "inf_abs":
            corr_norm = float(np.max(np.abs(delta)))
        elif config.newton_norm == "inf_rel":
            denom = max(1.0, float(np.max(np.abs(v_curr))))
            corr_norm = float(np.max(np.abs(delta)) / denom)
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
    if cfg.step1_scheme == "implicit_newton_full_weight" and not problem.is_linear:
        v1, iters1, corr1 = _run_newton_step(
            a1, b1, v0, problem, spatial, tau, phi_sign, exact1, cfg
        )
        newton_iters_per_step.append(iters1)
        max_newton_corr = max(max_newton_corr, corr1)
    else:
        a1_bc, b1_bc = apply_dirichlet_and_interface_rows(
            a1, b1, spatial, exact1, exact_values_for_decoupled=exact1
        )
        v1 = _solve_linear_system(a1_bc, b1_bc, cfg.use_sparse)
        newton_iters_per_step.append(0)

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

        # Pre-factorize BC/interface-modified LHS matrix once for linear problems
        lu_dense: tuple[FloatArray, np.ndarray] | None = None
        lu_sparse: spla.SuperLU | None = None
        value_rows: list[tuple[int, int]] = []
        flux_rows: list[tuple[int, int, int, FloatArray]] = []
        decoupled_rows: list[int] = []

        if problem.is_linear:
            zeros = np.zeros(n_dof, dtype=np.float64)
            a_bdf2_bc, _ = apply_dirichlet_and_interface_rows(
                a_bdf2,
                zeros,
                spatial,
                zeros,
                exact_values_for_decoupled=zeros,
            )
            value_rows, flux_rows, decoupled_rows = _plan_interface_assignments(spatial)
            if cfg.use_sparse or sp.issparse(a_bdf2_bc):
                a_csc = (
                    a_bdf2_bc.tocsc()
                    if sp.issparse(a_bdf2_bc)
                    else sp.csc_matrix(a_bdf2_bc)
                )
                lu_sparse = spla.splu(a_csc)
            else:
                lu_dense = la.lu_factor(np.asarray(a_bdf2_bc, dtype=np.float64))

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
                rhs_n_bc = _apply_rhs_only_bc_and_interface(
                    b_n,
                    spatial,
                    exact_n,
                    exact_n,
                    value_rows,
                    flux_rows,
                    decoupled_rows,
                )
                if lu_sparse is not None:
                    v_n = np.asarray(lu_sparse.solve(rhs_n_bc), dtype=np.float64)
                else:
                    assert lu_dense is not None
                    v_n = np.asarray(la.lu_solve(lu_dense, rhs_n_bc), dtype=np.float64)
                newton_iters_per_step.append(0)
            else:
                v_n, iters_n, corr_n = _run_newton_step(
                    a_bdf2,
                    b_n,
                    v_history[n - 1],
                    problem,
                    spatial,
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
